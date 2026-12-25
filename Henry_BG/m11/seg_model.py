"""Segmented hydraulics with flashing onset at 0.95 Psat(T0)."""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
import math
from typing import Literal

import numpy as np
from iapws import IAPWS97
from iapws._iapws import _Viscosity
from iapws.iapws97 import _Region1, _Region2, _TSat_P
from scipy.optimize import brentq, least_squares, minimize_scalar


from .physics import (
    equilibrium_quality_pressure_derivative,
    extended_hf_gc2,
    FastIAPWS97WaterProperties,
    EntropyDerivatives,
    darcy_friction_factor,
)


B_HENRY = 0.0523
K_ONSET = 0.95
_GL_X, _GL_W = np.polynomial.legendre.leggauss(24)


def nucleation_onset_pressure(T0: float) -> float:
    """Return the DEM-style nucleation-onset pressure, 0.95 Psat(T0)."""
    return K_ONSET * saturation_pressure(T0)


@dataclass(frozen=True)
class CaseInput:
    P0: float
    T0: float
    Pb: float
    D: float
    L_channel: float
    L_hydraulic: float
    epsilon: float
    K_entry: float


@dataclass(frozen=True)
class SatState:
    P: float
    T: float
    vl: float
    vg: float
    sf: float
    sg: float
    mu_l: float
    mu_g: float


@dataclass(frozen=True)
class Trial:
    G: float
    Pc: float
    xE_c: float
    N_c: float
    x_LT_c: float
    x_c: float
    dxE_dP_c: float
    Acrit: float
    f_D_inlet: float
    l_n_raw: float
    l_n_used: float
    l_n_over_L: float
    l_n_clamped: bool
    L_dev: float
    Pn: float
    P_start_effective: float
    nucleation_balance_residual: float
    dp_entry: float
    dp_f_l: float
    dp_f_tp: float
    dp_acc: float
    dp_total: float
    pressure_residual: float
    local_x_zero_fraction: float
    phi_lo2_mean: float
    phi_lo2_exit: float
    f_D_tp_mean: float
    min_local_pressure: float


@dataclass(frozen=True)
class SolveResult:
    status: str
    warning: str
    variant: str
    trial: Trial | None
    residual_norm: float | None
    nfev: int | None


@dataclass(frozen=True)
class RootInventory:
    internal: tuple[Trial, ...]
    inlet_clamped: tuple[Trial, ...]
    outlet: SolveResult
    evaluations: int
    warning: str = ""
    near_zero_checks: int = 0
    local_candidate_count: int = 0


@lru_cache(maxsize=200000)
def sat_state_cached(P_key: float) -> SatState:
    """Fast saturated properties; P_key is a pressure rounded to 0.1 Pa."""
    P = float(P_key)
    p_mpa = P * 1e-6
    T = float(_TSat_P(p_mpa))
    liq = _Region1(T, p_mpa)
    vap = _Region2(T, p_mpa)
    vl = float(liq["v"])
    vg = float(vap["v"])
    return SatState(
        P=P,
        T=T,
        vl=vl,
        vg=vg,
        sf=float(liq["s"]) * 1e3,
        sg=float(vap["s"]) * 1e3,
        mu_l=float(_Viscosity(1.0 / vl, T)),
        mu_g=float(_Viscosity(1.0 / vg, T)),
    )


def sat_state(P: float) -> SatState:
    if not math.isfinite(P) or not 700.0 < P < 16.5e6:
        raise ValueError("local saturation pressure is outside the supported data range")
    return sat_state_cached(round(float(P), 1))


@lru_cache(maxsize=8192)
def saturation_pressure(T: float) -> float:
    return float(IAPWS97(T=float(T), x=0).P) * 1e6


def henry_N(xE: float) -> float:
    if not math.isfinite(xE) or xE <= 0.0:
        raise ValueError("Henry liquid branch requires positive equilibrium quality")
    return 20.0 * xE if xE < 0.05 else 1.0


def x_long_tube(xE: float) -> tuple[float, float]:
    N = henry_N(xE)
    value = N * xE
    if not 0.0 < value < 1.0:
        raise ValueError("Henry long-tube quality is outside (0, 1)")
    return N, value


def local_quality(*, s0: float, P: float, distance: float, D: float) -> float:
    """Henry-consistent local diagnostic quality.

    The finite-development factor makes x=0 at distance=0.  Where strict
    Henry equilibrium quality is still non-positive, vapor quality remains
    zero until the original liquid branch becomes admissible; x_E is not
    shifted or refitted.
    """
    if distance <= 0.0:
        return 0.0
    sat = sat_state(P)
    xE = (s0 - sat.sf) / (sat.sg - sat.sf)
    if xE <= 0.0:
        return 0.0
    _, xLT = x_long_tube(xE)
    return xLT * (1.0 - math.exp(-B_HENRY * distance / D))


def start_pressure(case, q, f_D, l_used):
    """Static pressure at the effective onset, including inlet truncation."""
    return case.P0 - (1.0 + case.K_entry) * q - f_D * l_used / case.D * q


class ZUSegSolver:
    """Joint Gc/Pc solver for ZU-Q and segmented diagnostic variants."""

    def __init__(self) -> None:
        self.properties = FastIAPWS97WaterProperties()
        self.derivatives = EntropyDerivatives(self.properties)

    @lru_cache(maxsize=8192)
    def _upstream(self, case: CaseInput):
        liquid0 = self.properties.state_PT(case.P0, case.T0)
        vapor0 = self.properties.sat_vapor(case.P0)
        mu0 = float(IAPWS97(P=case.P0 * 1e-6, T=case.T0).mu)
        gamma = vapor0.cp / vapor0.cv
        return liquid0, vapor0, mu0, gamma

    def _quality_and_critical(
        self, case: CaseInput, G: float, Pc: float, liquid0, mu0: float
    ):
        sat_c = sat_state(Pc)
        xE = (liquid0.s - sat_c.sf) / (sat_c.sg - sat_c.sf)
        N, xLT = x_long_tube(xE)
        f_D = darcy_friction_factor(G * case.D / mu0, case.epsilon / case.D)
        q = 0.5 * G * G * liquid0.v
        Pn = nucleation_onset_pressure(case.T0)
        l_raw = case.D / f_D * (
            2.0 * (case.P0 - Pn) / (G * G * liquid0.v) - (1.0 + case.K_entry)
        )
        l_used = max(l_raw, 0.0)
        if l_used >= case.L_channel:
            raise ValueError("NO_INTERNAL_FLASH")
        L_dev = case.L_channel - l_used
        x_c = xLT * (1.0 - math.exp(-B_HENRY * L_dev / case.D))
        dsf, dsg = self.derivatives.saturation_entropy_derivatives(Pc)
        dx = equilibrium_quality_pressure_derivative(
            x_eq=xE,
            sf=sat_c.sf,
            sg=sat_c.sg,
            dsf_dP=dsf,
            dsg_dP=dsg,
        )
        gc2, Acrit = extended_hf_gc2(
            Pt=Pc,
            x_t=x_c,
            vg_eq_t=sat_c.vg,
            vf0=liquid0.v,
            N=N,
            dxE_dP=dx,
        )
        return {
            "sat_c": sat_c,
            "xE": xE,
            "N": N,
            "xLT": xLT,
            "x_c": x_c,
            "dx": dx,
            "gc2_target": gc2,
            "Acrit": Acrit,
            "f_D": f_D,
            "q": q,
            "Pn": Pn,
            "l_raw": l_raw,
            "l_used": l_used,
            "L_dev": L_dev,
        }

    def _no_internal_flash_trial(self, case: CaseInput) -> Trial:
        """Solve the liquid-only channel branch for ``l_n >= L_channel``.

        For ``Pb >= Pn`` the outlet pressure is the imposed backpressure and
        no flashing occurs.  For ``Pb < Pn`` the DEM-style closure sets
        the liquid-side outlet pressure to ``Pn = 0.95 Psat(T0)`` and flashing is
        external to the channel.  Henry's two-phase critical condition is not
        applied on either branch.
        """
        liquid0, _, mu0, _ = self._upstream(case)
        Pn = nucleation_onset_pressure(case.T0)
        if not case.P0 > Pn:
            raise ValueError("NO_INTERNAL_FLASH_BRANCH_REQUIRES_SUBCOOLED_INLET")
        if case.Pb >= case.P0:
            raise ValueError("NO_FORWARD_PRESSURE_DROP")

        P_exit = max(case.Pb, Pn)
        delta_p = case.P0 - P_exit
        if delta_p <= 0.0 or 1.0 + case.K_entry <= 0.0:
            raise ValueError("INVALID_LIQUID_BRANCH_PRESSURE_OR_LOSS")

        def terms(G: float) -> tuple[float, float, float, float, float]:
            reynolds = G * case.D / mu0
            f_D = darcy_friction_factor(reynolds, case.epsilon / case.D)
            q = 0.5 * G * G * liquid0.v
            dp_entry = (1.0 + case.K_entry) * q
            dp_f_l = f_D * case.L_hydraulic / case.D * q
            return dp_entry + dp_f_l, reynolds, f_D, dp_entry, dp_f_l

        upper = math.sqrt(2.0 * delta_p / (liquid0.v * (1.0 + case.K_entry)))
        G = float(brentq(lambda value: terms(value)[0] - delta_p, 1e-9, upper))
        dp_total, _, f_D, dp_entry, dp_f_l = terms(G)
        l_raw = case.D / f_D * (
            2.0 * (case.P0 - Pn) / (G * G * liquid0.v) - (1.0 + case.K_entry)
        )
        length_tolerance = max(1e-9, 1e-8 * case.L_channel)
        if l_raw < case.L_channel - length_tolerance:
            raise ValueError("INTERNAL_FLASH_BRANCH_REQUIRED")

        return Trial(
            G=G,
            Pc=P_exit,
            xE_c=math.nan,
            N_c=math.nan,
            x_LT_c=math.nan,
            x_c=0.0,
            dxE_dP_c=math.nan,
            Acrit=math.nan,
            f_D_inlet=f_D,
            l_n_raw=l_raw,
            l_n_used=l_raw,
            l_n_over_L=l_raw / case.L_channel,
            l_n_clamped=False,
            L_dev=0.0,
            Pn=Pn,
            P_start_effective=P_exit,
            nucleation_balance_residual=P_exit - Pn,
            dp_entry=dp_entry,
            dp_f_l=dp_f_l,
            dp_f_tp=0.0,
            dp_acc=0.0,
            dp_total=dp_total,
            pressure_residual=case.P0 - P_exit - dp_total,
            local_x_zero_fraction=1.0,
            phi_lo2_mean=math.nan,
            phi_lo2_exit=math.nan,
            f_D_tp_mean=math.nan,
            min_local_pressure=P_exit,
        )

    def solve_no_internal_flash(self, case: CaseInput, *, variant: str = "SEG") -> SolveResult:
        """Return the liquid/no-internal-flash solution without Henry closure."""
        try:
            trial = self._no_internal_flash_trial(case)
        except Exception as exc:
            return SolveResult(
                "FAILED", f"{type(exc).__name__}: {exc}", variant, None, None, None
            )
        if case.Pb < trial.Pn:
            regime = "OUTLET_FLASH_ZERO_UNDERSHOOT"
        else:
            regime = "SINGLE_PHASE_LIQUID_NO_FLASH"
        warning = f"{regime}; HENRY_CRITICAL_NOT_APPLIED"
        norm = abs(trial.pressure_residual) / case.P0
        return SolveResult("OK_NO_INTERNAL_FLASH", warning, variant, trial, norm, None)

    def _integrated_two_phase_friction(
        self,
        *,
        case: CaseInput,
        G: float,
        s0: float,
        P_start: float,
        Pc: float,
        L_dev: float,
    ) -> tuple[float, float, float, float, float, float]:
        if not Pc < P_start:
            raise ValueError("critical pressure is not below effective flashing-start pressure")
        half = 0.5 * L_dev
        distances = half * (_GL_X + 1.0)
        pressures = P_start + (Pc - P_start) * distances / L_dev
        gradients: list[float] = []
        multipliers: list[float] = []
        fds: list[float] = []
        zero_count = 0
        for distance, pressure in zip(distances, pressures):
            sat = sat_state(float(pressure))
            x = local_quality(s0=s0, P=float(pressure), distance=float(distance), D=case.D)
            if x == 0.0:
                zero_count += 1
            phi = (
                (1.0 + x * (sat.vg / sat.vl - 1.0))
                * (1.0 + x * (sat.mu_l / sat.mu_g - 1.0)) ** (-0.25)
            )
            f_D = darcy_friction_factor(G * case.D / sat.mu_l, case.epsilon / case.D)
            gradient = phi * f_D * G * G * sat.vl / (2.0 * case.D)
            gradients.append(gradient)
            multipliers.append(phi)
            fds.append(f_D)
        dp = half * float(np.dot(_GL_W, np.asarray(gradients)))
        phi_mean = 0.5 * float(np.dot(_GL_W, np.asarray(multipliers)))
        fd_mean = 0.5 * float(np.dot(_GL_W, np.asarray(fds)))
        x_exit = local_quality(s0=s0, P=Pc, distance=L_dev, D=case.D)
        sat_exit = sat_state(Pc)
        phi_exit = (
            (1.0 + x_exit * (sat_exit.vg / sat_exit.vl - 1.0))
            * (1.0 + x_exit * (sat_exit.mu_l / sat_exit.mu_g - 1.0)) ** (-0.25)
        )
        return dp, zero_count / len(distances), phi_mean, phi_exit, fd_mean, float(np.min(pressures))

    def trial(
        self,
        case: CaseInput,
        G: float,
        Pc: float,
        *,
        variant: Literal["ZU_Q", "SEG_FRICTION", "SEG"],
    ) -> Trial:
        if not all(math.isfinite(v) for v in (G, Pc)) or G <= 0.0 or not case.Pb < Pc < case.P0:
            raise ValueError("invalid G/Pc candidate")
        liquid0, vapor0, mu0, gamma = self._upstream(case)
        core = self._quality_and_critical(case, G, Pc, liquid0, mu0)
        q = core["q"]
        dp_entry = (1.0 + case.K_entry) * q
        l_used = core["l_used"]
        dp_f_l_segment = core["f_D"] * l_used / case.D * q
        P_start = start_pressure(case, q, core["f_D"], l_used)
        nucleation_residual = P_start - core["Pn"]

        if variant == "ZU_Q":
            dp_f_l = core["f_D"] * case.L_hydraulic / case.D * q
            dp_f_tp = 0.0
            eta = Pc / case.P0
            vg_mom = vapor0.v * eta ** (-1.0 / gamma)
            dp_acc = G * G * core["x_c"] * (vg_mom - liquid0.v)
            local_zero = math.nan
            phi_mean = math.nan
            phi_exit = math.nan
            fd_tp_mean = math.nan
            min_pressure = math.nan
        else:
            dp_f_l = dp_f_l_segment
            (
                dp_f_tp,
                local_zero,
                phi_mean,
                phi_exit,
                fd_tp_mean,
                min_pressure,
            ) = self._integrated_two_phase_friction(
                case=case,
                G=G,
                s0=liquid0.s,
                P_start=P_start,
                Pc=Pc,
                L_dev=core["L_dev"],
            )
            if variant == "SEG_FRICTION":
                eta = Pc / case.P0
                vg_mom = vapor0.v * eta ** (-1.0 / gamma)
                dp_acc = G * G * core["x_c"] * (vg_mom - liquid0.v)
            else:
                sat_start = sat_state(P_start)
                sat_c = core["sat_c"]
                vm_c = (1.0 - core["x_c"]) * sat_c.vl + core["x_c"] * sat_c.vg
                dp_acc = G * G * (vm_c - sat_start.vl)

        dp_total = dp_entry + dp_f_l + dp_f_tp + dp_acc
        pressure_residual = case.P0 - Pc - dp_total
        return Trial(
            G=G,
            Pc=Pc,
            xE_c=core["xE"],
            N_c=core["N"],
            x_LT_c=core["xLT"],
            x_c=core["x_c"],
            dxE_dP_c=core["dx"],
            Acrit=core["Acrit"],
            f_D_inlet=core["f_D"],
            l_n_raw=core["l_raw"],
            l_n_used=l_used,
            l_n_over_L=l_used / case.L_channel,
            l_n_clamped=core["l_raw"] < 0.0,
            L_dev=core["L_dev"],
            Pn=core["Pn"],
            P_start_effective=P_start,
            nucleation_balance_residual=nucleation_residual,
            dp_entry=dp_entry,
            dp_f_l=dp_f_l,
            dp_f_tp=dp_f_tp,
            dp_acc=dp_acc,
            dp_total=dp_total,
            pressure_residual=pressure_residual,
            local_x_zero_fraction=local_zero,
            phi_lo2_mean=phi_mean,
            phi_lo2_exit=phi_exit,
            f_D_tp_mean=fd_tp_mean,
            min_local_pressure=min_pressure,
        )

    def enumerate_roots(
        self,
        case: CaseInput,
        *,
        G_initial: float,
        Pc_initial: float,
        variant: Literal["ZU_Q", "SEG_FRICTION", "SEG"],
        grid_scale: int = 1,
    ) -> RootInventory:
        """Enumerate all bracketed roots, retaining distinct physical branches."""
        if grid_scale not in (1, 2):
            raise ValueError("grid_scale must be 1 or 2")
        lower_pc = max(case.Pb * 1.000001, 701.0)
        upper_pc = min(case.P0 * 0.999999, nucleation_onset_pressure(case.T0) * 0.999999)
        if lower_pc >= upper_pc:
            return RootInventory((), (), self.solve_no_internal_flash(case, variant=variant),
                                 0, "NO_ADMISSIBLE_INTERNAL_PRESSURE_INTERVAL")

        liquid0, _, mu0, _ = self._upstream(case)
        Pn = nucleation_onset_pressure(case.T0)
        delta_p_onset = case.P0 - Pn
        # Search the complete admissible pressure interval at every outer point.
        # This is a numerical bracket inventory, not a proof against tangent roots.
        pc_grid = np.unique(np.concatenate((
            np.exp(np.linspace(math.log(lower_pc), math.log(upper_pc), 48 * grid_scale)),
            np.exp(np.linspace(math.log(lower_pc), math.log(upper_pc), 18)),
        )))
        evaluation_count = 0
        near_zero_checks = 0
        local_candidates: list[Trial] = []

        def local_residual(y):
            G, Pc = float(math.exp(y[0])), float(math.exp(y[1]))
            try:
                trial = self.trial(case, G, Pc, variant=variant)
                return np.asarray([math.log(G*G*trial.Acrit),
                                   trial.pressure_residual/case.P0])
            except Exception:
                return np.asarray([5.0, 5.0])

        fast_starts = ((G_initial, Pc_initial),
                       (50000., lower_pc+.70*(upper_pc-lower_pc)),
                       (30000., lower_pc+.82*(upper_pc-lower_pc)),
                       (50000., lower_pc+.70*(upper_pc-lower_pc)),
                       (80000., lower_pc+.58*(upper_pc-lower_pc)),
                       (120000., lower_pc+.90*(upper_pc-lower_pc)))
        for g0, pc0 in fast_starts:
            x0 = np.asarray([math.log(min(max(g0, 100.), 3e5)),
                             math.log(min(max(pc0, lower_pc*1.000001), upper_pc*.999999))])
            fit = least_squares(local_residual, x0,
                                bounds=(np.log([100., lower_pc]), np.log([3e5, upper_pc])),
                                ftol=1e-11, xtol=1e-11, gtol=1e-11, max_nfev=100)
            if np.linalg.norm(local_residual(fit.x), ord=np.inf) < 2e-6:
                try:
                    local_candidates.append(self.trial(case, math.exp(fit.x[0]),
                                                       math.exp(fit.x[1]), variant=variant))
                except Exception:
                    pass

        def tangent_candidates(samples, residual, *, threshold: float, acceptance: float):
            """Probe local |residual| minima, including same-sign near-zero valleys."""
            nonlocal near_zero_checks
            found = []
            for left, middle, right in zip(samples[:-2], samples[1:-1], samples[2:]):
                if left is None or middle is None or right is None:
                    continue
                xa, fa = left
                xm, fm = middle
                xb, fb = right
                if abs(fm) > threshold or abs(fm) > min(abs(fa), abs(fb)):
                    continue
                near_zero_checks += 1
                try:
                    fit = minimize_scalar(lambda x: abs(residual(float(x))),
                                          bounds=(xa, xb), method="bounded",
                                          options={"xatol": max(1e-12, (xb-xa)*1e-9)})
                    if fit.success and fit.fun < acceptance:
                        found.append(float(fit.x))
                except Exception:
                    pass
            return found

        def inlet_friction(G: float) -> float:
            custom = getattr(self, "friction_factor", None)
            if callable(custom):
                return float(custom(case, G=G, mu=mu0))
            return float(
                darcy_friction_factor(G * case.D / mu0, case.epsilon / case.D)
            )

        def critical_pc_roots(G: float) -> list[float]:
            nonlocal evaluation_count

            def value(Pc: float) -> float:
                nonlocal evaluation_count
                evaluation_count += 1
                core = self._quality_and_critical(case, G, float(Pc), liquid0, mu0)
                return math.log(G * G * core["Acrit"])

            samples: list[tuple[float, float] | None] = []
            for Pc in pc_grid:
                try:
                    samples.append((float(Pc), float(value(float(Pc)))))
                except Exception:
                    samples.append(None)
            roots: list[float] = []
            for left, right in zip(samples[:-1], samples[1:]):
                if left is None or right is None:
                    continue
                Pa, fa = left
                Pb, fb = right
                if abs(fa) < 1e-10:
                    roots.append(Pa)
                elif fa * fb < 0.0:
                    roots.append(
                        float(brentq(value, Pa, Pb, xtol=1e-5, rtol=1e-11))
                    )
            roots.extend(tangent_candidates(samples, value, threshold=0.05, acceptance=1e-9))
            unique: list[float] = []
            for Pc in roots:
                if not any(abs(Pc / old - 1.0) < 2e-8 for old in unique):
                    unique.append(Pc)
            return unique

        def full_states(G: float) -> list[tuple[float, Trial]]:
            states: list[tuple[float, Trial]] = []
            for Pc in critical_pc_roots(G):
                try:
                    trial = self.trial(case, G, Pc, variant=variant)
                except Exception:
                    continue
                states.append((float(trial.pressure_residual / case.P0), trial))
            return states

        roots: list[Trial] = list(local_candidates)

        # Branch A: 0 < l_n < L.  The onset balance uniquely determines G
        # for every prescribed u=l_n/L, including Reynolds-dependent f_D.
        if delta_p_onset > 0.0:
            positive_cache: dict[float, list[tuple[float, Trial]]] = {}

            def positive_states(u: float) -> list[tuple[float, Trial]]:
                key = round(float(u), 12)
                if key in positive_cache:
                    return positive_cache[key]
                length = key * case.L_channel

                def onset_balance(G: float) -> float:
                    f_D = inlet_friction(G)
                    q = 0.5 * G * G * liquid0.v
                    return q * (
                        1.0 + case.K_entry + f_D * length / case.D
                    ) - delta_p_onset

                upper_G = 2.0e5
                while onset_balance(upper_G) < 0.0 and upper_G < 2.0e6:
                    upper_G *= 2.0
                try:
                    G = float(brentq(onset_balance, 1.0, upper_G, xtol=1e-8, rtol=1e-12))
                    states = full_states(G)
                except Exception:
                    states = []
                positive_cache[key] = states
                return states

            u_grid = np.unique(
                np.concatenate(
                    [
                        np.linspace(1e-7, 0.9999999, 81 * grid_scale),
                        np.linspace(1e-7, 0.9999999, 37),
                        np.geomspace(1e-7, 0.02, 12 * grid_scale),
                        np.geomspace(1e-7, 0.02, 8),
                        1.0 - np.geomspace(1e-7, 0.02, 12 * grid_scale),
                        1.0 - np.geomspace(1e-7, 0.02, 8),
                    ]
                )
            )
            samples: list[tuple[int, float, float]] = []
            for u in u_grid:
                for branch, (pressure, _) in enumerate(positive_states(float(u))):
                    samples.append((branch, float(u), pressure))
            for branch in sorted({item[0] for item in samples}):
                branch_samples = [item[1:] for item in samples if item[0] == branch]
                for (ua, fa), (ub, fb) in zip(branch_samples[:-1], branch_samples[1:]):
                    if ub - ua > 0.06:
                        continue
                    if abs(fa) < 2e-7:
                        roots.append(positive_states(ua)[branch][1])
                    elif fa * fb < 0.0:
                        def pressure_at_u(u: float) -> float:
                            states = positive_states(u)
                            if branch >= len(states):
                                raise ValueError("critical-pressure branch disappeared")
                            return states[branch][0]

                        try:
                            u_root = float(
                                brentq(pressure_at_u, ua, ub, xtol=2e-10, rtol=2e-10)
                            )
                            roots.append(positive_states(u_root)[branch][1])
                        except Exception:
                            continue
                def pressure_at_u(u: float) -> float:
                    states = positive_states(u)
                    if branch >= len(states):
                        raise ValueError("critical-pressure branch disappeared")
                    return states[branch][0]
                for u_root in tangent_candidates(branch_samples, pressure_at_u,
                                                  threshold=0.02, acceptance=2e-7):
                    roots.append(positive_states(u_root)[branch][1])

        # Branch B: upstream/inlet flash with l_n_raw < 0 and l_n_used = 0.
        # Here G is not constrained by the l_n=0 equality, so scan it directly.
        if delta_p_onset > 0.0 and 1.0 + case.K_entry > 0.0:
            G_boundary = math.sqrt(
                2.0 * delta_p_onset / (liquid0.v * (1.0 + case.K_entry))
            )
            G_low = max(100.0, G_boundary * (1.0 + 1e-8))
        else:
            G_low = 100.0
        G_high = 2.0e6
        if G_low < G_high:
            inlet_cache: dict[float, list[tuple[float, Trial]]] = {}

            def inlet_states(log_G: float) -> list[tuple[float, Trial]]:
                key = round(float(log_G), 12)
                if key not in inlet_cache:
                    G = math.exp(key)
                    states = [
                        item for item in full_states(G)
                        if item[1].l_n_raw <= max(1e-10, 1e-8 * case.L_channel)
                    ]
                    inlet_cache[key] = states
                return inlet_cache[key]

            log_grid = np.unique(np.concatenate((
                np.linspace(math.log(G_low), math.log(G_high), 81 * grid_scale),
                np.linspace(math.log(G_low), math.log(min(G_high, 3e5)), 38),
            )))
            samples = []
            for log_G in log_grid:
                for branch, (pressure, _) in enumerate(inlet_states(float(log_G))):
                    samples.append((branch, float(log_G), pressure))
            for branch in sorted({item[0] for item in samples}):
                branch_samples = [item[1:] for item in samples if item[0] == branch]
                for (ga, fa), (gb, fb) in zip(branch_samples[:-1], branch_samples[1:]):
                    if gb - ga > 0.20:
                        continue
                    if abs(fa) < 2e-7:
                        roots.append(inlet_states(ga)[branch][1])
                    elif fa * fb < 0.0:
                        def pressure_at_log_g(log_G: float) -> float:
                            states = inlet_states(log_G)
                            if branch >= len(states):
                                raise ValueError("critical-pressure branch disappeared")
                            return states[branch][0]

                        try:
                            log_root = float(
                                brentq(pressure_at_log_g, ga, gb, xtol=2e-10, rtol=2e-10)
                            )
                            roots.append(inlet_states(log_root)[branch][1])
                        except Exception:
                            continue
                def pressure_at_log_g(log_G: float) -> float:
                    states = inlet_states(log_G)
                    if branch >= len(states):
                        raise ValueError("critical-pressure branch disappeared")
                    return states[branch][0]
                for log_root in tangent_candidates(branch_samples, pressure_at_log_g,
                                                    threshold=0.02, acceptance=2e-7):
                    roots.append(inlet_states(log_root)[branch][1])

        unique_roots: list[Trial] = []
        for trial in sorted(roots, key=lambda item: item.G, reverse=True):
            try:
                norm = max(abs(math.log(trial.G * trial.G * trial.Acrit)),
                           abs(trial.pressure_residual / case.P0))
            except (ValueError, ZeroDivisionError):
                continue
            if norm > 2e-6:
                continue
            if not any(
                (
                    abs(trial.G / old.G - 1.0) < 2e-6
                    and abs(trial.Pc / old.Pc - 1.0) < 2e-6
                ) or (
                    # Near-identical internal candidates can differ by a few Pa
                    # after independent bracket/tangency refinement.  Keep the
                    # first (highest-G) candidate; distinct roots remain listed.
                    0.0 < trial.l_n_raw < case.L_channel
                    and 0.0 < old.l_n_raw < case.L_channel
                    and abs(trial.G / old.G - 1.0) <= 1e-6
                    and abs(trial.Pc - old.Pc) <= 5.0
                )
                for old in unique_roots
            ):
                unique_roots.append(trial)

        internal = tuple(root for root in unique_roots if 0.0 < root.l_n_raw < case.L_channel)
        inlet = tuple(root for root in unique_roots if root.l_n_raw <= 0.0)
        outlet = self.solve_no_internal_flash(case, variant=variant)
        return RootInventory(internal, inlet, outlet, evaluation_count,
                             "BRACKET_AND_NEAR_ZERO_SCAN_NOT_COMPLETENESS_PROOF",
                             near_zero_checks, len(local_candidates))

    def solve(self, case: CaseInput, *, G_initial: float, Pc_initial: float,
              variant: Literal["ZU_Q", "SEG_FRICTION", "SEG"]) -> SolveResult:
        """Compatibility choice: internal roots first; inventory remains available."""
        inventory = self.enumerate_roots(case, G_initial=G_initial,
                                         Pc_initial=Pc_initial, variant=variant)
        roots = inventory.internal or inventory.inlet_clamped
        if roots:
            trial = roots[0]
            norm = max(abs(math.log(trial.G*trial.G*trial.Acrit)),
                       abs(trial.pressure_residual/case.P0))
            return SolveResult("OK", f"INTERNAL_ROOT_COUNT={len(inventory.internal)}; "
                               f"INLET_CLAMPED_ROOT_COUNT={len(inventory.inlet_clamped)}; "
                               "ROOT_SELECTION=MAX_G_WITHIN_PRIORITY_BRANCH",
                               variant, trial, norm, inventory.evaluations)
        return inventory.outlet

