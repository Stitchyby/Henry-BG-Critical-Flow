"""Segmented hydraulics with flashing onset at 0.95 Psat(T0)."""

from __future__ import annotations

import math
from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from iapws import IAPWS97
from iapws._iapws import _Viscosity
from iapws.iapws97 import _Region1, _Region2, _TSat_P
from scipy.optimize import brentq

from .physics import (
    FastIAPWS97WaterProperties,
    darcy_friction_factor,
)

B_HENRY = 0.0523
K_ONSET = 0.95
_GL_X, _GL_W = np.polynomial.legendre.leggauss(24)


def nucleation_onset_pressure(T0: float) -> float:
    """Return the DEM-style nucleation-onset pressure, 0.95 Psat(T0)."""
    return K_ONSET * saturation_pressure(T0)


@dataclass(frozen=True)
class ForwardCase:
    P0: float
    T0: float
    Pb: float
    D: float
    L_channel: float
    L_hydraulic: float
    epsilon: float
    K_entry: float
    friction_mode: str = "COLEBROOK_FROM_EPSILON"
    f_D_fixed: float | None = None


def length_factor(L_dev: float, D: float) -> float:
    if not (math.isfinite(L_dev) and math.isfinite(D)) or L_dev < 0.0 or D <= 0.0:
        raise ValueError("invalid development length or diameter")
    return 1.0 - math.exp(-B_HENRY * L_dev / D)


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
    stage: str = ""


def residual_norm(case: ForwardCase, trial: Trial) -> float:
    return max(
        abs(math.log(trial.G**2 * trial.Acrit)),
        abs(trial.pressure_residual / case.P0),
    )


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


def start_pressure(case, q, f_D, l_used):
    """Static pressure at the effective onset, including inlet truncation."""
    return case.P0 - (1.0 + case.K_entry) * q - f_D * l_used / case.D * q


def onset_density(P_start):
    """Saturated-liquid reference at actual P_start, not a metastable EOS."""
    return 1.0 / sat_state(P_start).vl


def time_reference(case, q, f_D, l_used):
    pressure = start_pressure(case, q, f_D, l_used)
    return pressure, onset_density(pressure)


class SegmentedHydraulics:
    """Pressure balance for the liquid and two-phase sections of the channel."""

    def __init__(self):
        self.properties = FastIAPWS97WaterProperties()
        self.properties.state_PT = lru_cache(maxsize=8)(self.properties.state_PT)

    @lru_cache(maxsize=8192)
    def _upstream(self, case: ForwardCase):
        liquid0 = self.properties.state_PT(case.P0, case.T0)
        vapor0 = self.properties.sat_vapor(case.P0)
        mu0 = float(IAPWS97(P=case.P0 * 1e-6, T=case.T0).mu)
        gamma = vapor0.cp / vapor0.cv
        return liquid0, vapor0, mu0, gamma

    def friction_factor(self, case: ForwardCase, *, G: float, mu: float) -> float:
        if case.friction_mode == "FIXED_DARCY":
            if case.f_D_fixed is None or not (0.0 < case.f_D_fixed < 1.0):
                raise ValueError("missing or invalid fixed Darcy friction factor")
            return float(case.f_D_fixed)
        if case.friction_mode != "COLEBROOK_FROM_EPSILON":
            raise ValueError(f"unknown friction mode: {case.friction_mode}")
        if not math.isfinite(case.epsilon) or case.epsilon < 0.0:
            raise ValueError("missing or invalid roughness")
        return float(darcy_friction_factor(G * case.D / mu, case.epsilon / case.D))

    def _no_internal_flash_trial(self, case: ForwardCase) -> Trial:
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

        def terms(G: float):
            reynolds = G * case.D / mu0
            f_D = self.friction_factor(case, G=G, mu=mu0)
            q = 0.5 * G * G * liquid0.v
            dp_entry = (1.0 + case.K_entry) * q
            dp_f_l = f_D * case.L_hydraulic / case.D * q
            return dp_entry + dp_f_l, reynolds, f_D, dp_entry, dp_f_l

        upper = math.sqrt(2.0 * delta_p / (liquid0.v * (1.0 + case.K_entry)))
        G = float(brentq(lambda value: terms(value)[0] - delta_p, 1e-9, upper))
        dp_total, _, f_D, dp_entry, dp_f_l = terms(G)
        l_raw = case.D / f_D * (2.0 * (case.P0 - Pn) / (G * G * liquid0.v) - (1.0 + case.K_entry))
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

    def solve_no_internal_flash(
        self, case: ForwardCase, *, variant: str = "segmented"
    ) -> SolveResult:
        """Return the liquid/no-internal-flash solution without Henry closure."""
        try:
            trial = self._no_internal_flash_trial(case)
        except Exception as exc:
            return SolveResult("FAILED", f"{type(exc).__name__}: {exc}", variant, None, None, None)
        if case.Pb < trial.Pn:
            regime = "OUTLET_FLASH_ZERO_UNDERSHOOT"
        else:
            regime = "SINGLE_PHASE_LIQUID_NO_FLASH"
        warning = f"{regime}; HENRY_CRITICAL_NOT_APPLIED"
        norm = abs(trial.pressure_residual) / case.P0
        return SolveResult("OK_NO_INTERNAL_FLASH", warning, variant, trial, norm, None)

    def trial(
        self,
        case: ForwardCase,
        G: float,
        Pc: float,
        *,
        variant: str,
    ) -> Trial:
        if not all(math.isfinite(v) for v in (G, Pc)) or G <= 0.0 or not case.Pb < Pc < case.P0:
            raise ValueError("invalid G/Pc candidate")
        liquid0, _, mu0, _ = self._upstream(case)
        core = self._quality_and_critical(case, G, Pc, liquid0, mu0)
        q = core["q"]
        dp_entry = (1.0 + case.K_entry) * q
        l_used = core["l_used"]
        dp_f_l_segment = core["f_D"] * l_used / case.D * q
        P_start = start_pressure(case, q, core["f_D"], l_used)
        nucleation_residual = P_start - core["Pn"]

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
