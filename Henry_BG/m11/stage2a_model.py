"""Stage-2A forward Henry1970+SEG experiment with N = r * N_H.

The local SEG implementation is loaded from this self-contained experiment.
It includes the DEM-style onset closure ``Ponset = 0.95 Psat(T0)`` while
leaving true saturation properties unchanged.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
import math

import numpy as np
from scipy.optimize import brentq


from . import seg_model as BASE

B_HENRY = BASE.B_HENRY
Trial = BASE.Trial
SolveResult = BASE.SolveResult
sat_state = BASE.sat_state
saturation_pressure = BASE.saturation_pressure
nucleation_onset_pressure = BASE.nucleation_onset_pressure
K_ONSET = BASE.K_ONSET
henry_N = BASE.henry_N
darcy_friction_factor = BASE.darcy_friction_factor
equilibrium_quality_pressure_derivative = BASE.equilibrium_quality_pressure_derivative
extended_hf_gc2 = BASE.extended_hf_gc2
_GL_X = BASE._GL_X
_GL_W = BASE._GL_W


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


class ScaledNSolver(BASE.ZUSegSolver):
    """Frozen SEG solver with N_eff = r * min(20*xE, 1)."""

    def __init__(self, r: float) -> None:
        super().__init__()
        if not math.isfinite(r) or not 0.0 < r <= 1.0:
            raise ValueError("r must be in (0, 1]")
        self.r = float(r)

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

    def _quality_and_critical(self, case, G, Pc, liquid0, mu0):
        sat_c = sat_state(Pc)
        xE = (liquid0.s - sat_c.sf) / (sat_c.sg - sat_c.sf)
        N_H = henry_N(xE)
        N_eff = self.r * N_H
        xLT = N_eff * xE
        if not 0.0 < xLT < 1.0:
            raise ValueError("scaled Henry long-tube quality is outside (0, 1)")
        f_D = self.friction_factor(case, G=G, mu=mu0)
        q = 0.5 * G * G * liquid0.v
        Pn = nucleation_onset_pressure(case.T0)
        l_raw = case.D / f_D * (
            2.0 * (case.P0 - Pn) / (G * G * liquid0.v) - (1.0 + case.K_entry)
        )
        l_used = max(l_raw, 0.0)
        if l_used >= case.L_channel:
            raise ValueError("NO_INTERNAL_FLASH")
        L_dev = case.L_channel - l_used
        F_L = length_factor(L_dev, case.D)
        x_c = F_L * xLT
        dsf, dsg = self.derivatives.saturation_entropy_derivatives(Pc)
        dxE_dP = equilibrium_quality_pressure_derivative(
            x_eq=xE,
            sf=sat_c.sf,
            sg=sat_c.sg,
            dsf_dP=dsf,
            dsg_dP=dsg,
        )
        # Requested local empirical derivative closure: N_eff is held local.
        gc2, Acrit = extended_hf_gc2(
            Pt=Pc,
            x_t=x_c,
            vg_eq_t=sat_c.vg,
            vf0=liquid0.v,
            N=N_eff,
            dxE_dP=dxE_dP,
        )
        return {
            "sat_c": sat_c,
            "xE": xE,
            "N_H": N_H,
            "N": N_eff,
            "xLT": xLT,
            "F_L": F_L,
            "x_c": x_c,
            "dx": dxE_dP,
            "gc2_target": gc2,
            "Acrit": Acrit,
            "f_D": f_D,
            "q": q,
            "Pn": Pn,
            "l_raw": l_raw,
            "l_used": l_used,
            "L_dev": L_dev,
        }

    def local_quality(self, *, s0: float, P: float, distance: float, D: float) -> float:
        if distance <= 0.0:
            return 0.0
        sat = sat_state(P)
        xE = (s0 - sat.sf) / (sat.sg - sat.sf)
        if xE <= 0.0:
            return 0.0
        N_eff = self.r * henry_N(xE)
        x = N_eff * xE * length_factor(distance, D)
        if not 0.0 <= x < 1.0:
            raise ValueError("local quality outside [0,1)")
        return x

    def _integrated_two_phase_friction(
        self,
        *,
        case: ForwardCase,
        G: float,
        s0: float,
        P_start: float,
        Pc: float,
        L_dev: float,
    ):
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
            x = self.local_quality(
                s0=s0, P=float(pressure), distance=float(distance), D=case.D
            )
            if x == 0.0:
                zero_count += 1
            phi = (1.0 + x * (sat.vg / sat.vl - 1.0)) * (
                1.0 + x * (sat.mu_l / sat.mu_g - 1.0)
            ) ** (-0.25)
            f_D = self.friction_factor(case, G=G, mu=sat.mu_l)
            gradient = phi * f_D * G * G * sat.vl / (2.0 * case.D)
            gradients.append(gradient)
            multipliers.append(phi)
            fds.append(f_D)
        dp = half * float(np.dot(_GL_W, np.asarray(gradients)))
        phi_mean = 0.5 * float(np.dot(_GL_W, np.asarray(multipliers)))
        fd_mean = 0.5 * float(np.dot(_GL_W, np.asarray(fds)))
        x_exit = self.local_quality(s0=s0, P=Pc, distance=L_dev, D=case.D)
        sat_exit = sat_state(Pc)
        phi_exit = (1.0 + x_exit * (sat_exit.vg / sat_exit.vl - 1.0)) * (
            1.0 + x_exit * (sat_exit.mu_l / sat_exit.mu_g - 1.0)
        ) ** (-0.25)
        return (
            dp,
            zero_count / len(distances),
            phi_mean,
            phi_exit,
            fd_mean,
            float(np.min(pressures)),
        )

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

    def diagnostics(self, case: ForwardCase, trial: Trial) -> dict[str, float | bool]:
        onset_tolerance = max(1.0, 1.0e-8 * abs(trial.Pn))
        pstart_below_pn = trial.P_start_effective < trial.Pn - onset_tolerance
        if not math.isfinite(trial.xE_c):
            return {
                "N_H": math.nan,
                "N_eff": math.nan,
                "F_L": math.nan,
                "dx_quality_dP": math.nan,
                "critical_term_quality": math.nan,
                "critical_term_derivative": math.nan,
                "critical_share_quality": math.nan,
                "critical_share_derivative": math.nan,
                "critical_residual_log": math.nan,
                "Pstart_minus_Pn_Pa": trial.P_start_effective - trial.Pn,
                "raw_ln_negative": trial.l_n_raw < 0.0,
                "Pstart_below_Pn": pstart_below_pn,
            }
        N_H = henry_N(trial.xE_c)
        N_eff = self.r * N_H
        F_L = length_factor(trial.L_dev, case.D)
        sat_c = sat_state(trial.Pc)
        liquid0 = self.properties.state_PT(case.P0, case.T0)
        dx_quality_dP = N_eff * trial.dxE_dP_c
        term_quality = trial.x_c * sat_c.vg / trial.Pc
        term_derivative = -(sat_c.vg - liquid0.v) * dx_quality_dP
        denominator = term_quality + term_derivative
        return {
            "N_H": N_H,
            "N_eff": N_eff,
            "F_L": F_L,
            "dx_quality_dP": dx_quality_dP,
            "critical_term_quality": term_quality,
            "critical_term_derivative": term_derivative,
            "critical_share_quality": term_quality / denominator,
            "critical_share_derivative": term_derivative / denominator,
            "critical_residual_log": math.log(trial.G * trial.G * denominator),
            "Pstart_minus_Pn_Pa": trial.P_start_effective - trial.Pn,
            "raw_ln_negative": trial.l_n_raw < 0.0,
            "Pstart_below_Pn": pstart_below_pn,
        }


__all__ = [
    "B_HENRY",
    "ForwardCase",
    "ScaledNSolver",
    "SolveResult",
    "Trial",
    "henry_N",
    "length_factor",
    "sat_state",
    "saturation_pressure",
]
