"""Henry1970+SEG 2B-R: rational response on all vapor-quality uses.

Phi_R multiplies both terms of the Henry critical condition and the axial
quality used by two-phase friction and acceleration.  The remaining frozen
SEG onset, hydraulic, property, and length-factor closures are unchanged.
"""

from __future__ import annotations

import math

import numpy as np


from . import stage2a_model as S2A
from .seg_model import start_pressure

B_HENRY = S2A.B_HENRY
ForwardCase = S2A.ForwardCase
SolveResult = S2A.SolveResult
Trial = S2A.Trial
sat_state = S2A.sat_state
saturation_pressure = S2A.saturation_pressure
nucleation_onset_pressure = S2A.nucleation_onset_pressure
henry_N = S2A.henry_N
length_factor = S2A.length_factor
equilibrium_quality_pressure_derivative = S2A.equilibrium_quality_pressure_derivative
extended_hf_gc2 = S2A.extended_hf_gc2
_GL_X = S2A._GL_X
_GL_W = S2A._GL_W


def onset_density(P_start):
    """Saturated-liquid reference at actual P_start, not a metastable EOS."""
    return 1.0 / sat_state(P_start).vl


def time_reference(case, q, f_D, l_used):
    pressure = start_pressure(case, q, f_D, l_used)
    return pressure, onset_density(pressure)


def rational_phi(tau_res_s: float, tau_star_s: float, p: float = 2.0) -> float:
    """Return tau_res^p/(tau_res^p+tau_star^p), with exact SEG baseline."""
    if not (math.isfinite(tau_res_s) and tau_res_s >= 0.0):
        raise ValueError("tau_res must be non-negative and finite")
    if not (math.isfinite(tau_star_s) and tau_star_s >= 0.0):
        raise ValueError("tau_star must be non-negative and finite")
    if not (math.isfinite(p) and p > 0.0):
        raise ValueError("p must be positive and finite")
    if tau_star_s == 0.0:
        return 1.0
    if tau_res_s == 0.0:
        return 0.0
    ratio = tau_star_s / tau_res_s
    return 1.0 / (1.0 + ratio**p)


class RationalDerivativeSolver(S2A.ScaledNSolver):
    """Frozen SEG with Phi_R applied to critical and axial vapor quality."""

    def __init__(self, *, tau_star_s: float, p: float = 2.0) -> None:
        super().__init__(1.0)
        if not math.isfinite(tau_star_s) or tau_star_s < 0.0:
            raise ValueError("tau_star_s must be non-negative")
        if not math.isfinite(p) or p <= 0.0:
            raise ValueError("p must be positive")
        self.tau_star_s = float(tau_star_s)
        self.p = float(p)

    def _quality_and_critical(self, case, G, Pc, liquid0, mu0):
        sat_c = sat_state(Pc)
        xE = (liquid0.s - sat_c.sf) / (sat_c.sg - sat_c.sf)
        N_H = henry_N(xE)

        xLT_base = N_H * xE
        if not 0.0 < xLT_base < 1.0:
            raise ValueError("Henry long-tube quality is outside (0, 1)")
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
        x_c_base = F_L * xLT_base

        rho_l0 = 1.0 / liquid0.v
        start, rho_n = time_reference(case, q, f_D, l_used)
        if Pc >= start:
            raise ValueError("critical pressure exceeds flashing-start pressure")
        tau_res = rho_n * L_dev / G
        phi_r = rational_phi(tau_res, self.tau_star_s, self.p)
        N_effective = phi_r * N_H
        xLT_effective = phi_r * xLT_base
        x_c_effective = phi_r * x_c_base

        dsf, dsg = self.derivatives.saturation_entropy_derivatives(Pc)
        dxE_dP = equilibrium_quality_pressure_derivative(
            x_eq=xE,
            sf=sat_c.sf,
            sg=sat_c.sg,
            dsf_dP=dsf,
            dsg_dP=dsg,
        )
        # Phi_R is held local in the critical derivative; its pressure/full
        # derivative is not taken.  The same Phi_R also scales axial quality.
        gc2, Acrit = extended_hf_gc2(
            Pt=Pc,
            x_t=x_c_effective,
            vg_eq_t=sat_c.vg,
            vf0=liquid0.v,
            N=N_effective,
            dxE_dP=dxE_dP,
        )
        return {
            "sat_c": sat_c,
            "xE": xE,
            # Trial.N_c denotes the coefficient used in the critical derivative.
            "N": N_effective,
            "N_H": N_H,
            "N_derivative": N_effective,
            "xLT": xLT_effective,
            "xLT_base": xLT_base,
            "F_L": F_L,
            "x_c": x_c_effective,
            "x_c_base": x_c_base,
            "dx": dxE_dP,
            "gc2_target": gc2,
            "Acrit": Acrit,
            "f_D": f_D,
            "q": q,
            "Pn": Pn,
            "l_raw": l_raw,
            "l_used": l_used,
            "L_dev": L_dev,
            "rho_l0": rho_l0,
            "rho_n": rho_n,
            "tau_res": tau_res,
            "Phi_R": phi_r,
            "x_t_effective": x_c_effective,
        }

    @staticmethod
    def local_quality_with_phi(
        *, s0: float, P: float, distance: float, D: float, phi_time: float
    ) -> float:
        """Return the Phi-scaled local SEG quality along the two-phase zone."""
        if distance <= 0.0:
            return 0.0
        sat = sat_state(P)
        xE = (s0 - sat.sf) / (sat.sg - sat.sf)
        if xE <= 0.0:
            return 0.0
        x = phi_time * henry_N(xE) * xE * length_factor(distance, D)
        if not 0.0 <= x < 1.0:
            raise ValueError("local quality outside [0,1)")
        return x

    def _integrated_two_phase_friction(
        self, *, case, G: float, s0: float, P_start: float, Pc: float, L_dev: float
    ):
        """Integrate friction with the same self-consistent global Phi_R."""
        if not Pc < P_start:
            raise ValueError("critical pressure is not below effective flashing-start pressure")
        tau_res = onset_density(P_start) * L_dev / G
        phi_time = rational_phi(tau_res, self.tau_star_s, self.p)
        half = 0.5 * L_dev
        distances = half * (_GL_X + 1.0)
        pressures = P_start + (Pc - P_start) * distances / L_dev
        gradients, multipliers, fds = [], [], []
        zero_count = 0
        for distance, pressure in zip(distances, pressures):
            sat = sat_state(float(pressure))
            x = self.local_quality_with_phi(
                s0=s0, P=float(pressure), distance=float(distance),
                D=case.D, phi_time=phi_time,
            )
            zero_count += int(x == 0.0)
            phi_lo2 = (1.0 + x * (sat.vg / sat.vl - 1.0)) * (
                1.0 + x * (sat.mu_l / sat.mu_g - 1.0)
            ) ** (-0.25)
            f_D = self.friction_factor(case, G=G, mu=sat.mu_l)
            gradients.append(phi_lo2 * f_D * G * G * sat.vl / (2.0 * case.D))
            multipliers.append(phi_lo2)
            fds.append(f_D)
        dp = half * float(np.dot(_GL_W, np.asarray(gradients)))
        phi_mean = 0.5 * float(np.dot(_GL_W, np.asarray(multipliers)))
        fd_mean = 0.5 * float(np.dot(_GL_W, np.asarray(fds)))
        x_exit = self.local_quality_with_phi(
            s0=s0, P=Pc, distance=L_dev, D=case.D, phi_time=phi_time
        )
        sat_exit = sat_state(Pc)
        phi_exit = (1.0 + x_exit * (sat_exit.vg / sat_exit.vl - 1.0)) * (
            1.0 + x_exit * (sat_exit.mu_l / sat_exit.mu_g - 1.0)
        ) ** (-0.25)
        return (
            dp, zero_count / len(distances), phi_mean, phi_exit, fd_mean,
            float(np.min(pressures)),
        )

    @staticmethod
    def _relabel(result: SolveResult, status: str, extra_warning: str = "") -> SolveResult:
        warning = result.warning or ""
        if extra_warning:
            warning = "; ".join(value for value in (warning, extra_warning) if value)
        return SolveResult(
            status,
            warning,
            result.variant,
            result.trial,
            result.residual_norm,
            result.nfev,
        )

    @staticmethod
    def select_inventory(case, inventory, *, variant: str) -> SolveResult:
        """Internal > inlet boundary > outlet; never choose among internal roots."""
        count = len(inventory.internal)
        if count > 1:
            return SolveResult(
                "REVIEW_MULTIPLE_INTERNAL_ROOTS",
                f"INTERNAL_ROOT_COUNT={count}; INLET_ROOT_COUNT={len(inventory.inlet_clamped)}; "
                "NO_ROOT_SELECTED; INSPECT_ROOT_INVENTORY",
                variant, None, None, inventory.evaluations,
            )
        if count == 1:
            trial = inventory.internal[0]
            status = "OK_INTERNAL_FLASH"
            rule = "UNIQUE_POSITIVE_INTERNAL"
        elif inventory.inlet_clamped:
            trial = max(inventory.inlet_clamped, key=lambda root: root.G)
            status = "OK_INLET_FLASH_BOUNDARY"
            rule = "INLET_MAX_G" if len(inventory.inlet_clamped) > 1 else "UNIQUE_INLET"
        else:
            outlet = inventory.outlet
            if outlet.status != "OK_NO_INTERNAL_FLASH" or outlet.trial is None:
                return SolveResult("FAILED_NO_PHYSICAL_BRANCH",
                                   f"OUTLET_FAILED={outlet.warning}", variant,
                                   None, outlet.residual_norm, inventory.evaluations)
            trial = outlet.trial
            status = ("OK_OUTLET_FLASH_FALLBACK"
                      if case.Pb < nucleation_onset_pressure(case.T0)
                      else "OK_SINGLE_PHASE_NO_FLASH_FALLBACK")
            rule = "OUTLET_AFTER_NO_INTERNAL_OR_INLET"
        norm = (max(abs(math.log(trial.G * trial.G * trial.Acrit)),
                    abs(trial.pressure_residual / case.P0))
                if math.isfinite(trial.Acrit) else abs(trial.pressure_residual / case.P0))
        warning = (f"ROOT_SELECTION={rule}; INTERNAL_ROOT_COUNT={count}; "
                   f"INLET_ROOT_COUNT={len(inventory.inlet_clamped)}; "
                   f"OUTLET_AVAILABLE={inventory.outlet.trial is not None}")
        return SolveResult(status, warning, variant, trial, norm, inventory.evaluations)

    def solve_with_inventory(self, case, *, G_initial: float, Pc_initial: float,
                             variant: str, grid_scale: int = 2):
        inventory = self.enumerate_roots(case, G_initial=G_initial,
                                         Pc_initial=Pc_initial, variant=variant,
                                         grid_scale=grid_scale)
        return self.select_inventory(case, inventory, variant=variant), inventory

    def solve(self, case, *, G_initial: float, Pc_initial: float, variant: str):
        """Return the selected result; use solve_with_inventory for all candidates."""
        result, _ = self.solve_with_inventory(case, G_initial=G_initial,
                                               Pc_initial=Pc_initial, variant=variant)
        return result

    def diagnostics(self, case: ForwardCase, trial: Trial) -> dict[str, float | bool]:
        liquid0 = self.properties.state_PT(case.P0, case.T0)
        rho_l0 = 1.0 / liquid0.v
        rho_n = onset_density(trial.P_start_effective) if trial.L_dev > 0 else math.nan
        tau_res = rho_n * trial.L_dev / trial.G if trial.L_dev > 0 else 0.0
        phi_r = rational_phi(tau_res, self.tau_star_s, self.p)

        onset_tolerance = max(1.0, 1.0e-8 * abs(trial.Pn))
        pstart_below_pn = trial.P_start_effective < trial.Pn - onset_tolerance
        common = {
            "rho_l0_kgm3": rho_l0,
            "rho_n_kgm3": rho_n,
            "tau_res_s": tau_res,
            "Phi_E": math.nan,
            "Phi_R": phi_r,
            "Pstart_minus_Pn_Pa": trial.P_start_effective - trial.Pn,
            "raw_ln_negative": trial.l_n_raw < 0.0,
            "Pstart_below_Pn": pstart_below_pn,
        }
        if not math.isfinite(trial.xE_c):
            common.update(
                {
                    "N_H": math.nan,
                    "N_derivative_effective": math.nan,
                    "F_L": math.nan,
                    "x_t": 0.0,
                    "dx_quality_dP_original": math.nan,
                    "dx_quality_dP_modified": math.nan,
                    "critical_term_first": math.nan,
                    "critical_term_second_original": math.nan,
                    "critical_term_second_modified": math.nan,
                    "critical_share_first_modified": math.nan,
                    "critical_share_second_modified": math.nan,
                    "critical_residual_log": math.nan,
                }
            )
            return common

        N_H = henry_N(trial.xE_c)
        N_derivative = N_H * phi_r
        F_L = length_factor(trial.L_dev, case.D)
        sat_c = sat_state(trial.Pc)
        dx_original = N_H * trial.dxE_dP_c
        dx_modified = N_derivative * trial.dxE_dP_c
        x_t_base = F_L * N_H * trial.xE_c
        x_t_effective = trial.x_c
        term_first_original = x_t_base * sat_c.vg / trial.Pc
        term_first_modified = x_t_effective * sat_c.vg / trial.Pc
        term_second_original = -(sat_c.vg - liquid0.v) * dx_original
        term_second_modified = -(sat_c.vg - liquid0.v) * dx_modified
        denominator = term_first_modified + term_second_modified
        common.update(
            {
                "N_H": N_H,
                "N_derivative_effective": N_derivative,
                "F_L": F_L,
                "x_t_base": x_t_base,
                "x_t_effective": x_t_effective,
                "x_t": x_t_effective,
                "dx_quality_dP_original": dx_original,
                "dx_quality_dP_modified": dx_modified,
                "critical_term_first_original": term_first_original,
                "critical_term_first_modified": term_first_modified,
                "critical_term_first": term_first_modified,
                "critical_term_second_original": term_second_original,
                "critical_term_second_modified": term_second_modified,
                "critical_share_first_modified": term_first_modified / denominator,
                "critical_share_second_modified": term_second_modified / denominator,
                "critical_residual_log": math.log(trial.G * trial.G * denominator),
            }
        )
        return common


__all__ = [
    "B_HENRY",
    "RationalDerivativeSolver",
    "ForwardCase",
    "SolveResult",
    "Trial",
    "rational_phi",
    "henry_N",
    "length_factor",
    "nucleation_onset_pressure",
    "sat_state",
    "saturation_pressure",
]
