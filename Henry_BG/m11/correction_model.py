"""Coupled quality and critical-response correction for Henry-BG."""
from __future__ import annotations

from dataclasses import dataclass, replace
import math


import numpy as np
from . import rational_model as base
from .root_policy import merge_root_candidates
from .inlet_feasible_search import search_feasible_inlet, ROOT_SEARCH_VERSION


@dataclass(frozen=True)
class Closure:
    name: str
    length: bool
    quality_time: bool
    response_time: bool


CLOSURES = {"H_Tboth": Closure("H_Tboth", True, True, True)}


class CorrectionSolver(base.RationalDerivativeSolver):
    def __init__(self, closure: Closure, *, tau_star_s=0.002, p=2.0,
                 axial_time="global"):
        super().__init__(tau_star_s=tau_star_s, p=p)
        if axial_time not in ("global", "local"):
            raise ValueError("axial_time must be global or local")
        self.closure = closure
        self.axial_time = axial_time

    def enumerate_roots(self, case, *, G_initial, Pc_initial, variant, grid_scale=2):
        self.inlet_supplement_info={"version":ROOT_SEARCH_VERSION,"status":"NOT_NEEDED"}
        inventory=super().enumerate_roots(case,G_initial=G_initial,
            Pc_initial=Pc_initial,variant=variant,grid_scale=grid_scale)
        merged,self.root_merge_audit=merge_root_candidates(case,
            list(inventory.internal)+list(inventory.inlet_clamped))
        if not merged:
            candidates,self.inlet_supplement_info=search_feasible_inlet(self,case,variant=variant)
            merged,extra_audit=merge_root_candidates(case,candidates)
            self.root_merge_audit.extend(extra_audit)
            inventory=replace(inventory,evaluations=inventory.evaluations+
                self.inlet_supplement_info.get("residual_evaluations",0))
        return replace(inventory,
            internal=tuple(r for r in merged if 0<r.l_n_raw<case.L_channel),
            inlet_clamped=tuple(r for r in merged if r.l_n_raw<=0))

    def select_inventory(self,case,inventory,*,variant):
        result=super().select_inventory(case,inventory,variant=variant)
        info=getattr(self,"inlet_supplement_info",{})
        if info.get("status","NOT_NEEDED")!="NOT_NEEDED":
            extra=f"INLET_FEASIBLE_SEARCH={info.get('status')}; FINITE_SEARCH_NOT_COMPLETENESS_PROOF"
            return base.SolveResult(result.status,"; ".join(filter(None,[result.warning,extra])),
                result.variant,result.trial,result.residual_norm,result.nfev)
        return result

    def _quality_and_critical(self, case, G, Pc, liquid0, mu0):
        core = super()._quality_and_critical(case, G, Pc, liquid0, mu0)
        phi_x = core["Phi_R"] if self.closure.quality_time else 1.0
        phi_n = core["Phi_R"] if self.closure.response_time else 1.0
        factor = core["F_L"] if self.closure.length else 1.0
        core["F_L_Henry"] = core["F_L"]
        core["F_L"] = factor
        core["x_c_base"] = factor * core["xLT_base"]
        core["x_c"] = phi_x * core["x_c_base"]
        core["xLT"] = phi_x * core["xLT_base"]
        core["N"] = phi_n * core["N_H"]
        core["N_derivative"] = core["N"]
        core["x_t_effective"] = core["x_c"]
        core["gc2_target"], core["Acrit"] = base.extended_hf_gc2(
            Pt=Pc, x_t=core["x_c"], vg_eq_t=core["sat_c"].vg,
            vf0=liquid0.v, N=core["N"], dxE_dP=core["dx"])
        return core

    def axial_quality(self, *, s0, P, distance, D, rho_n, G, L_dev):
        if distance <= 0:
            return 0.0
        sat = base.sat_state(P)
        xE = (s0 - sat.sf) / (sat.sg - sat.sf)
        if xE <= 0:
            return 0.0
        factor = base.length_factor(distance, D) if self.closure.length else 1.0
        development = distance if self.axial_time == "local" else L_dev
        phi = (base.rational_phi(rho_n * development / G, self.tau_star_s, self.p)
               if self.closure.quality_time else 1.0)
        quality = factor * phi * base.henry_N(xE) * xE
        if not 0 <= quality < 1:
            raise ValueError("axial quality outside [0,1)")
        return quality

    def _integrated_two_phase_friction(self, *, case, G, s0, P_start, Pc, L_dev):
        if not Pc < P_start:
            raise ValueError("critical pressure exceeds flashing-start pressure")
        rho = base.onset_density(P_start)
        distances = 0.5 * L_dev * (base._GL_X + 1.0)
        pressures = P_start + (Pc - P_start) * distances / L_dev
        gradients, multipliers, factors = [], [], []
        zeros = 0
        for distance, pressure in zip(distances, pressures):
            sat = base.sat_state(float(pressure))
            quality = self.axial_quality(s0=s0, P=float(pressure),
                distance=float(distance), D=case.D, rho_n=rho, G=G, L_dev=L_dev)
            zeros += int(quality == 0)
            multiplier = (1 + quality * (sat.vg / sat.vl - 1)) * (
                1 + quality * (sat.mu_l / sat.mu_g - 1)) ** (-0.25)
            friction = self.friction_factor(case, G=G, mu=sat.mu_l)
            gradients.append(multiplier * friction * G * G * sat.vl / (2 * case.D))
            multipliers.append(multiplier)
            factors.append(friction)
        quality_exit = self.axial_quality(s0=s0, P=Pc, distance=L_dev,
            D=case.D, rho_n=rho, G=G, L_dev=L_dev)
        sat = base.sat_state(Pc)
        multiplier_exit = (1 + quality_exit * (sat.vg / sat.vl - 1)) * (
            1 + quality_exit * (sat.mu_l / sat.mu_g - 1)) ** (-0.25)
        return (0.5 * L_dev * float(np.dot(base._GL_W, gradients)),
                zeros / len(distances), 0.5 * float(np.dot(base._GL_W, multipliers)),
                multiplier_exit, 0.5 * float(np.dot(base._GL_W, factors)),
                float(np.min(pressures)))

    def diagnostics(self, case, trial):
        liquid = self.properties.state_PT(case.P0, case.T0)
        rho_n = base.onset_density(trial.P_start_effective) if trial.L_dev > 0 else math.nan
        tau = rho_n * trial.L_dev / trial.G if trial.L_dev > 0 else 0.0
        phi = base.rational_phi(tau, self.tau_star_s, self.p)
        result = {"tau_dev_ms": tau * 1000, "Phi_R": phi,
                  "rho_l0_kgm3": liquid.rho, "rho_n_kgm3": rho_n,
                  "F_L_Henry": base.length_factor(max(trial.L_dev, 0), case.D),
                  "critical_share_quality": math.nan,
                  "critical_share_response": math.nan,
                  "critical_term_quality": math.nan,
                  "critical_term_response": math.nan,
                  "critical_residual_log": math.nan,
                  "onset_quality_right_limit": 0.0}
        if not math.isfinite(trial.xE_c):
            return result
        sat = base.sat_state(trial.Pc)
        first = trial.x_c * sat.vg / trial.Pc
        second = -(sat.vg - liquid.v) * trial.N_c * trial.dxE_dP_c
        result.update(critical_term_quality=first, critical_term_response=second,
            critical_share_quality=first / (first + second),
            critical_share_response=second / (first + second),
            critical_residual_log=math.log(trial.G ** 2 * (first + second)))
        start = base.sat_state(trial.P_start_effective)
        xE_start = (liquid.s - start.sf) / (start.sg - start.sf)
        if not self.closure.length and self.axial_time == "global" and xE_start > 0:
            result["onset_quality_right_limit"] = phi * base.henry_N(xE_start) * xE_start
        for fraction in (0.000001, 0.1, 0.5, 1.0):
            pressure = trial.P_start_effective + (trial.Pc - trial.P_start_effective) * fraction
            result[f"axial_x_fraction_{fraction:g}"] = self.axial_quality(
                s0=liquid.s, P=pressure, distance=fraction * trial.L_dev,
                D=case.D, rho_n=rho_n, G=trial.G, L_dev=trial.L_dev)
        return result
