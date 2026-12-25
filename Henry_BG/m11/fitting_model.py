"""Memoized implementation of the same closures and root enumeration."""
from functools import lru_cache

from .correction_model import CorrectionSolver, base
from .entropy_cache import entropy_derivatives


class FittingSolver(CorrectionSolver):
    def __init__(self, closure, *, p=2, tau_star_s=0.002):
        super().__init__(closure, p=p, tau_star_s=tau_star_s, axial_time="local")
        self.properties.state_PT = lru_cache(maxsize=8)(self.properties.state_PT)
        self.derivatives.saturation_entropy_derivatives = entropy_derivatives

    @lru_cache(maxsize=65536)
    def _pressure_state(self, Pc, entropy):
        sat = base.sat_state(Pc)
        xE = (entropy - sat.sf) / (sat.sg - sat.sf)
        if xE <= 0:
            return None
        coefficient = base.henry_N(xE)
        long_quality = coefficient * xE
        if not 0 < long_quality < 1:
            return None
        dsf, dsg = self.derivatives.saturation_entropy_derivatives(Pc)
        derivative = base.equilibrium_quality_pressure_derivative(x_eq=xE,
            sf=sat.sf, sg=sat.sg, dsf_dP=dsf, dsg_dP=dsg)
        return sat, xE, coefficient, long_quality, derivative

    @lru_cache(maxsize=8192)
    def _development_state(self, case, G, viscosity, liquid_volume):
        friction = self.friction_factor(case, G=G, mu=viscosity)
        q = 0.5 * G * G * liquid_volume
        onset = base.nucleation_onset_pressure(case.T0)
        raw = case.D / friction * (
            2.0 * (case.P0 - onset) / (G * G * liquid_volume) - (1.0 + case.K_entry))
        used = max(raw, 0.0)
        return friction, q, onset, raw, used, case.L_channel - used

    def _quality_and_critical(self, case, G, Pc, liquid0, mu0):
        pressure = self._pressure_state(Pc, liquid0.s)
        if pressure is None:
            raise ValueError("Henry long-tube quality is outside (0,1)")
        sat, xE, coefficient, long_quality, derivative = pressure
        friction, q, onset, raw, used, development = self._development_state(
            case, G, mu0, liquid0.v)
        if used >= case.L_channel:
            raise ValueError("NO_INTERNAL_FLASH")
        henry_factor = base.length_factor(development, case.D)
        factor = henry_factor if self.closure.length else 1.0
        start, rho_n = base.time_reference(case, q, friction, used)
        if Pc >= start:
            raise ValueError("critical pressure exceeds flashing-start pressure")
        tau = rho_n * development / G
        phi = base.rational_phi(tau, self.tau_star_s, self.p)
        quality_phi = phi if self.closure.quality_time else 1.0
        response_phi = phi if self.closure.response_time else 1.0
        quality_base = factor * long_quality
        quality = quality_phi * quality_base
        response = response_phi * coefficient
        target, denominator = base.extended_hf_gc2(Pt=Pc, x_t=quality,
            vg_eq_t=sat.vg, vf0=liquid0.v, N=response, dxE_dP=derivative)
        return {"sat_c": sat, "xE": xE, "N_H": coefficient, "N": response,
            "N_derivative": response, "xLT": quality_phi * long_quality,
            "xLT_base": long_quality, "F_L": factor, "F_L_Henry": henry_factor,
            "x_c": quality, "x_c_base": quality_base, "x_t_effective": quality,
            "dx": derivative, "gc2_target": target, "Acrit": denominator,
            "f_D": friction, "q": q, "Pn": onset, "l_raw": raw,
            "l_used": used, "L_dev": development, "rho_l0": 1.0/liquid0.v, "rho_n": rho_n,
            "tau_res": tau, "Phi_R": phi}
