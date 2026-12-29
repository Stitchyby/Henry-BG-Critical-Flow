"""Bubble growth time, critical condition and axial friction integral."""

import math
from functools import lru_cache

import numpy as np
from iapws import IAPWS97
from scipy.interpolate import CubicSpline

from .hydraulics import (
    _GL_W,
    _GL_X,
    B_HENRY,
    SegmentedHydraulics,
    henry_N,
    length_factor,
    nucleation_onset_pressure,
    onset_density,
    sat_state,
    time_reference,
)
from .physics import equilibrium_quality_pressure_derivative, extended_hf_gc2
from .saturation import entropy_derivatives, saturation_arrays

# Precomputed calibration coefficient for N0 = 8.270200026659064e10 m^-3.
GROWTH_COEFFICIENT = 20.273570952286192
RESIDUAL_SUPERHEAT = math.exp(-1.0)


def _trial_response(t, a, p):
    """Preliminary admissibility check before updating the growth time."""
    if a == 0:
        return 1.0
    if t < 0 or a < 0 or p <= 0:
        raise ValueError("domain")
    return -math.expm1(-math.log(2) * (t / a) ** p)


def sat(p):
    liquid = IAPWS97(P=p * 1e-6, x=0)
    v = IAPWS97(P=p * 1e-6, x=1)
    return (
        liquid.T,
        liquid.rho,
        v.rho,
        liquid.cp / (v.h - liquid.h),
        liquid.k / (liquid.rho * liquid.cp * 1000),
    )


@lru_cache(1)
def spline():
    # Rebuild the original 2,113 IF97 nodes in memory.
    x0 = np.geomspace(700, 9e6, 1601)
    x = np.r_[x0, np.geomspace(9e6, 16.5e6, 513)[1:]]
    return CubicSpline(x, np.array([sat(p) for p in x]), extrapolate=False)


def props(p):
    return spline()(p)


def weights(a, b):
    """Return length × time response for quality, and time response for N."""
    F = -math.expm1(-a)
    ph = -math.expm1(-b)
    return F * ph, ph


class BubbleGrowthModel(SegmentedHydraulics):
    def __init__(self):
        super().__init__()
        self.tau_star_s = 0.001 * GROWTH_COEFFICIENT

    @staticmethod
    def relaxation_time_ms(case, start_pressure, critical_pressure):
        """Evaluate the bubble growth time at the mean pressure."""
        p = (start_pressure + critical_pressure) * 0.5
        ts, rl, rv, ch, alpha = props(p).T
        E = ch * (case.T0 - ts)
        j = rl / rv * E
        nu = 2 + 12 / np.pi * (j + 0.5 * (np.pi / 6) ** (2 / 3) * np.cbrt(j))
        q = RESIDUAL_SUPERHEAT
        return (
            GROWTH_COEFFICIENT
            * 1.0e-6
            / (alpha * nu * np.cbrt(j))
            * ((1.0 - q) / (1.0 - q * E)) ** (2 / 3)
        )

    @lru_cache(maxsize=65536)
    def _pressure_state(self, Pc, entropy):
        sat = sat_state(Pc)
        xE = (entropy - sat.sf) / (sat.sg - sat.sf)
        if xE <= 0:
            return None
        coefficient = henry_N(xE)
        long_quality = coefficient * xE
        if not 0 < long_quality < 1:
            return None
        dsf, dsg = entropy_derivatives(Pc)
        derivative = equilibrium_quality_pressure_derivative(
            x_eq=xE, sf=sat.sf, sg=sat.sg, dsf_dP=dsf, dsg_dP=dsg
        )
        return sat, xE, coefficient, long_quality, derivative

    @lru_cache(maxsize=8192)
    def _development_state(self, case, G, viscosity, liquid_volume):
        friction = self.friction_factor(case, G=G, mu=viscosity)
        q = 0.5 * G * G * liquid_volume
        onset = nucleation_onset_pressure(case.T0)
        raw = (
            case.D
            / friction
            * (2.0 * (case.P0 - onset) / (G * G * liquid_volume) - (1.0 + case.K_entry))
        )
        used = max(raw, 0.0)
        return friction, q, onset, raw, used, case.L_channel - used

    @lru_cache(maxsize=4)
    def _pressure_arrays(self, pressures, entropy):
        rows = [self._pressure_state(Pc, entropy) for Pc in pressures]
        return tuple(
            np.asarray([row[index] if row is not None else math.nan for row in rows])
            for index in (1, 2, 3, 4)
        ), np.asarray([row[0].vg if row is not None else math.nan for row in rows])

    def _quality_and_critical(self, case, G, Pc, liquid0, mu0):
        pressure = self._pressure_state(Pc, liquid0.s)
        if pressure is None:
            raise ValueError("Henry long-tube quality is outside (0,1)")
        sat, xE, coefficient, long_quality, derivative = pressure
        friction, q, onset, raw, used, development = self._development_state(
            case, G, mu0, liquid0.v
        )
        if used >= case.L_channel:
            raise ValueError("NO_INTERNAL_FLASH")

        factor = length_factor(development, case.D)
        start, rho_n = time_reference(case, q, friction, used)
        if Pc >= start:
            raise ValueError("critical pressure exceeds flashing-start pressure")
        tau = rho_n * development / G
        # Keep the preliminary check: invalid trial states must still be rejected.
        phi = _trial_response(tau, self.tau_star_s, 1.0)
        extended_hf_gc2(
            Pt=Pc,
            x_t=phi * (factor * long_quality),
            vg_eq_t=sat.vg,
            vf0=liquid0.v,
            N=phi * coefficient,
            dxE_dP=derivative,
        )
        st = case.P0 - (1 + case.K_entry) * q - friction * used / case.D * q
        self.tau_star_s = self.relaxation_time_ms(case, st, Pc) * 0.001
        fx, fn = weights(B_HENRY * development / case.D, tau / self.tau_star_s)
        x = fx * long_quality
        N = fn * coefficient
        _, denominator = extended_hf_gc2(
            Pt=Pc, x_t=x, vg_eq_t=sat.vg, vf0=liquid0.v, N=N, dxE_dP=derivative
        )
        return dict(
            sat_c=sat,
            xE=xE,
            N=N,
            xLT=long_quality * fn,
            x_c=x,
            dx=derivative,
            Acrit=denominator,
            f_D=friction,
            q=q,
            Pn=onset,
            l_raw=raw,
            l_used=used,
            L_dev=development,
        )

    def pressure_grid_residuals(self, case, G, pressures, liquid0, mu0):
        f, q, _, _, used, d = self._development_state(case, G, mu0, liquid0.v)
        res = np.full(len(pressures), np.nan)
        if d <= 0:
            return res
        try:
            st, rho = time_reference(case, q, f, used)
        except (ValueError, OverflowError, ZeroDivisionError):
            return res
        ok = pressures < st
        if not ok.any():
            return res
        (_, coef, x, deriv), vg = self._pressure_arrays(tuple(map(float, pressures)), liquid0.s)
        a = B_HENRY * d / case.D
        b = rho * d * 1000 / G / self.relaxation_time_ms(case, st, pressures[ok])
        fx, fn = np.array([weights(a, t) for t in b]).T

        den = fx * (x * vg / pressures)[ok] - fn * ((vg - liquid0.v) * coef * deriv)[ok]
        with np.errstate(invalid="ignore", divide="ignore"):
            res[ok] = np.log(G * G * den)
        return res

    def _integrated_two_phase_friction(self, *, case, G, s0, P_start, Pc, L_dev):
        if not Pc < P_start:
            raise ValueError("invalid segment")
        rho = onset_density(P_start)
        u = 0.5 * (_GL_X + 1)
        p = P_start + (Pc - P_start) * u
        vl, vg, sf, sg, mu_l, mu_g = saturation_arrays(p)
        xe = (s0 - sf) / (sg - sf)
        a = B_HENRY * L_dev / case.D
        b = rho * L_dev / G / self.tau_star_s
        fx = np.array([weights(a * i, b * i)[0] for i in u])
        x = np.where(xe > 0, fx * np.minimum(20 * xe, 1) * xe, 0)
        if np.any(x < 0) or np.any(x >= 1):
            raise ValueError("invalid quality")
        mult = (1 + x * (vg / vl - 1)) * (1 + x * (mu_l / mu_g - 1)) ** (-0.25)
        f = np.asarray([self.friction_factor(case, G=G, mu=float(mu)) for mu in mu_l])
        grad = mult * f * G * G * vl / (2 * case.D)
        sat = sat_state(Pc)
        xe = (s0 - sat.sf) / (sat.sg - sat.sf)
        xc = weights(a, b)[0] * henry_N(xe) * xe
        mc = (1 + xc * (sat.vg / sat.vl - 1)) * (1 + xc * (sat.mu_l / sat.mu_g - 1)) ** (-0.25)
        return (
            0.5 * L_dev * float(np.dot(_GL_W, grad)),
            float(np.mean(x == 0)),
            0.5 * float(np.dot(_GL_W, mult)),
            mc,
            0.5 * float(np.dot(_GL_W, f)),
            float(np.min(p)),
        )
