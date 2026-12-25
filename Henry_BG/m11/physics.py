"""Frozen IF97, Henry critical and Darcy helpers used by the SEG model.

Values and finite-difference step match the source tree; this module only
removes the nested HF_M0_M1 import chain.
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
import math

from iapws import IAPWS97
from iapws.iapws97 import _Region1, _Region2, _TSat_P


@dataclass(frozen=True)
class WaterState:
    T: float
    h: float
    s: float
    rho: float
    v: float
    cp: float
    cv: float


class FastIAPWS97WaterProperties:
    @staticmethod
    def _check_pressure(P: float) -> None:
        if not math.isfinite(P) or not 611.657 < P < 22.064e6:
            raise ValueError("P must lie strictly between water triple and critical pressures")

    @staticmethod
    def _convert(state: IAPWS97) -> WaterState:
        return WaterState(float(state.T), float(state.h)*1e3, float(state.s)*1e3,
                          float(state.rho), float(state.v), float(state.cp)*1e3,
                          float(state.cv)*1e3)

    @staticmethod
    def _from_region(values: dict) -> WaterState:
        return WaterState(float(values["T"]), float(values["h"])*1e3,
                          float(values["s"])*1e3, 1.0/float(values["v"]),
                          float(values["v"]), float(values["cp"])*1e3,
                          float(values["cv"])*1e3)

    @lru_cache(maxsize=8192)
    def _sat_pair(self, P: float) -> tuple[WaterState, WaterState]:
        self._check_pressure(P)
        if P >= 16.5291642526e6:
            return (self._convert(IAPWS97(P=P*1e-6, x=0)),
                    self._convert(IAPWS97(P=P*1e-6, x=1)))
        p = P*1e-6
        t = _TSat_P(p)
        return self._from_region(_Region1(t, p)), self._from_region(_Region2(t, p))

    def sat_liquid(self, P: float) -> WaterState:
        return self._sat_pair(float(P))[0]

    def sat_vapor(self, P: float) -> WaterState:
        return self._sat_pair(float(P))[1]

    def state_PT(self, P: float, T: float) -> WaterState:
        self._check_pressure(P)
        if not math.isfinite(T):
            raise ValueError("T must be finite")
        return self._convert(IAPWS97(P=P*1e-6, T=T))


class EntropyDerivatives:
    def __init__(self, properties: FastIAPWS97WaterProperties) -> None:
        self.properties = properties

    def saturation_entropy_derivatives(self, P: float, *, relative_step: float | None = None) -> tuple[float, float]:
        rel = relative_step or 1e-5
        if not 0.0 < rel < 0.01:
            raise ValueError("invalid saturation-derivative step fraction")
        step = max(P*rel, 10.0)
        def entropies(pressure: float) -> tuple[float, float]:
            return self.properties.sat_liquid(pressure).s, self.properties.sat_vapor(pressure).s
        if P-step <= 611.657:
            a, b = entropies(P), entropies(P+step)
            return (b[0]-a[0])/step, (b[1]-a[1])/step
        if P+step >= 22.064e6:
            a, b = entropies(P-step), entropies(P)
            return (b[0]-a[0])/step, (b[1]-a[1])/step
        a, b = entropies(P-step), entropies(P+step)
        return (b[0]-a[0])/(2*step), (b[1]-a[1])/(2*step)


def equilibrium_quality_pressure_derivative(*, x_eq: float, sf: float, sg: float,
                                            dsf_dP: float, dsg_dP: float) -> float:
    values = (x_eq, sf, sg, dsf_dP, dsg_dP)
    if not all(math.isfinite(v) for v in values) or sg <= sf:
        raise ValueError("invalid equilibrium-quality derivative input")
    value = -((1.0-x_eq)*dsf_dP+x_eq*dsg_dP)/(sg-sf)
    if not math.isfinite(value):
        raise ValueError("non-finite equilibrium-quality derivative")
    return value


def extended_hf_gc2(*, Pt: float, x_t: float, vg_eq_t: float, vf0: float,
                    N: float, dxE_dP: float) -> tuple[float, float]:
    values = (Pt, x_t, vg_eq_t, vf0, N, dxE_dP)
    if not all(math.isfinite(v) for v in values) or Pt <= 0 or vg_eq_t <= 0 or vf0 <= 0 or not 0 <= N <= 1:
        raise ValueError("invalid Extended-HF Eq. (7) input")
    denominator = x_t*vg_eq_t/Pt-(vg_eq_t-vf0)*N*dxE_dP
    if not math.isfinite(denominator) or denominator <= 0:
        raise ValueError("Extended-HF Eq. (7) denominator is not positive")
    return 1.0/denominator, denominator


def darcy_friction_factor(Re: float, epsilon_over_D: float) -> float:
    if not math.isfinite(Re) or Re <= 0 or not math.isfinite(epsilon_over_D) or epsilon_over_D < 0:
        raise ValueError("invalid Darcy friction inputs")
    laminar = 64.0/Re
    if Re <= 2300:
        return laminar
    value = (-1.8*math.log10((epsilon_over_D/3.7)**1.11+6.9/Re))**-2
    for _ in range(50):
        updated = (-2.0*math.log10(epsilon_over_D/3.7+2.51/(Re*math.sqrt(value))))**-2
        if abs(updated-value) <= 1e-13*max(1.0, value):
            value = updated
            break
        value = updated
    if Re >= 4000:
        return value
    fraction = (Re-2300)/1700
    weight = fraction*fraction*(3.0-2.0*fraction)
    return (1.0-weight)*laminar+weight*value
