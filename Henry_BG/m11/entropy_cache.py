"""Entropy-only evaluation of the installed IAPWS region equations.

The equations, constants, operation order, and finite differences are identical
to baseline/physics.py and iapws97.py. Unused property derivatives are omitted.
"""
from functools import lru_cache
import math

import numpy as np
from iapws import _iapws97Constants as C
from iapws.iapws97 import _TSat_P, R


@lru_cache(maxsize=131072)
def saturation_entropies(pressure):
    P = pressure * 1e-6
    T = float(_TSat_P(P))
    Tr, Pr = 1386 / T, P / 16.53
    g = np.sum(C.Region1_n * (7.1-Pr)**C.Region1_Li * (Tr-1.222)**C.Region1_Lj)
    gt = np.sum(C.Region1_n * C.Region1_Lj * (7.1-Pr)**C.Region1_Li
                * (Tr-1.222)**C.Region1_Lj_less_1)
    liquid = float(R * (Tr * gt - g)) * 1e3
    Tr, Pr = 540 / T, P / 1
    go = math.log(Pr)
    go += np.sum(C.Region2_cp0_no * Tr**C.Region2_cp0_Jo)
    got = np.sum(C.Region2_cp0_no * C.Region2_cp0_Jo * Tr**(C.Region2_cp0_Jo-1))
    gr = np.sum(C.Region2_n * Pr**C.Region2_Li * (Tr-0.5)**C.Region2_Lj)
    grt = np.sum(C.Region2_n * C.Region2_Lj * Pr**C.Region2_Li
                 * (Tr-0.5)**C.Region2_Lj_less_1)
    vapor = float(R * (Tr * (got + grt) - (go + gr))) * 1e3
    return liquid, vapor


@lru_cache(maxsize=65536)
def entropy_derivatives(pressure):
    step = max(pressure * 1e-5, 10.0)
    if pressure-step <= 611.657:
        a, b = saturation_entropies(pressure), saturation_entropies(pressure+step)
        return (b[0]-a[0])/step, (b[1]-a[1])/step
    if pressure+step >= 22.064e6:
        a, b = saturation_entropies(pressure-step), saturation_entropies(pressure)
        return (b[0]-a[0])/step, (b[1]-a[1])/step
    a, b = saturation_entropies(pressure-step), saturation_entropies(pressure+step)
    return (b[0]-a[0])/(2*step), (b[1]-a[1])/(2*step)
