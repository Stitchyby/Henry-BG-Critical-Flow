"""Batch IF97 region-1/2 saturation properties for the axial quadrature."""

import math
from functools import lru_cache

import numpy as np
from iapws import _iapws97Constants as C
from iapws._iapws import _Viscosity
from iapws.iapws97 import R, _TSat_P


def saturation_arrays(pressures):
    return _saturation_arrays_cached(tuple(round(float(p), 1) for p in pressures))


@lru_cache(maxsize=1024)
def _saturation_arrays_cached(pressures):
    pressure = np.asarray(pressures)
    if np.any(pressure <= 700) or np.any(pressure >= 16.5e6):
        raise ValueError("local saturation pressure outside supported range")
    P = pressure * 1e-6
    T = np.asarray([float(_TSat_P(float(p))) for p in P])
    Tr = (1386 / T)[:, None]
    Pr = (P / 16.53)[:, None]
    g = np.sum(C.Region1_n * (7.1 - Pr) ** C.Region1_Li * (Tr - 1.222) ** C.Region1_Lj, axis=1)
    gp = -np.sum(
        C.Region1_n
        * C.Region1_Li
        * (7.1 - Pr) ** C.Region1_Li_less_1
        * (Tr - 1.222) ** C.Region1_Lj,
        axis=1,
    )
    gt = np.sum(
        C.Region1_n
        * C.Region1_Lj
        * (7.1 - Pr) ** C.Region1_Li
        * (Tr - 1.222) ** C.Region1_Lj_less_1,
        axis=1,
    )
    vl = (P / 16.53) * gp * R * T / P / 1000
    sf = R * ((1386 / T) * gt - g) * 1e3
    Tr = (540 / T)[:, None]
    Pr = P[:, None]
    go = np.asarray([math.log(float(p)) for p in P]) + np.sum(
        C.Region2_cp0_no * Tr**C.Region2_cp0_Jo, axis=1
    )
    got = np.sum(C.Region2_cp0_no * C.Region2_cp0_Jo * Tr ** (C.Region2_cp0_Jo - 1), axis=1)
    gr = np.sum(C.Region2_n * Pr**C.Region2_Li * (Tr - 0.5) ** C.Region2_Lj, axis=1)
    grp = np.sum(
        C.Region2_n * C.Region2_Li * Pr**C.Region2_Li_less_1 * (Tr - 0.5) ** C.Region2_Lj, axis=1
    )
    grt = np.sum(
        C.Region2_n * C.Region2_Lj * Pr**C.Region2_Li * (Tr - 0.5) ** C.Region2_Lj_less_1, axis=1
    )
    vg = P * (np.asarray([float(p) ** -1 for p in P]) + grp) * R * T / P / 1000
    sg = R * ((540 / T) * (got + grt) - (go + gr)) * 1e3
    mu_l = np.asarray([float(_Viscosity(1 / float(v), float(t))) for v, t in zip(vl, T)])
    mu_g = np.asarray([float(_Viscosity(1 / float(v), float(t))) for v, t in zip(vg, T)])
    return vl, vg, sf, sg, mu_l, mu_g


@lru_cache(maxsize=131072)
def saturation_entropies(pressure):
    P = pressure * 1e-6
    T = float(_TSat_P(P))
    Tr, Pr = 1386 / T, P / 16.53
    g = np.sum(C.Region1_n * (7.1 - Pr) ** C.Region1_Li * (Tr - 1.222) ** C.Region1_Lj)
    gt = np.sum(
        C.Region1_n
        * C.Region1_Lj
        * (7.1 - Pr) ** C.Region1_Li
        * (Tr - 1.222) ** C.Region1_Lj_less_1
    )
    liquid = float(R * (Tr * gt - g)) * 1e3
    Tr, Pr = 540 / T, P / 1
    go = math.log(Pr)
    go += np.sum(C.Region2_cp0_no * Tr**C.Region2_cp0_Jo)
    got = np.sum(C.Region2_cp0_no * C.Region2_cp0_Jo * Tr ** (C.Region2_cp0_Jo - 1))
    gr = np.sum(C.Region2_n * Pr**C.Region2_Li * (Tr - 0.5) ** C.Region2_Lj)
    grt = np.sum(C.Region2_n * C.Region2_Lj * Pr**C.Region2_Li * (Tr - 0.5) ** C.Region2_Lj_less_1)
    vapor = float(R * (Tr * (got + grt) - (go + gr))) * 1e3
    return liquid, vapor


@lru_cache(maxsize=65536)
def entropy_derivatives(pressure):
    step = max(pressure * 1e-5, 10.0)
    if pressure - step <= 611.657:
        a, b = saturation_entropies(pressure), saturation_entropies(pressure + step)
        return (b[0] - a[0]) / step, (b[1] - a[1]) / step
    if pressure + step >= 22.064e6:
        a, b = saturation_entropies(pressure - step), saturation_entropies(pressure)
        return (b[0] - a[0]) / step, (b[1] - a[1]) / step
    a, b = saturation_entropies(pressure - step), saturation_entropies(pressure + step)
    return (b[0] - a[0]) / (2 * step), (b[1] - a[1]) / (2 * step)
