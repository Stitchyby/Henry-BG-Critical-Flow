"""Batch IF97 region-1/2 saturation properties for the axial quadrature."""
import math
from functools import lru_cache
import numpy as np
from iapws import _iapws97Constants as C
from iapws.iapws97 import _TSat_P, R
from iapws._iapws import _Viscosity


def saturation_arrays(pressures):
    return _saturation_arrays_cached(tuple(round(float(p),1) for p in pressures))


def saturation_thermo_arrays(pressures):
    return _saturation_arrays_cached(tuple(round(float(p),1) for p in pressures), False)


@lru_cache(maxsize=1024)
def _saturation_arrays_cached(pressures, include_viscosity=True):
    pressure=np.asarray(pressures)
    if np.any(pressure<=700) or np.any(pressure>=16.5e6):
        raise ValueError("local saturation pressure outside supported range")
    P=pressure*1e-6
    T=np.asarray([float(_TSat_P(float(p))) for p in P])
    Tr=(1386/T)[:,None]
    Pr=(P/16.53)[:,None]
    g=np.sum(C.Region1_n*(7.1-Pr)**C.Region1_Li*(Tr-1.222)**C.Region1_Lj,axis=1)
    gp=-np.sum(C.Region1_n*C.Region1_Li*(7.1-Pr)**C.Region1_Li_less_1
               *(Tr-1.222)**C.Region1_Lj,axis=1)
    gt=np.sum(C.Region1_n*C.Region1_Lj*(7.1-Pr)**C.Region1_Li
              *(Tr-1.222)**C.Region1_Lj_less_1,axis=1)
    vl=(P/16.53)*gp*R*T/P/1000
    sf=R*((1386/T)*gt-g)*1e3
    Tr=(540/T)[:,None]
    Pr=P[:,None]
    go=np.asarray([math.log(float(p)) for p in P])+np.sum(C.Region2_cp0_no*Tr**C.Region2_cp0_Jo,axis=1)
    got=np.sum(C.Region2_cp0_no*C.Region2_cp0_Jo*Tr**(C.Region2_cp0_Jo-1),axis=1)
    gr=np.sum(C.Region2_n*Pr**C.Region2_Li*(Tr-.5)**C.Region2_Lj,axis=1)
    grp=np.sum(C.Region2_n*C.Region2_Li*Pr**C.Region2_Li_less_1*(Tr-.5)**C.Region2_Lj,axis=1)
    grt=np.sum(C.Region2_n*C.Region2_Lj*Pr**C.Region2_Li*(Tr-.5)**C.Region2_Lj_less_1,axis=1)
    vg=P*(np.asarray([float(p)**-1 for p in P])+grp)*R*T/P/1000
    sg=R*((540/T)*(got+grt)-(go+gr))*1e3
    if not include_viscosity:
        return vl,vg,sf,sg
    mu_l=np.asarray([float(_Viscosity(1/float(v),float(t))) for v,t in zip(vl,T)])
    mu_g=np.asarray([float(_Viscosity(1/float(v),float(t))) for v,t in zip(vg,T)])
    return vl,vg,sf,sg,mu_l,mu_g
