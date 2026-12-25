"""Henry-BG solver. Single-phase liquid input, SI units. No experiments required."""
import csv
import math
import argparse
from pathlib import Path
from functools import lru_cache
import numpy as np
from scipy.interpolate import CubicSpline
from iapws import IAPWS97
from iapws.iapws97 import _PSat_T
from m11 import ForwardCase, FastBatchSolver, CLOSURES, rational_model as base
from m11.axial_properties import saturation_arrays

C=20.273570952286192
N0=82702000266.59064
MODEL='BP_product'
LIMIT=2.e-6

def case_from_row(row):
    pb = str(row.get("Pb_Pa", "")).strip()
    if pb.lower() in ("", "nan", "none"):
        pb = "101325"
    length = float(row["L_m"])
    return ForwardCase(float(row["P0_Pa"]), float(row["T0_K"]), float(pb),
                       float(row["D_m"]), length, length, float(row["epsilon_m"]),
                       float(row["K_entry"]))

def exponential(t,a,p):
    if a==0:return 1.
    if t<0 or a<0 or p<=0: raise ValueError('domain')
    return -math.expm1(-math.log(2)*(t/a)**p)

base.rational_phi = exponential
LN = 1.0

def sat(p):
    l=IAPWS97(P=p*1e-6,x=0)
    v=IAPWS97(P=p*1e-6,x=1)
    return (l.T,l.rho,v.rho,l.cp/(v.h-l.h),l.k/(l.rho*l.cp*1000))

@lru_cache(1)
def spline():
    # Rebuild the original 2,113 IF97 nodes in memory.
    x0 = np.geomspace(700, 9e6, 1601)
    x = np.r_[x0, np.geomspace(9e6, 16.5e6, 513)[1:]]
    return CubicSpline(x, np.array([sat(p) for p in x]), extrapolate=False)


def props(p):
    return spline()(p)
@lru_cache(2048)
def ps(T):return _PSat_T(T)*1e6
def rates(T,p):
    ts,rl,rv,ch,a=props(p).T
    E=ch*(T-ts)
    j=rl/rv*E
    # Nu is rearranged to avoid division by Ja.
    nu=2+12/np.pi*(j+.5*(np.pi/6)**(2/3)*np.cbrt(j))
    return dict(Ja=j,E=E,Nu=nu,T2=a*j*j*1e6,T3=np.sqrt((ps(T)-p)/rl),
                BP=a*nu*np.cbrt(j)*(2-E)**(2/3)*1e6)

q=math.exp(-1.)

def weights(mode, a, b):
    if mode != "product":
        raise ValueError("Expected the Henry-BG product response")
    F = -math.expm1(-a)
    ph = -math.expm1(-b)
    return F*ph, ph


class Kernel:
    def set_spec(self,m,C):
        self.bp=m.startswith('BP_')
        self.mode=m.split('_')[-1]
        self.C=C;self.p=1.;self.tau_star_s=.001*C
    def ms(self,c,st,pc):
        p=(st+pc)*.5
        a=rates(c.T0,p)
        alpha=props(p).T[-1]
        return self.C*1.e-6/(alpha*a['Nu']*np.cbrt(a['Ja']))*((1.-q)/(1.-q*a['E']))**(2/3)
    def _quality_and_critical(self,case,G,Pc,liquid0,mu0):
        core=super()._quality_and_critical(case,G,Pc,liquid0,mu0)
        st=case.P0-(1+case.K_entry)*core['q']-core['f_D']*core['l_used']/case.D*core['q']
        self.tau_star_s=self.ms(case,st,Pc)*.001
        a=.0523*core['L_dev']/case.D;b=LN*core['tau_res']/self.tau_star_s
        fx,fn=weights(self.mode,a,b)
        x=fx*core['xLT_base'];N=fn*core['N_H']
        core.update(x_c=x,N=N,N_derivative=N,x_t_effective=x,xLT=core['xLT_base']*fn,Phi_R=-math.expm1(-b))
        core['gc2_target'],core['Acrit']=base.extended_hf_gc2(Pt=Pc,x_t=x,vg_eq_t=core['sat_c'].vg,vf0=liquid0.v,N=N,dxE_dP=core['dx'])
        return core
    def pressure_grid_residuals(self,case,G,pressures,liquid0,mu0):
        f,q,pn,raw,used,d=self._development_state(case,G,mu0,liquid0.v)
        res=np.full(len(pressures),np.nan)
        if d<=0:return res
        try:st,rho=base.time_reference(case,q,f,used)
        except (ValueError,OverflowError,ZeroDivisionError):return res
        ok=pressures<st
        if not ok.any():return res
        (_,coef,x,deriv),vg=self._pressure_arrays(tuple(map(float,pressures)),liquid0.s)
        a=.0523*d/case.D;b=LN*rho*d*1000/G/self.ms(case,st,pressures[ok])
        if self.bp:fx,fn=np.array([weights(self.mode,a,t) for t in b]).T
        else:fx,fn=weights(self.mode,a,b)
        den=fx*(x*vg/pressures)[ok]-fn*((vg-liquid0.v)*coef*deriv)[ok]
        with np.errstate(invalid='ignore',divide='ignore'):res[ok]=np.log(G*G*den)
        return res
    def _integrated_two_phase_friction(self,*,case,G,s0,P_start,Pc,L_dev):
        if not Pc<P_start:raise ValueError('invalid segment')
        rho=base.onset_density(P_start)
        u=.5*(base._GL_X+1)
        p=P_start+(Pc-P_start)*u
        vl,vg,sf,sg,mu_l,mu_g=saturation_arrays(p)
        xe=(s0-sf)/(sg-sf)
        a=.0523*L_dev/case.D;b=LN*rho*L_dev/G/self.tau_star_s
        fx=np.array([weights(self.mode,a*i,b*i)[0] for i in u])
        x=np.where(xe>0,fx*np.minimum(20*xe,1)*xe,0)
        if np.any(x<0) or np.any(x>=1):raise ValueError('invalid quality')
        mult=(1+x*(vg/vl-1))*(1+x*(mu_l/mu_g-1))**(-.25)
        f=np.asarray([self.friction_factor(case,G=G,mu=float(mu)) for mu in mu_l])
        grad=mult*f*G*G*vl/(2*case.D)
        sat=base.sat_state(Pc)
        xe=(s0-sat.sf)/(sat.sg-sat.sf)
        xc=weights(self.mode,a,b)[0]*base.henry_N(xe)*xe
        mc=(1+xc*(sat.vg/sat.vl-1))*(1+xc*(sat.mu_l/sat.mu_g-1))**(-.25)
        return (.5*L_dev*float(np.dot(base._GL_W,grad)),float(np.mean(x==0)),.5*float(np.dot(base._GL_W,mult)),mc,.5*float(np.dot(base._GL_W,f)),float(np.min(p)))

class Standard(Kernel, FastBatchSolver):
    pass


def solver(case, saturated):
    s = Standard(CLOSURES['H_Tboth'])
    if saturated:
        # Explicit saturated-liquid inlet, scoped to this solver instance.
        sat = IAPWS97(P=case.P0*1e-6, x=0)
        if abs(sat.T - case.T0) >= 1e-6:
            raise ValueError("T0_K must equal the IF97 saturation temperature")
        liq = s.properties._convert(sat)
        vap = s.properties.sat_vapor(case.P0)
        s.properties.state_PT = lambda p, t: liq
        s._upstream = lambda c: (liq, vap, float(sat.mu), vap.cp/vap.cv)
    return s


class RangeError(ValueError):
    pass


NORMAL=('OK_INTERNAL_FLASH','OK_INLET_FLASH_BOUNDARY')

def solve(r, saturated=False):
    d=dict(solver_status='EXCEPTION',category='other_error',accepted=False,warning='',error='')
    try:
        c=case_from_row(r)
        if not 700<c.Pb<c.P0<16.5e6:raise RangeError('pressure bounds')
        s=solver(c, saturated)
        s.set_spec(MODEL,C)
        z,inv=s.solve_with_inventory(c,G_initial=50000.,Pc_initial=.7*c.P0,variant='SEG',grid_scale=2)
        v=z.trial
        d.update(solver_status=z.status,warning=z.warning,residual_norm=z.residual_norm,
                 stage=s.first_internal_stage or s.first_inlet_stage or inv.warning,
                 grid_evaluations=inv.evaluations)
        if v is None:
            d.update(category='no_solution' if z.status.startswith('FAILED') else 'other_error')
        else:
            d.update(trial_G_kg_m2_s=v.G,trial_Pc_Pa=v.Pc,Pn_Pa=v.Pn,P_start_Pa=v.P_start_effective,
                l_n_raw_m=v.l_n_raw,l_n_used_m=v.l_n_used,L_dev_m=v.L_dev,x_c=v.x_c,
                pressure_residual_Pa=v.pressure_residual,pressure_residual_relative=v.pressure_residual/c.P0,
                dp_entry_Pa=v.dp_entry,dp_f_l_Pa=v.dp_f_l,dp_f_tp_Pa=v.dp_f_tp,dp_acc_Pa=v.dp_acc)
            if 'FALLBACK' in z.status:
                d.update(category='outlet_fallback' if 'OUTLET' in z.status else 'single_phase_fallback')
            elif z.status in NORMAL:
                st=v.P_start_effective
                pm=.5*(st+v.Pc)
                theta=float(s.ms(c,st,v.Pc))
                dev=base.onset_density(st)*v.L_dev*1000/v.G
                phi=-math.expm1(-dev/theta)
                fl=-math.expm1(-.0523*v.L_dev/c.D)
                nh=base.henry_N(v.xE_c)
                rc=math.log(v.G**2*v.Acrit)
                norm=max(abs(rc),abs(v.pressure_residual/c.P0))
                d.update(critical_residual_log=rc,Acrit=v.Acrit,Pm_Pa=pm,tdev_ms=dev,Theta_BP_ms=theta,
                        Phi=phi,F_L=fl,N_H=nh,xE_c=v.xE_c,N_eff=v.N_c,above_old_cache=pm>9e6)
                if not (math.isfinite(norm) and norm<=LIMIT and z.residual_norm<=LIMIT):
                    d.update(category='residual_failed')
                elif not (c.Pb<v.Pc<st<=c.P0 and v.G>0 and theta>0 and 0<phi<=1 and 0<=v.x_c<1
                    and 0<v.L_dev<=c.L_channel and (v.l_n_raw>0)==(z.status==NORMAL[0])
                    and math.isclose(v.x_c,fl*nh*phi*v.xE_c,rel_tol=1e-10,abs_tol=1e-14)
                    and math.isclose(v.N_c,nh*phi,rel_tol=1e-10,abs_tol=1e-14)):
                    d.update(category='diagnostic_failed')
                else:d.update(accepted=True,category='normal')
    except Exception as exc:
        d.update(category='property_out_of_range' if isinstance(exc,(RangeError,NotImplementedError)) or
                 'outside supported range' in str(exc) else 'other_error',error=str(exc))
    if d['accepted']:d.update(Gc_kg_m2_s=v.G,Pc_Pa=v.Pc)
    return {k:(a.item() if isinstance(a,np.generic) else a) for k,a in d.items()}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    fields = ["proposal_index", "accepted", "solver_status", "category", "Gc_kg_m2_s",
              "Pc_Pa", "Theta_BP_ms", "Phi", "residual_norm", "warning", "error"]
    with args.input.open(encoding="utf-8-sig", newline="") as src:
        reader = csv.DictReader(src)
        required = {"P0_Pa", "T0_K", "D_m", "L_m", "epsilon_m", "K_entry"}
        if not required.issubset(reader.fieldnames or []):
            parser.error("Required columns: " + ", ".join(sorted(required)))
        with args.output.open("x", encoding="utf-8", newline="") as dest:
            writer = csv.DictWriter(dest, fieldnames=fields, extrasaction="ignore")
            writer.writeheader()
            for i, row in enumerate(reader, 1):
                answer = solve(row, saturated=row.get("saturated") == "1")
                writer.writerow(dict(proposal_index=row.get("proposal_index", i), **answer))


if __name__ == "__main__":
    main()
