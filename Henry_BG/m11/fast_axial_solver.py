"""Vectorized axial quadrature using unchanged IF97 and friction equations."""
from .batch_root_solver import BatchRootSolver
from .correction_model import base
from .axial_properties import saturation_arrays
import numpy as np


class AxialQuadrature:
    def _integrated_two_phase_friction(self, *, case, G, s0, P_start, Pc, L_dev):
        if not Pc<P_start:
            raise ValueError("critical pressure exceeds flashing-start pressure")
        rho=base.onset_density(P_start)
        distances=.5*L_dev*(base._GL_X+1)
        pressures=P_start+(Pc-P_start)*distances/L_dev
        vl,vg,sf,sg,mu_l,mu_g=saturation_arrays(pressures)
        xE=(s0-sf)/(sg-sf)
        factor=(np.asarray([base.length_factor(float(s),case.D) for s in distances])
                if self.closure.length else np.ones(len(distances)))
        if self.closure.quality_time:
            developments=distances if self.axial_time=="local" else np.full(len(distances),L_dev)
            phi=np.asarray([base.rational_phi(rho*float(s)/G,self.tau_star_s,self.p) for s in developments])
        else:
            phi=np.ones(len(distances))
        quality=(factor*phi)*np.minimum(20*xE,1)*xE
        quality=np.where(xE>0,quality,0)
        if np.any(quality<0) or np.any(quality>=1):
            raise ValueError("axial quality outside [0,1)")
        multiplier=(1+quality*(vg/vl-1))*(1+quality*(mu_l/mu_g-1))**(-.25)
        friction=np.asarray([self.friction_factor(case,G=G,mu=float(mu)) for mu in mu_l])
        gradients=multiplier*friction*G*G*vl/(2*case.D)
        quality_exit=self.axial_quality(s0=s0,P=Pc,distance=L_dev,D=case.D,
            rho_n=rho,G=G,L_dev=L_dev)
        sat=base.sat_state(Pc)
        multiplier_exit=(1+quality_exit*(sat.vg/sat.vl-1))*(
            1+quality_exit*(sat.mu_l/sat.mu_g-1))**(-.25)
        return (.5*L_dev*float(np.dot(base._GL_W,gradients)),
            float(np.count_nonzero(quality==0))/len(distances),
            .5*float(np.dot(base._GL_W,multiplier)),multiplier_exit,
            .5*float(np.dot(base._GL_W,friction)),float(np.min(pressures)))


class FastBatchSolver(AxialQuadrature,BatchRootSolver):
    # Keep both early exits from M11-A. Only the time reference changes.
    stop_after_first_internal = True
    stop_after_first_inlet = True
