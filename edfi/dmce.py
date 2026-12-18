"""Reciprocal linear biased transducers; SI generalized coordinates.
Coordinates: coil charge (C), displacement (m), piezo circuit charge (C).
No gravity, exterior force or calibrated material constitutive law.
"""
from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class Response:
    coordinate: np.ndarray
    velocity: np.ndarray
    input_power: float
    losses: np.ndarray
    stored_energy: float
    residual: float


class Model:
    def __init__(self, inductance, mass, piezo_inductance, resistance, damping,
                 piezo_resistance, coil_stiffness, stiffness, inverse_c, alpha, beta):
        a=np.array([inductance,mass,piezo_inductance,resistance,damping,
                    piezo_resistance,coil_stiffness,stiffness,inverse_c,alpha,beta],float)
        if a.shape!=(11,) or not np.isfinite(a).all() or min(a[:9])<=0:
            raise ValueError('finite positive diagonal parameters required')
        if abs(beta/np.sqrt(stiffness)/np.sqrt(inverse_c))>=1:
            raise ValueError('unstable piezo stiffness coupling')
        self.M=np.diag(a[:3]); self.D=np.diag(a[3:6]); self.K=np.diag(a[6:9])
        self.K[1,2]=self.K[2,1]=beta
        self.G=np.array([[0,alpha,0],[-alpha,0,0],[0,0,0]],float)
        for mat in (self.M,self.D,self.K,self.G): mat.setflags(write=False)

    @staticmethod
    def vector(v,complex_ok=False):
        a=np.asarray(v)
        if a.shape!=(3,) or (not complex_ok and np.iscomplexobj(a)):
            raise ValueError('expected three generalized components')
        a=np.asarray(a,dtype=complex if complex_ok else float)
        if not np.isfinite(a).all(): raise ValueError('nonfinite vector')
        return a

    def harmonic(self,omega,drive):
        if not np.isfinite(omega) or omega<=0: raise ValueError('positive frequency required')
        f=self.vector(drive,True)
        Z=self.K-omega**2*self.M+1j*omega*(self.D+self.G)
        # Diagonal energy scaling to reduce unit-dependent conditioning.
        s=1/np.sqrt(np.diag(self.K)+omega**2*np.diag(self.M))
        z=s[:,None]*Z*s[None,:]
        if not np.isfinite(z).all() or np.linalg.cond(z)>1e12:
            raise ValueError('ill-conditioned harmonic system')
        q=s*np.linalg.solve(z,s*f); v=1j*omega*q
        p=float(np.vdot(f,v).real/2)
        loss=np.diag(self.D)*abs(v)**2/2
        energy=float((np.vdot(q,self.K@q).real+np.vdot(v,self.M@v).real)/4)
        residual=p-float(sum(loss))
        if not np.isfinite([p,energy,residual,*loss]).all() or abs(residual)>1e-8*max(sum(loss),1e-30):
            raise ArithmeticError('harmonic power balance failure')
        return Response(q,v,p,loss,energy,residual)

    def energy(self,q,v):
        q,v=self.vector(q),self.vector(v)
        return float((q@self.K@q+v@self.M@v)/2)

    def step(self,q,v,dt,drive):
        """Implicit midpoint for constant midpoint drive; returns work and heat."""
        q,v,f=self.vector(q),self.vector(v),self.vector(drive)
        if not np.isfinite(dt) or dt<=0: raise ValueError('positive step required')
        A=2*self.M/dt+self.D+self.G+dt*self.K/2
        vm=np.linalg.solve(A,2*self.M@v/dt+f-self.K@q)
        qn=q+dt*vm; vn=2*vm-v
        work=float(dt*f@vm); heat=float(dt*vm@self.D@vm)
        e0,e1=self.energy(q,v),self.energy(qn,vn)
        if not np.isfinite([work,heat,e0,e1]).all() or abs(e1-e0-work+heat)>1e-9*max(e0,e1,abs(work),heat,1e-30):
            raise ArithmeticError('time step energy balance failure')
        return qn,vn,work,heat


def example(alpha=2.,beta=2e4):
    """Synthetic transducers; not fitted to named materials."""
    return Model(.01,.02,.1,1.,.1,100.,1e4,2e4,1e6,alpha,beta)
