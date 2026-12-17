"""Reciprocal two-body induction with nonlinear internal mode and heat ledger.
Synthetic magnetoquasistatic model, SI; no gravity modification or hardware claim.
"""
from dataclasses import dataclass
from math import hypot, tanh, sqrt, isfinite, expm1
import numpy as np
from scipy.optimize import root


@dataclass(frozen=True)
class State:
    gap: float
    deformation: float
    speed: float
    mode_speed: float
    current: tuple = (0., 0.)
    temperature: tuple = (300., 300.)


@dataclass(frozen=True)
class Model:
    masses: tuple = (1., 2.)
    mode_mass: float = .1
    inductance: tuple = (.02, .01)
    resistance: tuple = (.2, .5)
    mutual: float = .003
    length: float = .05
    modulation: float = .2
    mode_length: float = .01
    stiffness: float = 100.
    quartic: float = 1e5
    damping: float = .1
    capacity: tuple = (10., 20.)
    cooling: tuple = (.1, .2)
    tempco: tuple = (.0039, .004)
    ambient: float = 300.

    def __post_init__(self):
        for a in (self.masses,self.inductance,self.resistance,self.capacity,self.cooling,self.tempco):
            if len(a)!=2 or not all(isfinite(x) for x in a): raise ValueError('finite pairs required')
        if not all(isfinite(x) and x>0 for x in (*self.masses,*self.inductance,*self.resistance,*self.capacity,self.mode_mass,self.length,self.mode_length,self.stiffness,self.ambient)):
            raise ValueError('positive physical coefficients required')
        if not all(isfinite(x) and x>=0 for x in (*self.cooling,*self.tempco,self.mutual,self.modulation,self.quartic,self.damping)) or self.modulation>=1:
            raise ValueError('invalid passive coefficients')
        if self.mutual*(1+self.modulation)>=sqrt(self.inductance[0]*self.inductance[1]):
            raise ValueError('inductance must be positive definite throughout domain')

    @property
    def reduced_mass(self):
        a,b=self.masses
        return a*b/(a+b)

    def matrix(self,z,x):
        m=self.mutual*hypot(1,z/self.length)**-3*(1+self.modulation*tanh(x/self.mode_length))
        return np.array([[self.inductance[0],m],[m,self.inductance[1]]])

    def gradients(self,z,x,Z,X):
        """Symmetric divided differences: exact product-rule increment of M."""
        l=self.length; u,w=hypot(1,z/l),hypot(1,Z/l)
        a,b=tanh(x/self.mode_length),tanh(X/self.mode_length)
        dz=-(Z+z)/l**2*(w*w+w*u+u*u)/((w+u)*w**3*u**3)
        d=(X-x)/self.mode_length
        dx=(1-a*b)*(tanh(d)/d if d else 1)/self.mode_length
        return (self.mutual*dz*(1+self.modulation*(a+b)/2),
                self.mutual*self.modulation*dx*(u**-3+w**-3)/2)

    def energy(self,s):
        i=np.asarray(s.current,float); x=s.deformation
        return float(self.reduced_mass*s.speed**2/2+self.mode_mass*s.mode_speed**2/2+
                     self.stiffness*x*x/2+self.quartic*x**4/4+i@self.matrix(s.gap,x)@i/2)

    def step(self,s,dt,voltage):
        if not isfinite(dt) or dt<=0 or not isfinite(voltage) or not isinstance(s,State): raise ValueError('invalid step')
        i=np.asarray(s.current,float); T=np.asarray(s.temperature,float)
        z,x,v,w=s.gap,s.deformation,s.speed,s.mode_speed
        if i.shape!=(2,) or T.shape!=(2,) or not np.isfinite([z,x,v,w,*i,*T]).all() or z<=0 or min(T)<=0: raise ValueError('invalid state')
        R=np.asarray(self.resistance)*(1+np.asarray(self.tempco)*(T-self.ambient))
        if min(R)<=0 or not np.isfinite(R).all(): raise ValueError('invalid temperature-dependent resistance')
        L=self.matrix(z,x); flux=L@i
        def evaluate(y):
            V,W=y[:2]; j=y[2:]; vm=(v+V)/2; wm=(w+W)/2
            Z=z+dt*vm; X=x+dt*wm; im=(i+j)/2
            gz,gx=self.gradients(z,x,Z,X); cross=(i[0]*j[1]+i[1]*j[0])/2
            F=cross*gz; H=cross*gx
            elastic=(x+X)*(self.stiffness/2+self.quartic*(x*x+X*X)/4)
            residual=np.r_[V-v-dt*F/self.reduced_mass,W-w-dt*(H-elastic-self.damping*wm)/self.mode_mass,
                          (self.matrix(Z,X)@j-flux-dt*(np.array([voltage,0.])-R*im))/np.asarray(self.inductance)]
            return residual,Z,X,im,wm,F,H
        sol=root(lambda y:evaluate(y)[0],np.r_[v,w,i],tol=1e-10)
        y=sol.x; residual,Z,X,im,wm,F,H=evaluate(y)
        if not np.isfinite(y).all() or np.linalg.norm(residual,np.inf)>1e-10*max(1.,np.linalg.norm(y,np.inf)) or Z<=0:
            raise ArithmeticError('step failed or receiver contact; reduce dt')
        heat=dt*R*im**2; heat[0]+=dt*self.damping*wm*wm
        work=dt*voltage*im[0]; new_T=[]; exported=0.
        for t,Q,c,h in zip(T,heat,self.capacity,self.cooling):
            if h==0: tn=t+Q/c
            else:
                a=h*dt/c; gain=-expm1(-a)
                tn=t+(self.ambient-t)*gain+Q/c*(gain/a if a else 1.)
            new_T.append(float(tn)); exported+=Q-c*(tn-t)
        new=State(float(Z),float(X),float(y[0]),float(y[1]),tuple(map(float,y[2:])),tuple(new_T))
        e0,e1=self.energy(s),self.energy(new)
        er=e1-e0-work+sum(heat); total=er+sum(c*(b-a) for c,a,b in zip(self.capacity,T,new_T))+exported-sum(heat)
        if not np.isfinite([e0,e1,work,*heat,er,total,*new_T]).all() or min(new_T)<=0 or abs(er)>1e-8*max(1e-12,e0,e1,abs(work),sum(heat)):
            raise ArithmeticError('energy ledger failure')
        return new,{'source_force_N':float(F),'receiver_force_N':float(-F),'mode_force_N':float(H),'drive_J':float(work),'heat_J':tuple(map(float,heat)),
                    'ambient_J':float(exported),'mechanical_electrical_residual_J':float(er),'total_residual_J':float(total)}
