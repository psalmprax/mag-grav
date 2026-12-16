"""Reduced periodic field/material Hamiltonian with one elastic mode.
Normalized c=1. Relativistic translation term only; not covariant matter or gravity.
The material shape is an illustrative smooth coefficient, not calibrated strain.
"""
from dataclasses import dataclass
import unittest
import numpy as np
from scipy.integrate import solve_ivp
from r21_recoil import Recoil

@dataclass(frozen=True)
class Deform(Recoil):
    inertia: float=2.
    stiffness: float=3.
    def __post_init__(self):
        super().__post_init__()
        if not np.isfinite([self.inertia,self.stiffness]).all() or not .1<=self.inertia<=1e4 or not .1<=self.stiffness<=1e4:
            raise ValueError('unsupported elastic parameters')
    @property
    def mode(self): return np.cos(4*np.pi*self.x/self.length)
    @property
    def mode_x(self): return -4*np.pi/self.length*np.sin(4*np.pi*self.x/self.length)
    def parts(self,y):
        y=np.asarray(y,float)
        if y.shape!=(6*self.n+4,) or not np.isfinite(y).all() or np.max(abs(y))>1e8: raise ValueError('invalid state')
        q,p,ay,dy,az,dz=y[:-4].reshape(6,-1); a=np.stack([ay,az]); d=np.stack([dy,dz]); X,P,s,ps=y[-4:]
        if abs(s)>2: raise ValueError('outside elastic mode domain')
        z=self.logb+s*self.mode+self.coupling*q
        if np.max(abs(z))>20: raise ValueError('unsupported exponential')
        f=np.exp(z); Q=self.deriv(q); B=self.deriv(a)
        pf=-self.h*(p@Q+np.sum(d*B)); pm=P-pf; v=pm/np.hypot(self.mass,pm)
        if abs(v)>.2: raise ValueError('outside reduced moving-material model')
        return q,p,a,d,f,Q,B,float(pf),float(pm),float(v),s,ps
    def initial(self,q=0.,p=0.,ay=0.,dy=0.,az=0.,dz=0.,position=0.,velocity=0.,shape=0.,shape_momentum=0.):
        if not np.isfinite(velocity) or abs(velocity)>.2: raise ValueError('unsupported velocity')
        arr=np.concatenate([np.broadcast_to(z,(self.n,)) for z in (q,p,ay,dy,az,dz)]).astype(float)
        q,p,ay,dy,az,dz=arr.reshape(6,-1)
        pf=-self.h*(p@self.deriv(q)+dy@self.deriv(ay)+dz@self.deriv(az))
        pm=self.mass*velocity/np.sqrt(1-velocity**2)
        y=np.r_[arr,position,pf+pm,shape,shape_momentum]; self.parts(y); return y
    def energy(self,y):
        q,p,a,d,f,Q,B,pf,pm,v,s,ps=self.parts(y)
        return np.array([self.h*np.sum(.5*(p*p+Q*Q+self.mu**2*q*q)+.25*self.lam*q**4),self.h*.5*np.sum(d*d/f+f*B*B),pm*(pm/(np.hypot(self.mass,pm)+self.mass)),.5*(ps**2/self.inertia+self.stiffness*s*s)])
    def forces(self,y):
        q,p,a,d,f,Q,B,pf,pm,v,s,ps=self.parts(y)
        pressure=.5*np.sum(d*d/f-f*B*B,axis=0)
        return float(self.h*((self.logb_x+s*self.mode_x)@pressure)),float(self.h*(self.mode@pressure)-self.stiffness*s)
    def field_force(self,y): return self.forces(y)[0]
    def rhs(self,t,y):
        q,p,a,d,f,Q,B,pf,pm,v,s,ps=self.parts(y)
        dp=self.deriv(Q)-self.mu**2*q-self.lam*q**3+.5*self.coupling*np.sum(d*d/f-f*B*B,axis=0)
        dd=self.deriv(f*B)
        qt=p+v*Q; pt=dp+v*self.deriv(p); at=d/f+v*B; dt=dd+v*self.deriv(d)
        return np.r_[qt,pt,at[0],dt[0],at[1],dt[1],v,0.,ps/self.inertia,self.forces(y)[1]]
    def momentum_rate(self,y):
        q,p,a,d,f,Q,B,pf,pm,v,s,ps=self.parts(y)
        qt,pt,ayt,dyt,azt,dzt=self.rhs(0,y)[:-4].reshape(6,-1)
        return float(-self.h*(pt@Q+p@self.deriv(qt)+np.sum(np.stack([dyt,dzt])*B+d*self.deriv(np.stack([ayt,azt])))))
    def evolve(self,y,t_end=1.,rtol=1e-10,samples=81,force_tol=1e-7):
        self.parts(y)
        if not np.isfinite([t_end,rtol,force_tol]).all() or not 0<t_end<=20 or not 1e-13<=rtol<=1e-5 or type(samples) is not int or not 2<=samples<=1001 or t_end/self.h>2000 or force_tol<=0: raise ValueError('unsupported controls')
        max_force=0.
        def rhs(t,z):
            nonlocal max_force
            s=z[:-1]; force=self.field_force(s); mismatch=abs(self.momentum_rate(s)-force); max_force=max(max_force,mismatch)
            if mismatch>force_tol: raise ValueError('unresolved force balance; refine grid')
            return np.r_[self.rhs(t,s),force]
        sol=solve_ivp(rhs,(0,t_end),np.r_[y,0.],method='DOP853',rtol=rtol,atol=.01*rtol,max_step=min(.3*self.h,.3*np.sqrt(self.inertia/self.stiffness)),t_eval=np.linspace(0,t_end,samples))
        if not sol.success: raise RuntimeError(sol.message)
        states=sol.y[:-1].T; energy=np.array([self.energy(s) for s in states]); field=np.array([self.parts(s)[7] for s in states]); body=np.array([self.parts(s)[8] for s in states]); total=field+body; impulse=sol.y[-1]; balance=field-field[0]-impulse
        return dict(time=sol.t,state=states,energy=energy,field_momentum=field,body_momentum=body,position=states[:,-4],shape=states[:,-2],total_momentum=total,force_integral=impulse,energy_error=float(np.max(abs(energy.sum(1)-energy[0].sum()))),momentum_error=float(np.max(abs(total-total[0]))),force_error=float(np.max(abs(balance))),max_stage_force_mismatch=max_force)

def sample(m):
    x=2*np.pi*m.x/m.length
    return m.initial(q=.12*np.sin(x),p=.03*np.cos(2*x),ay=.3*np.sin(x)+.1*np.cos(2*x),dy=.25*np.cos(x)+.08*np.sin(2*x),az=.1*np.cos(x),dz=.07*np.sin(x),shape=.04)

class Tests(unittest.TestCase):
    def test_vacuum(self):
        m=Deform(); np.testing.assert_array_equal(m.evolve(m.initial())['state'],0)
    def test_oscillator(self):
        m=Deform(); r=m.evolve(m.initial(shape=.1,shape_momentum=.2),2); w=np.sqrt(m.stiffness/m.inertia)
        np.testing.assert_allclose(r['shape'],.1*np.cos(w*r['time'])+.2/(m.inertia*w)*np.sin(w*r['time']),atol=1e-11)
    def test_free_translation(self):
        m=Deform();r=m.evolve(m.initial(velocity=.15,position=2),2);np.testing.assert_allclose(r['position'],2+.15*r['time'],atol=1e-12)
        self.assertAlmostEqual(r['body_momentum'][0],m.mass*.15/np.sqrt(1-.15**2))
    def test_energy(self):
        m=Deform();r=m.evolve(sample(m),2);self.assertLess(r['energy_error'],1e-10);self.assertLess(r['force_error'],1e-9)
    def test_recoil(self):
        m=Deform();r=m.evolve(sample(m),2);self.assertGreater(abs(r['body_momentum'][-1]),1e-4);np.testing.assert_allclose(r['body_momentum'],r['field_momentum'][0]-r['field_momentum'],atol=1e-13)
    def test_shape_force_gradient(self):
        m=Deform();y=sample(m);e=1e-6;z=np.zeros_like(y);z[-2]=e;self.assertAlmostEqual((m.energy(y+z).sum()-m.energy(y-z).sum())/(2*e),-m.forces(y)[1],places=9)
    def test_hamiltonian_derivative(self):
        m=Deform();y=sample(m);v=m.rhs(0,y);e=1e-6;self.assertAlmostEqual((m.energy(y+e*v).sum()-m.energy(y-e*v).sum())/(2*e),0,places=8)
    def test_canonical_gradients(self):
        m=Deform(n=17);y=sample(m);y[-3]+=.3;f=m.rhs(0,y);e=1e-6
        for i,j,scale in [(0,1,m.h),(2,3,m.h),(4,5,m.h)]:
            for k in (0,5,12):
                for block,other,sign in [(i,j,-1),(j,i,1)]:
                    z=np.zeros_like(y);z[block*m.n+k]=e
                    self.assertAlmostEqual((m.energy(y+z).sum()-m.energy(y-z).sum())/(2*e),sign*scale*f[other*m.n+k],places=8)
        for k,other,sign in [(-3,-4,1),(-1,-2,1)]:
            z=np.zeros_like(y);z[k]=e;self.assertAlmostEqual((m.energy(y+z).sum()-m.energy(y-z).sum())/(2*e),sign*f[other],places=8)
    def test_force(self):
        m=Deform();y=sample(m);self.assertAlmostEqual(m.momentum_rate(y),m.field_force(y),places=11)
    def test_independent_shift_force(self):
        m=Deform();y=sample(m);q,p,a,d,f,Q,B,pf,pm,v,s,ps=m.parts(y)
        def lab_energy(X):
            x=m.x-X;f=np.exp(m.contrast*np.cos(2*np.pi*x/m.length)+s*np.cos(4*np.pi*x/m.length)+m.coupling*q)
            return .5*m.h*np.sum(d*d/f+f*B*B)
        e=1e-5;self.assertAlmostEqual((lab_energy(e)-lab_energy(-e))/(2*e),m.field_force(y),places=9)
    def test_alias_guard(self):
        m=Deform(n=17,contrast=1.5,coupling=2);y=sample(m)
        with self.assertRaisesRegex(ValueError,'refine grid'):m.evolve(y,1,force_tol=1e-10)
        fine=Deform(n=65,contrast=1.5,coupling=2);r=fine.evolve(sample(fine),1,force_tol=1e-10);self.assertLess(r['max_stage_force_mismatch'],1e-10)
    def test_invalid(self):
        for kw in ({'inertia':0},{'stiffness':float('nan')}):
            with self.assertRaises(ValueError):Deform(**kw)
        m=Deform()
        with self.assertRaises(ValueError):m.initial(shape=3)
        with self.assertRaises(ValueError):m.evolve(m.initial(),force_tol=0)
    def test_polarization(self):
        m=Deform();y=sample(m);z=y.copy();a=z[:-4].reshape(6,-1);a[[2,3,4,5]]=a[[4,5,2,3]];np.testing.assert_allclose(m.evolve(y)['energy'],m.evolve(z)['energy'],atol=1e-12)
    def test_small_velocity(self):
        m=Deform();y=m.initial(velocity=1e-10);self.assertAlmostEqual(m.energy(y)[2]/(.5*m.mass*1e-20),1.)
    def test_shape_driven(self):
        m=Deform();x=2*np.pi*m.x/m.length;y=m.initial(dy=.3*np.cos(x));r=m.evolve(y,1);self.assertGreater(abs(r['shape'][-1]),1e-4)
if __name__=='__main__':unittest.main()
