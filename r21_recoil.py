"""Periodic 1D scalar/Maxwell fields plus a translating rigid material profile.
Canonical comoving Hamiltonian; normalized c=1, unit transverse area.
Nonrelativistic rigid-body kinetic energy, not a covariant material model.
"""
from dataclasses import dataclass
import unittest
import numpy as np
from scipy.integrate import solve_ivp

@dataclass(frozen=True)
class Recoil:
    n:int=65
    length:float=12.
    mass:float=20.
    contrast:float=.5
    coupling:float=.4
    mu:float=.3
    lam:float=.1
    def __post_init__(self):
        if type(self.n) is not int or not 9<=self.n<=1025 or self.n%2!=1: raise ValueError('odd grid required')
        if not np.isfinite([self.length,self.mass,self.contrast,self.coupling,self.mu,self.lam]).all() or not 1<=self.length<=100 or not .1<=self.mass<=1e6 or abs(self.contrast)>2 or abs(self.coupling)>5 or not 0<=self.mu<=10 or not 0<=self.lam<=10: raise ValueError('unsupported parameters')
    @property
    def h(self): return self.length/self.n
    @property
    def x(self): return np.arange(self.n)*self.h
    @property
    def logb(self): return self.contrast*np.cos(2*np.pi*self.x/self.length)
    @property
    def logb_x(self): return -self.contrast*2*np.pi/self.length*np.sin(2*np.pi*self.x/self.length)
    def deriv(self,a):
        k=2*np.pi*np.fft.fftfreq(self.n,d=self.h)
        return np.fft.ifft(1j*k*np.fft.fft(a,axis=-1),axis=-1).real
    def parts(self,y):
        y=np.asarray(y,float)
        if y.shape!=(6*self.n+2,) or not np.isfinite(y).all() or np.max(abs(y))>1e8: raise ValueError('invalid state')
        q,p,ay,dy,az,dz=y[:-2].reshape(6,-1); a=np.stack([ay,az]); d=np.stack([dy,dz]); z=self.logb+self.coupling*q
        if np.max(abs(z))>20: raise ValueError('unsupported exponential')
        f=np.exp(z); Q=self.deriv(q); B=self.deriv(a)
        pf=-self.h*(p@Q+np.sum(d*B)); v=(y[-1]-pf)/self.mass
        if abs(v)>.2: raise ValueError('outside low-speed model')
        return q,p,a,d,f,Q,B,float(pf),float(v)
    def initial(self,q=0.,p=0.,ay=0.,dy=0.,az=0.,dz=0.,position=0.,velocity=0.):
        arr=np.concatenate([np.broadcast_to(z,(self.n,)) for z in (q,p,ay,dy,az,dz)]).astype(float)
        q,p,ay,dy,az,dz=arr.reshape(6,-1)
        pf=-self.h*(p@self.deriv(q)+dy@self.deriv(ay)+dz@self.deriv(az))
        y=np.r_[arr,position,pf+self.mass*velocity]; self.parts(y); return y
    def energy(self,y):
        q,p,a,d,f,Q,B,pf,v=self.parts(y)
        return np.array([self.h*np.sum(.5*(p*p+Q*Q+self.mu**2*q*q)+.25*self.lam*q**4),self.h*.5*np.sum(d*d/f+f*B*B),.5*self.mass*v*v])
    def field_force(self,y):
        """Independent continuum field force from explicit background derivative."""
        q,p,a,d,f,Q,B,pf,v=self.parts(y)
        return float(self.h*.5*np.sum(self.logb_x*np.sum(d*d/f-f*B*B,axis=0)))
    def rhs(self,t,y):
        q,p,a,d,f,Q,B,pf,v=self.parts(y); g=self.coupling
        dp=self.deriv(Q)-self.mu**2*q-self.lam*q**3+.5*g*np.sum(d*d/f-f*B*B,axis=0)
        dd=self.deriv(f*B)
        qt=p+v*Q; pt=dp+v*self.deriv(p); at=d/f+v*B; dt=dd+v*self.deriv(d)
        return np.r_[qt,pt,at[0],dt[0],at[1],dt[1],v,0.]
    def momentum_rate(self,y):
        """Exact semidiscrete derivative of field momentum using actual RHS."""
        q,p,a,d,f,Q,B,pf,v=self.parts(y)
        qt,pt,ayt,dyt,azt,dzt=self.rhs(0,y)[:-2].reshape(6,-1)
        return float(-self.h*(pt@Q+p@self.deriv(qt)+np.sum(np.stack([dyt,dzt])*B+d*self.deriv(np.stack([ayt,azt])))))
    def evolve(self,y,t_end=1.,rtol=1e-10,samples=81):
        self.parts(y)
        if not np.isfinite([t_end,rtol]).all() or not 0<t_end<=20 or not 1e-13<=rtol<=1e-5 or type(samples) is not int or not 2<=samples<=1001 or t_end/self.h>2000: raise ValueError('unsupported time/grid')
        def rhs(t,z): return np.r_[self.rhs(t,z[:-1]),self.field_force(z[:-1])]
        sol=solve_ivp(rhs,(0,t_end),np.r_[y,0.],method='DOP853',rtol=rtol,atol=.01*rtol,max_step=.3*self.h,t_eval=np.linspace(0,t_end,samples))
        if not sol.success: raise RuntimeError(sol.message)
        states=sol.y[:-1].T; energy=np.array([self.energy(s) for s in states]); field=np.array([self.parts(s)[-2] for s in states]); body=np.array([self.mass*self.parts(s)[-1] for s in states]); total=field+body; impulse=sol.y[-1]; balance=field-field[0]-impulse
        return dict(time=sol.t,state=states,energy=energy,field_momentum=field,body_momentum=body,position=states[:,-2],total_momentum=total,force_integral=impulse,energy_error=float(np.max(abs(energy.sum(1)-energy[0].sum()))),momentum_error=float(np.max(abs(total-total[0]))),force_error=float(np.max(abs(balance))))

def sample(m):
    x=2*np.pi*m.x/m.length
    return m.initial(q=.12*np.sin(x),p=.03*np.cos(2*x),ay=.3*np.sin(x)+.1*np.cos(2*x),dy=.25*np.cos(x)+.08*np.sin(2*x),az=.1*np.cos(x),dz=.07*np.sin(x))

class Tests(unittest.TestCase):
    def test_derivative(self):
        m=Recoil();x=2*np.pi*m.x/m.length;np.testing.assert_allclose(m.deriv(np.sin(3*x)),3*2*np.pi/m.length*np.cos(3*x),atol=1e-13)
    def test_skew(self):
        m=Recoil();r=np.random.default_rng(42);u,v=r.normal(size=(2,m.n));self.assertAlmostEqual(u@m.deriv(v),-v@m.deriv(u),places=11)
    def test_vacuum(self):
        m=Recoil();r=m.evolve(m.initial());np.testing.assert_array_equal(r['state'],0)
    def test_free_body(self):
        m=Recoil();r=m.evolve(m.initial(position=2,velocity=.1),2);np.testing.assert_allclose(r['position'],2+.1*r['time'],atol=1e-13);self.assertLess(r['energy_error'],1e-13)
    def test_recoil(self):
        m=Recoil();r=m.evolve(sample(m),3);self.assertGreater(abs(r['body_momentum'][-1]),1e-4);np.testing.assert_allclose(r['body_momentum'],r['field_momentum'][0]-r['field_momentum'],atol=1e-13)
    def test_energy(self):
        m=Recoil();r=m.evolve(sample(m),3);self.assertLess(r['energy_error'],1e-10);self.assertLess(r['momentum_error'],1e-13)
    def test_force(self):
        m=Recoil();y=sample(m);self.assertAlmostEqual(m.momentum_rate(y),m.field_force(y),places=11)
    def test_force_integral(self):
        m=Recoil();r=m.evolve(sample(m),3);self.assertLess(r['force_error'],1e-9)
    def test_uniform(self):
        m=Recoil(contrast=0,coupling=0);r=m.evolve(sample(m),2);np.testing.assert_allclose(r['body_momentum'],0,atol=1e-12);self.assertEqual(m.field_force(sample(m)),0)
    def test_polarization(self):
        m=Recoil();y=sample(m);z=y.copy();a=z[:-2].reshape(6,-1);a[[2,3,4,5]]=a[[4,5,2,3]];r=m.evolve(y);s=m.evolve(z);np.testing.assert_allclose(r['energy'],s['energy'],atol=1e-12)
    def test_gauge(self):
        m=Recoil();y=sample(m);z=y.copy();z[2*m.n:3*m.n]+=2;np.testing.assert_allclose(m.rhs(0,y),m.rhs(0,z),atol=1e-11)
    def test_hamiltonian_derivative(self):
        m=Recoil();y=sample(m);v=m.rhs(0,y);eps=1e-6;self.assertAlmostEqual((m.energy(y+eps*v).sum()-m.energy(y-eps*v).sum())/(2*eps),0,places=8)
    def test_canonical_gradients(self):
        m=Recoil(n=17);y=sample(m);y[-1]+=.3;f=m.rhs(0,y);eps=1e-6
        for i,j in [(0,1),(2,3),(4,5)]:
            for k in (0,5,12):
                for block,other,sign in [(i,j,-1),(j,i,1)]:
                    z=np.zeros_like(y);z[block*m.n+k]=eps
                    grad=(m.energy(y+z).sum()-m.energy(y-z).sum())/(2*eps)
                    self.assertAlmostEqual(grad,sign*m.h*f[other*m.n+k],places=8)
    def test_exact_wave(self):
        m=Recoil(contrast=0,coupling=0);k=2*np.pi/m.length; a=.1*np.sin(k*m.x);d=-.1*k*np.cos(k*m.x);r=m.evolve(m.initial(ay=a,dy=d),2)
        np.testing.assert_allclose(r['state'][-1,2*m.n:3*m.n],.1*np.sin(k*(m.x-2)),atol=1e-10)
    def test_invalid(self):
        for kw in ({'n':32},{'mass':0},{'contrast':3},{'lam':-1}):
            with self.assertRaises(ValueError): Recoil(**kw)
        with self.assertRaises(ValueError): Recoil().initial(velocity=.3)
    def test_translation(self):
        m=Recoil();y=sample(m);z=y.copy();z[-2]+=5;np.testing.assert_array_equal(m.rhs(0,y),m.rhs(0,z))
    def test_independent_shift_force(self):
        m=Recoil();y=sample(m);q,p,a,d,f,Q,B,pf,v=m.parts(y)
        def lab_energy(X):
            f=np.exp(m.contrast*np.cos(2*np.pi*(m.x-X)/m.length)+m.coupling*q)
            return .5*m.h*np.sum(d*d/f+f*B*B)
        eps=1e-5; self.assertAlmostEqual((lab_energy(eps)-lab_energy(-eps))/(2*eps),m.field_force(y),places=9)
    def test_zero_total_momentum(self):
        m=Recoil();y=sample(m);y[-1]=0.;r=m.evolve(y,3)
        np.testing.assert_allclose(r['body_momentum'],-r['field_momentum'],atol=1e-13)
        self.assertGreater(abs(r['body_momentum'][-1]-r['body_momentum'][0]),1e-4)
    def test_alias_refinement(self):
        errors=[]
        for n in (17,33):
            m=Recoil(n=n,contrast=1.5,coupling=2);r=m.evolve(sample(m),3);errors.append(r['force_error'])
        self.assertGreater(errors[0],1e-8);self.assertLess(errors[1],1e-10)
    def test_comoving_wave(self):
        m=Recoil(contrast=0,coupling=0);k=2*np.pi/m.length;v=.1;a=.1*np.sin(k*m.x);d=-.1*k*np.cos(k*m.x);r=m.evolve(m.initial(ay=a,dy=d,velocity=v),2)
        np.testing.assert_allclose(r['state'][-1,2*m.n:3*m.n],.1*np.sin(k*(m.x-(1-v)*2)),atol=1e-10)
        np.testing.assert_allclose(r['position'],v*r['time'],atol=1e-12)
if __name__=='__main__': unittest.main()
