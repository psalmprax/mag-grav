"""Multiple coupled elastic modes in the reduced R2.2 Hamiltonian.
Periodic 1D, flat background, illustrative profiles; not covariant matter.
A positive harmonic is cosine, a negative harmonic is sine.
"""
from dataclasses import dataclass
import unittest
import numpy as np
from scipy.integrate import solve_ivp
from r21_recoil import Recoil

@dataclass(frozen=True)
class Multimode(Recoil):
    harmonics: tuple=(2,-3)
    inertia: tuple=((2.,.15),(.15,1.5))
    stiffness: tuple=((3.,.4),(.4,4.))

    def __post_init__(self):
        super().__post_init__()
        hs=self.harmonics
        if not isinstance(hs,tuple) or not 1<=len(hs)<=6 or any(type(k) is not int or not 0<abs(k)<self.n//2 for k in hs) or len(set(hs))!=len(hs):
            raise ValueError('invalid mode harmonics')
        for name in ('inertia','stiffness'):
            a=np.asarray(getattr(self,name),float)
            if a.shape!=(len(hs),len(hs)) or not np.isfinite(a).all() or not np.array_equal(a,a.T): raise ValueError('invalid symmetric mode matrix')
            eig=np.linalg.eigvalsh(a)
            if eig[0]<.1 or eig[-1]>1e4: raise ValueError('mode matrix outside positive definite domain')
            # Canonical immutable copy, including when caller supplies mutable arrays.
            object.__setattr__(self,name,tuple(tuple(float(x) for x in row) for row in a))
    @property
    def k(self): return len(self.harmonics)
    @property
    def basis(self):
        x=2*np.pi*self.x/self.length
        return np.array([np.cos(j*x) if j>0 else np.sin(-j*x) for j in self.harmonics])
    @property
    def basis_x(self):
        x=2*np.pi*self.x/self.length; w=2*np.pi/self.length
        return np.array([-j*w*np.sin(j*x) if j>0 else -j*w*np.cos(-j*x) for j in self.harmonics])
    @property
    def state_size(self): return 6*self.n+2+2*self.k
    def parts(self,y):
        y=np.asarray(y,float)
        if y.shape!=(self.state_size,) or not np.isfinite(y).all() or np.max(abs(y))>1e8: raise ValueError('invalid state')
        q,p,ay,dy,az,dz=y[:6*self.n].reshape(6,-1); a=np.stack([ay,az]); d=np.stack([dy,dz]); X,P=y[6*self.n:6*self.n+2]; s=y[6*self.n+2:6*self.n+2+self.k]; ps=y[-self.k:]
        if np.max(abs(s))>2: raise ValueError('outside elastic mode domain')
        z=self.logb+s@self.basis+self.coupling*q
        if np.max(abs(z))>20: raise ValueError('unsupported exponential')
        f=np.exp(z); Q=self.deriv(q); B=self.deriv(a)
        pf=-self.h*(p@Q+np.sum(d*B)); pm=P-pf; v=pm/np.hypot(self.mass,pm)
        if abs(v)>.2: raise ValueError('outside reduced moving-material model')
        return q,p,a,d,f,Q,B,float(pf),float(pm),float(v),s,ps
    def initial(self,q=0.,p=0.,ay=0.,dy=0.,az=0.,dz=0.,position=0.,velocity=0.,shape=None,shape_momentum=None):
        if not np.isfinite(velocity) or abs(velocity)>.2: raise ValueError('unsupported velocity')
        arr=np.concatenate([np.broadcast_to(z,(self.n,)) for z in (q,p,ay,dy,az,dz)]).astype(float)
        q,p,ay,dy,az,dz=arr.reshape(6,-1)
        pf=-self.h*(p@self.deriv(q)+dy@self.deriv(ay)+dz@self.deriv(az))
        pm=self.mass*velocity/np.sqrt(1-velocity**2)
        s=np.zeros(self.k) if shape is None else np.asarray(shape,float); ps=np.zeros(self.k) if shape_momentum is None else np.asarray(shape_momentum,float)
        if s.shape!=(self.k,) or ps.shape!=(self.k,): raise ValueError('invalid shape vector')
        y=np.r_[arr,position,pf+pm,s,ps]; self.parts(y); return y
    def energy(self,y):
        q,p,a,d,f,Q,B,pf,pm,v,s,ps=self.parts(y)
        return np.array([self.h*np.sum(.5*(p*p+Q*Q+self.mu**2*q*q)+.25*self.lam*q**4),self.h*.5*np.sum(d*d/f+f*B*B),pm*(pm/(np.hypot(self.mass,pm)+self.mass)),.5*(ps@np.linalg.solve(self.inertia,ps)+s@np.asarray(self.stiffness)@s)])
    def forces(self,y):
        q,p,a,d,f,Q,B,pf,pm,v,s,ps=self.parts(y)
        pressure=.5*np.sum(d*d/f-f*B*B,axis=0)
        return float(self.h*((self.logb_x+s@self.basis_x)@pressure)),self.h*(self.basis@pressure)-np.asarray(self.stiffness)@s
    def field_force(self,y): return self.forces(y)[0]
    def rhs(self,t,y):
        q,p,a,d,f,Q,B,pf,pm,v,s,ps=self.parts(y)
        dp=self.deriv(Q)-self.mu**2*q-self.lam*q**3+.5*self.coupling*np.sum(d*d/f-f*B*B,axis=0)
        dd=self.deriv(f*B)
        qt=p+v*Q; pt=dp+v*self.deriv(p); at=d/f+v*B; dt=dd+v*self.deriv(d)
        return np.r_[qt,pt,at[0],dt[0],at[1],dt[1],v,0.,np.linalg.solve(self.inertia,ps),self.forces(y)[1]]
    def momentum_rate(self,y):
        q,p,a,d,f,Q,B,pf,pm,v,s,ps=self.parts(y)
        qt,pt,ayt,dyt,azt,dzt=self.rhs(0,y)[:6*self.n].reshape(6,-1)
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
        # Bound step by fastest coupled elastic frequency (symmetric generalized eigenproblem).
        from scipy.linalg import eigvalsh
        omega=np.sqrt(eigvalsh(np.asarray(self.stiffness),np.asarray(self.inertia))[-1])
        sol=solve_ivp(rhs,(0,t_end),np.r_[y,0.],method='DOP853',rtol=rtol,atol=.01*rtol,max_step=min(.3*self.h,.3/omega),t_eval=np.linspace(0,t_end,samples))
        if not sol.success: raise RuntimeError(sol.message)
        states=sol.y[:-1].T; energy=np.array([self.energy(s) for s in states]); field=np.array([self.parts(s)[7] for s in states]); body=np.array([self.parts(s)[8] for s in states]); total=field+body; impulse=sol.y[-1]; balance=field-field[0]-impulse
        return dict(time=sol.t,state=states,energy=energy,field_momentum=field,body_momentum=body,position=states[:,6*self.n],shape=states[:,6*self.n+2:6*self.n+2+self.k],total_momentum=total,force_integral=impulse,energy_error=float(np.max(abs(energy.sum(1)-energy[0].sum()))),momentum_error=float(np.max(abs(total-total[0]))),force_error=float(np.max(abs(balance))),max_stage_force_mismatch=max_force)

def sample(m):
    x=2*np.pi*m.x/m.length
    return m.initial(q=.12*np.sin(x),p=.03*np.cos(2*x),ay=.3*np.sin(x)+.1*np.cos(2*x),dy=.25*np.cos(x)+.08*np.sin(2*x),az=.1*np.cos(x),dz=.07*np.sin(x),shape=np.linspace(.04,.015,m.k))

class Tests(unittest.TestCase):
    def test_vacuum(self):
        m=Multimode();np.testing.assert_array_equal(m.evolve(m.initial(),.2)['state'],0)
    def test_exact_coupled_oscillator(self):
        from scipy.linalg import expm
        m=Multimode();s=np.array([.04,.02]);p=np.array([.2,-.1]);r=m.evolve(m.initial(shape=s,shape_momentum=p),1)
        A=np.block([[np.zeros((2,2)),np.linalg.inv(m.inertia)],[-np.asarray(m.stiffness),np.zeros((2,2))]])
        exact=np.array([(expm(t*A)@np.r_[s,p])[:2] for t in r['time']]);np.testing.assert_allclose(r['shape'],exact,atol=1e-11)
    def test_one_mode_limit(self):
        from r22_deform import Deform,sample as single
        old=Deform();m=Multimode(harmonics=(2,),inertia=((2.,),),stiffness=((3.,),));y=single(old)
        np.testing.assert_allclose(m.rhs(0,y),old.rhs(0,y),atol=1e-13)
        np.testing.assert_allclose(m.evolve(y,.5)['state'],old.evolve(y,.5)['state'],atol=1e-11)
    def test_energy(self):
        m=Multimode();r=m.evolve(sample(m),2);self.assertLess(r['energy_error'],1e-10);self.assertLess(r['force_error'],1e-9)
    def test_recoil(self):
        m=Multimode();r=m.evolve(sample(m),2);self.assertGreater(abs(r['body_momentum'][-1]),1e-4);np.testing.assert_allclose(r['body_momentum'],r['field_momentum'][0]-r['field_momentum'],atol=1e-13)
    def test_shape_gradient(self):
        m=Multimode();y=sample(m);e=1e-6
        for i in range(m.k):
            z=np.zeros_like(y);z[6*m.n+2+i]=e;self.assertAlmostEqual((m.energy(y+z).sum()-m.energy(y-z).sum())/(2*e),-m.forces(y)[1][i],places=9)
    def test_momentum_gradient(self):
        m=Multimode();y=sample(m);y[-2:]=[.2,-.1];e=1e-6
        for i in range(m.k):
            z=np.zeros_like(y);z[-m.k+i]=e;self.assertAlmostEqual((m.energy(y+z).sum()-m.energy(y-z).sum())/(2*e),m.rhs(0,y)[6*m.n+2+i],places=9)
    def test_hamiltonian_derivative(self):
        m=Multimode();y=sample(m);d=m.rhs(0,y);e=1e-6;self.assertAlmostEqual((m.energy(y+e*d).sum()-m.energy(y-e*d).sum())/(2*e),0,places=8)
    def test_shift_gradient(self):
        m=Multimode();y=sample(m);q,p,a,d,f,Q,B,pf,pm,v,s,ps=m.parts(y)
        def lab_energy(X):
            x=2*np.pi*(m.x-X)/m.length;f=np.exp(m.contrast*np.cos(x)+s[0]*np.cos(2*x)+s[1]*np.sin(3*x)+m.coupling*q);return .5*m.h*np.sum(d*d/f+f*B*B)
        e=1e-5;self.assertAlmostEqual((lab_energy(e)-lab_energy(-e))/(2*e),m.field_force(y),places=9)
    def test_basis_derivative(self):
        m=Multimode();np.testing.assert_allclose(m.deriv(m.basis),m.basis_x,atol=1e-13)
    def test_alias_guard(self):
        coarse=Multimode(n=17,contrast=1.5,coupling=2)
        with self.assertRaisesRegex(ValueError,'refine grid'):coarse.evolve(sample(coarse),.2,force_tol=1e-10)
        fine=Multimode(n=65,contrast=1.5,coupling=2);self.assertLess(fine.evolve(sample(fine),.2,force_tol=1e-10)['max_stage_force_mismatch'],1e-10)
    def test_invalid_matrices(self):
        for kw in ({'inertia':((1,2),(2,1))},{'stiffness':((1,0),(1,1))},{'stiffness':((1,0),(0,float('nan')))},{'inertia':((1,),)}):
            with self.assertRaises(ValueError):Multimode(**kw)
    def test_invalid_modes(self):
        for modes in ((2,2),(0,3),(2,99),(),[2,3]):
            with self.assertRaises(ValueError):Multimode(harmonics=modes)
        m=Multimode()
        with self.assertRaises(ValueError):m.initial(shape=[.1])
    def test_immutable_matrices(self):
        a=np.eye(2);m=Multimode(inertia=a);a[0,0]=2;self.assertEqual(m.inertia[0][0],1)
    def test_driven_second_mode(self):
        m=Multimode();x=2*np.pi*m.x/m.length;r=m.evolve(m.initial(dy=.3*np.cos(x)+.1*np.sin(2*x)),.5);self.assertGreater(abs(r['shape'][-1,1]),1e-5)
    def test_polarization(self):
        m=Multimode();y=sample(m);z=y.copy();a=z[:6*m.n].reshape(6,-1);a[[2,3,4,5]]=a[[4,5,2,3]];np.testing.assert_allclose(m.evolve(y,.5)['energy'],m.evolve(z,.5)['energy'],atol=1e-12)
if __name__=='__main__':unittest.main()
