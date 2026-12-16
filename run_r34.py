"""Reproducible benchmark and independent continuum collocation check."""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_bvp
from r34_collective import Model


def independent(m):
    # Interior f=u/r equation, with exact finite-box exterior eliminated.
    # Unknown q fixed by integral of r² f², not the discrete q relation.
    x=np.linspace(0,1,100); f=2.3*np.sinc(.65*x)
    y=np.vstack((f,np.gradient(f,x),x**3/3*f*f))
    S=np.zeros((3,3)); S[1,1]=-2
    a=m.m/np.tanh(m.m*(m.L-1))
    def fun(r,y,p):
        f,v,z=y; q=p[0]
        return np.vstack((v,-(m.k0sq+m.g*q)*f+f**3,r*r*f*f))
    def bc(ya,yb,p):
        return np.array([ya[1],ya[2],yb[1]+(1+a)*yb[0],m.K*(p[0]-m.q0)-m.g*yb[2]/2])
    sol=solve_bvp(fun,bc,x,y,p=[.8],S=S,tol=1e-10,max_nodes=20000)
    if not sol.success or sol.y[0,-1]<.1: raise RuntimeError(sol.message)
    return dict(q=float(sol.p[0]),surface=float(sol.y[0,-1]),center=float(sol.y[0,0]),boundary_residual=float(np.max(abs(bc(sol.y[:,0],sol.y[:,-1],sol.p)))),max_rms_residual=float(max(sol.rms_residuals)),nodes=int(len(sol.x)))


def main():
    m=Model(q0=.6)
    out=dict(scope='manufactured dimensionless toy, no calibrated material or gravitational prediction',parameters=dict(m.__dict__),continuum_q_threshold=(m.continuum_threshold()-m.k0sq)/m.g,static_scan=[dict(q0=q,**Model(q0=q).static()) for q in (0,.38,.4,.6,.8)],refinement=[dict(n=n,**Model(n=n,q0=.6).static()) for n in (16,32,64,128)],box_sensitivity=[dict(L=L,**Model(L=L,q0=.6).static()) for L in (2,3,4,6,8)],independent_continuum=independent(m),transient=Model().evolve(qinit=.8,tmax=12),biased_transient=m.evolve(qinit=.8,tmax=12),zero_seed=Model().evolve(qinit=.8,seed=0,tmax=12))
    # Independent check against exact harmonic solution when field is identically zero.
    z=out['zero_seed']['samples']; out['zero_seed_harmonic_error']=max(abs(s['q']-.8*np.cos(np.sqrt(20/4)*s['t'])) for s in z)
    a=out['refinement']; out['grid_order']=float(np.log2(abs(a[1]['surface']-a[2]['surface'])/abs(a[2]['surface']-a[3]['surface'])))
    out['relative_continuum_discrepancy']=abs(a[-1]['surface']-out['independent_continuum']['surface'])/abs(out['independent_continuum']['surface'])
    assert out['relative_continuum_discrepancy']<1e-4
    assert out['zero_seed_harmonic_error']<1e-8
    Path(__file__).with_name('results_r34.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print(json.dumps({k:out[k] for k in ('continuum_q_threshold','independent_continuum','grid_order','relative_continuum_discrepancy','zero_seed_harmonic_error')},indent=2))
if __name__=='__main__': main()
