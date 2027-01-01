"""Bounded transmon/control and synthetic calibration studies (not hardware data)."""
from __future__ import annotations
from dataclasses import dataclass,asdict
from itertools import product
import math
import numpy as np
from scipy.optimize import least_squares

def require(c,m):
    if not c:raise ValueError(m)

A=np.diag(np.sqrt([1.,2.]),1).astype(complex)
N=np.diag([0.,1.,2.])
X=A+A.T.conj()
Y=-1j*(A-A.T.conj())
SX=np.array([[1.,-1j],[-1j,1.]])/np.sqrt(2.)

@dataclass(frozen=True)
class Pulse:
    ns: int
    drag: float
    amplitude: float
    detune: float

def simulate(p:Pulse,alpha=-2*math.pi*.3,drive=1.,offset=0.,steps=96):
    """Three-level rotating-wave transmon, units rad/ns, zero-temperature
    coherent evolution only. Midpoint Hermitian exponential; no pulse hardware.
    """
    require(p.ns>0 and steps>=16 and alpha<0 and drive>0,"pulse parameters")
    dt=p.ns/steps;t=(np.arange(steps)+.5)*dt
    env=np.sin(np.pi*t/p.ns)**2
    # Integrated intended rotation pi/2. DRAG quadrature is derivative shaped.
    amp=(math.pi/p.ns)*p.amplitude*drive
    x=amp*env;y=p.drag*amp*(math.pi/p.ns)*np.sin(2*math.pi*t/p.ns)/alpha
    h=(alpha*np.diag([0.,0.,1.])+(p.detune+offset)*N)[None,:,:]+.5*x[:,None,None]*X+.5*y[:,None,None]*Y
    values,vectors=np.linalg.eigh(h)
    uu=(vectors*np.exp(-1j*dt*values)[:,None,:])@vectors.conj().transpose(0,2,1)
    U=np.eye(3,dtype=complex)
    for u in uu:U=u@U
    norm=float(np.max(np.abs(U.conj().T@U-np.eye(3))))
    require(norm<1e-10,"nonunitary propagator")
    block=U[:2,:2];population=float(np.trace(block.conj().T@block).real)
    fidelity=(population+abs(np.trace(SX.conj().T@block))**2)/6
    return dict(infidelity=max(0.,1-fidelity),leakage=max(0.,1-population/2),unitary_error=norm)

def control_panel():
    # Fixed duration cap and training perturbations, independently drawn
    # held-out offsets, alpha and drive variation. Not a real transmon fit.
    train=[(-2*math.pi*.3,1.,0.),(-2*math.pi*.285,.99,.001),(-2*math.pi*.315,1.01,-.001)]
    baseline=Pulse(24,0.,1.,0.)
    candidates=[Pulse(t,b,a,d) for t,b,a,d in product((16,20,24),(-1.,-.5,0.,.5,1.,1.5),(.98,1.,1.02),(-.003,0.,.003))]
    def metric(p,scenarios,steps):
        r=[simulate(p,*s,steps=steps) for s in scenarios]
        return dict(mean_infidelity=float(np.mean([x["infidelity"] for x in r])),
                    worst_infidelity=max(x["infidelity"] for x in r),
                    mean_leakage=float(np.mean([x["leakage"] for x in r])),
                    worst_leakage=max(x["leakage"] for x in r))
    ranked=[(metric(p,train,96),p) for p in candidates]
    m,best=min(ranked,key=lambda a:(a[0]["worst_infidelity"],a[0]["worst_leakage"],a[1].ns))
    baseline_train=metric(baseline,train,96)
    safe=[(m,p) for m,p in ranked if m["worst_leakage"]<=baseline_train["worst_leakage"] and
          m["worst_infidelity"]<=baseline_train["worst_infidelity"]]
    constrained=min(safe,key=lambda a:(a[0]["worst_infidelity"],a[0]["worst_leakage"],a[1].ns))[1]
    rng=np.random.default_rng(20270107)
    held=[(-2*math.pi*rng.uniform(.28,.32),rng.uniform(.98,1.02),rng.uniform(-.002,.002)) for _ in range(24)]
    low=simulate(best,steps=96);high=simulate(best,steps=384)
    base_held=metric(baseline,held,384);safe_held=metric(constrained,held,384)
    admitted=all(safe_held[k]<=base_held[k] for k in ("mean_infidelity","worst_infidelity","mean_leakage","worst_leakage")) and constrained!=baseline
    return dict(scope="coherent three-level rotating-wave model; no device pulse, decoherence or calibration measurement",
                candidates=len(candidates),training_scenarios=len(train),holdout_scenarios=len(held),
                baseline=asdict(baseline),selected=asdict(best),
                baseline_training=metric(baseline,train,192),selected_training=metric(best,train,192),
                baseline_holdout=base_held,selected_holdout=metric(best,held,384),
                constrained=asdict(constrained),constrained_holdout=safe_held,constrained_admitted=admitted,
                convergence_infidelity_abs=abs(low["infidelity"]-high["infidelity"]),
                convergence_leakage_abs=abs(low["leakage"]-high["leakage"]))

def decay_fit(t,p):
    def residual(v):return v[0]+v[1]*np.exp(-t/np.exp(v[2]))-p
    f=least_squares(residual,[.02,.92,math.log(120.)],
                    bounds=([0.,0.,math.log(5.)],[.25,1.,math.log(2000.)]))
    require(f.success and np.isfinite(f.x).all(),"decay fit")
    return float(np.exp(f.x[2]))

def calibration_panel():
    """Synthetic noisy relaxation measurements with time drift, missing samples,
    hidden targets and a later-time holdout. Uses no real longitudinal data."""
    rng=np.random.default_rng(20270108);rows=[]
    t=np.array([0,5,15,35,65,100,150,230,340,500,700],float)
    for s in range(32):
        base=rng.uniform(100,300);slope=rng.uniform(-.035,.035)
        truth=base*np.exp(slope*np.arange(20))
        estimates=[]
        for i in range(12):
            prob=.025+.92*np.exp(-t/truth[i])
            keep=rng.choice(len(t),9,replace=False)
            y=rng.binomial(2048,prob[keep])/2048
            estimates.append(decay_fit(t[keep],y))
        logfit=np.linalg.lstsq(np.c_[np.ones(12),np.arange(12)],np.log(estimates),rcond=None)[0]
        pred=np.exp(logfit[0]+logfit[1]*np.arange(12,20))
        stale=np.full(8,estimates[0])
        rows.append((np.mean(np.abs(stale/truth[12:]-1)),np.mean(np.abs(pred/truth[12:]-1))))
    a=np.asarray(rows)
    return dict(scope="synthetic hidden relaxation time; drift and missing observations; not real calibration history",
                panels=len(rows),holdout_days_per_panel=8,stale_relative_mae=float(a[:,0].mean()),
                fitted_relative_mae=float(a[:,1].mean()),wins=int(np.sum(a[:,1]<a[:,0])))

def leakage_markov(p_leak,p_recover,rounds):
    require(0<=p_leak<=1 and 0<=p_recover<=1 and rounds>=0,"leakage Markov domain")
    x=0.
    for _ in range(rounds):x=x*(1-p_recover)+(1-x)*p_leak
    return x

def heat_proxy(active_qubits, entanglers, measurements, duration_ns, mux=8):
    """Illustrative accounting only. Units and coefficients explicitly
    hypothetical; no cryostat, installed cables or measured load implied."""
    require(active_qubits>0 and min(entanglers,measurements)>=0 and duration_ns>0 and mux>0,"resource domain")
    lines=active_qubits+math.ceil(active_qubits/mux)
    static_mk_uw=lines*.03
    e_j=(entanglers*3e-15+measurements*1e-15)
    dynamic_uw=e_j/(duration_ns*1e-9)*1e6
    return dict(assumed_control_lines=lines,mk_static_uw=static_mk_uw,
                mk_dynamic_uw=dynamic_uw,mk_total_uw=static_mk_uw+dynamic_uw,
                assumed_mk_budget_uw=20.,within_assumed_budget=static_mk_uw+dynamic_uw<=20.,
                assumptions="30 nW static each line, 3 fJ entangler, 1 fJ measurement dissipated at mK stage; illustrative only")

if __name__=="__main__":
    import json
    a=control_panel();b=calibration_panel()
    print(json.dumps(dict(control=a,calibration=b,leakage_proxy=[dict(p_recover=p,persistent_after_100=leakage_markov(1e-3,p,100)) for p in (.01,.1,.9)]),indent=2))
