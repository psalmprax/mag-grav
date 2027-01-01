"""Coherent two-transmon exchange, robust control and synthetic experimental design.
Alternative exchange native entangler, not an ECR implementation or hardware measurement.
"""
from dataclasses import dataclass,asdict
from itertools import product
import math
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import chi2

A=np.diag(np.sqrt([1.,2.]),1).astype(complex);I=np.eye(3);N=np.diag([0.,1.,2.]);K=np.diag([0.,0.,1.])
EX=np.kron(A.conj().T,A)+np.kron(A,A.conj().T)
TARGET=np.array([[1,0,0,0],[0,2**-.5,-1j*2**-.5,0],[0,-1j*2**-.5,2**-.5,0],[0,0,0,1]],dtype=complex)
IDX=[0,1,3,4]

@dataclass(frozen=True)
class Exchange:
    ns:int
    shape:str
    amplitude:float
    detune:float

def simulate(p,alpha1=-2*math.pi*.3,alpha2=-2*math.pi*.31,drive=1.,offset=0.,steps=96):
    if p.ns<=0 or p.shape not in ("flat","sin2","sin4") or not 0<p.amplitude<1.2 or not (alpha1<0 and alpha2<0 and drive>0 and steps>=16):raise ValueError("control domain")
    dt=p.ns/steps;t=(np.arange(steps)+.5)*dt
    env=np.ones(steps) if p.shape=="flat" else np.sin(np.pi*t/p.ns)**int(p.shape[-1])
    g=(math.pi/4)/p.ns*p.amplitude*drive*env/env.mean()
    # Cap assumed exchange coupling amplitude.
    if g.max()>.13:raise ValueError("coupling exceeds illustrative envelope")
    d=p.detune+offset
    diag=alpha1*np.kron(K,I)+alpha2*np.kron(I,K)+.5*d*(np.kron(N,I)-np.kron(I,N))
    h=diag[None,:,:]+g[:,None,None]*EX
    val,vec=np.linalg.eigh(h);u=(vec*np.exp(-1j*dt*val)[:,None,:])@vec.conj().transpose(0,2,1)
    U=np.eye(9,dtype=complex)
    for x in u:U=x@U
    err=float(np.max(np.abs(U.conj().T@U-np.eye(9))))
    if err>1e-10:raise ValueError("propagator")
    v=U[np.ix_(IDX,IDX)];pop=float(np.trace(v.conj().T@v).real)
    fidelity=(pop+abs(np.trace(TARGET.conj().T@v))**2)/20
    return dict(infidelity=max(0.,1-fidelity),leakage=max(0.,1-pop/4),peak_g_rad_ns=float(g.max()),unitary_error=err)

def metric(p,scenarios,steps):
    a=[simulate(p,*s,steps=steps)for s in scenarios]
    return {f"{kind}_{key}":float(fn([r[key]for r in a]))for key in ("infidelity","leakage")for kind,fn in (("mean",np.mean),("worst",max))}

def exchange_panel():
    baseline=Exchange(24,"flat",1.,0.)
    candidates=[Exchange(t,s,a,d)for t,s,a,d in product((16,20,24),("flat","sin2","sin4"),(.98,1.,1.02),(-.001,0.,.001))]
    train=[(-2*math.pi*.30,-2*math.pi*.31,1.,0.),(-2*math.pi*.28,-2*math.pi*.30,.985,.0015),
           (-2*math.pi*.32,-2*math.pi*.29,1.015,-.0015),(-2*math.pi*.29,-2*math.pi*.33,1.,.002)]
    base=metric(baseline,train,96);valid=[]
    for p in candidates:
        try:r=metric(p,train,96)
        except ValueError:continue
        valid.append((p,r))
    # Worst leakage and worst infidelity must both be nonworse on training.
    allowed=[(p,r)for p,r in valid if r["worst_leakage"]<=base["worst_leakage"] and r["worst_infidelity"]<=base["worst_infidelity"]]
    selected=min(allowed,key=lambda x:(x[1]["worst_infidelity"],x[1]["worst_leakage"],x[0].ns))[0]
    rng=np.random.default_rng(311111)
    held=[(-2*math.pi*rng.uniform(.28,.33),-2*math.pi*rng.uniform(.28,.33),rng.uniform(.98,1.02),rng.uniform(-.002,.002))for _ in range(32)]
    base_h=metric(baseline,held,384);cand_h=metric(selected,held,384)
    check=metric(selected,held,192);err=max(abs(check[k]-cand_h[k])for k in check)
    return dict(scope="coherent 3x3 coupled transmons, exchange native gate, no ECR or real material/device claim",
                candidates=len(candidates),valid_candidates=len(valid),training=len(train),holdout=len(held),baseline=asdict(baseline),selected=asdict(selected),baseline_holdout=base_h,
                selected_holdout=cand_h,convergence_max_abs=err,strict_admission=selected!=baseline and all(cand_h[k]<=base_h[k]for k in base_h))

# Parameter v is [log(T ns), frequency rad/ns, contrast, offset].
def probability(v,t,phase,chirp=0.):
    return v[3]+v[2]*np.exp(-t/np.exp(v[0]))*np.cos(v[1]*t+phase+chirp*t*t)

def derivative(v,t,phase):
    e=np.exp(-t/np.exp(v[0]));u=v[1]*t+phase
    return np.array([v[2]*e*np.cos(u)*t/np.exp(v[0]),-v[2]*e*np.sin(u)*t,e*np.cos(u),1.])

def plan(v,budget=16):
    candidates=[(float(t),float(p))for t in np.linspace(0,650,27)for p in (0.,math.pi/2)]
    F=np.diag([.01,100.,.01,.01]);selected=[]
    for _ in range(budget):
        best=None
        for t,p in candidates:
            y=np.clip(probability(v,t,p),1e-6,1-1e-6);g=derivative(v,t,p);U=np.outer(g,g)/(y*(1-y))
            k=np.linalg.slogdet(F+U)[1]
            if best is None or k>best[0]:best=k,t,p,U
        _,t,p,U=best;selected.append((t,p));F+=U
    return selected

def fit(points,y,nom):
    t,p=np.asarray(points).T
    lo=[math.log(80),.013,.25,.44];hi=[math.log(750),.027,.47,.56]
    res=least_squares(lambda v:probability(v,t,p)-y,nom,bounds=(lo,hi),max_nfev=100)
    if not res.success:raise ValueError("fit")
    return res.x

def experiment_panel():
    rng=np.random.default_rng(311122);nom=np.array([math.log(260),.02,.40,.50])
    design=plan(nom);uniform=[(float(t),p)for t in np.linspace(0,650,8)for p in (0.,math.pi/2)]
    held=[(float(t),p)for t in np.linspace(15,625,21)for p in (.2,1.7)]
    tt,pp=np.asarray(held).T;rows=[];reject=accept=0
    for _ in range(32):
        v=np.array([math.log(rng.uniform(180,420)),rng.uniform(.017,.023),rng.uniform(.36,.44),rng.uniform(.48,.52)])
        metrics=[]
        for points in (uniform,design):
            t,p=np.asarray(points).T;y=rng.binomial(1024,probability(v,t,p))/1024
            est=fit(points,y,nom)
            err=float(np.mean(np.abs(probability(est,tt,pp)-probability(v,tt,pp))))
            metrics.append([err,abs(math.exp(est[0]-v[0])-1),abs(est[1]/v[1]-1)])
        rows.append(metrics)
        # Blind held-out falsification against a fitted stationary model:
        # known truth here only generates observations, not the fitted prediction.
        t,p=np.asarray(design).T;y=rng.binomial(1024,probability(v,t,p))/1024
        est=fit(design,y,nom);pred=np.clip(probability(est,tt,pp),1e-5,1-1e-5)
        for chirp in (0.,3e-5):
            obs=rng.binomial(1024,probability(v,tt,pp,chirp))/1024
            stat=float(np.sum((obs-pred)**2*1024/(pred*(1-pred))))
            # Conservative illustrative threshold; fitted parameter uncertainty
            # is not included in this statistic, so report empirical controls.
            flagged=stat>chi2.ppf(.999,len(held))
            if chirp:reject+=flagged
            else:accept+=not flagged
    a=np.asarray(rows)
    return dict(scope="synthetic stationary Ramsey experiment design; equal 16x1024 training observations per arm; empirical later heldout falsification",
                panels=32,uniform_points=uniform,d_optimal_points=design,shots_per_training=16*1024,
                uniform_mae=a[:,0,:].mean(axis=0).tolist(),designed_mae=a[:,1,:].mean(axis=0).tolist(),
                prediction_wins=int(np.sum(a[:,1,0]<a[:,0,0])),stationary_controls_accepted=int(accept),chirp_controls_rejected=int(reject))

if __name__=="__main__":
    import json
    print(json.dumps(dict(exchange=exchange_panel(),experimental_design=experiment_panel()),indent=2))

def exchange_confirmation():
    """Independent confirmation after the first pulse failed worst/mean Pareto admission."""
    rng=np.random.default_rng(311191)
    def draw(n):return [(-2*math.pi*rng.uniform(.28,.33),-2*math.pi*rng.uniform(.28,.33),rng.uniform(.98,1.02),rng.uniform(-.002,.002))for _ in range(n)]
    train=draw(16);baseline=Exchange(24,"flat",1.,0.);bm=metric(baseline,train,96);valid=[]
    candidates=[Exchange(t,s,a,d)for t,s,a,d in product((18,20,22,24),("flat","sin2","sin4"),(.995,1.,1.005),(-.0005,0.,.0005))]
    for p in candidates:
        try:r=metric(p,train,96)
        except ValueError:continue
        if all(r[k]<=bm[k]for k in bm):valid.append((p,r))
    selected=min(valid,key=lambda pr:(pr[1]["mean_infidelity"],pr[1]["worst_infidelity"],pr[1]["worst_leakage"],pr[0].ns))[0]
    held=draw(48);b=metric(baseline,held,384);r=metric(selected,held,384);co=metric(selected,held,192)
    return dict(scope="fresh coherent two-transmon exchange confirmation after first refusal; heldout not reused",candidates=len(candidates),training_scenarios=len(train),holdout_scenarios=len(held),feasible_training=len(valid),baseline=asdict(baseline),selected=asdict(selected),baseline_holdout=b,selected_holdout=r,
                convergence_max_abs=max(abs(r[k]-co[k])for k in r),strict_admission=selected!=baseline and all(r[k]<=b[k]for k in b))
