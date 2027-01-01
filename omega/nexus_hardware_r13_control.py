"""Constrained exchange-waveform design on a calibrated coherence envelope.

Historic T1/T2 are observed; fabrication, filters, thermal temperature and
exchange coupling are explicitly simulated. No claim of live device fitting.
"""
from dataclasses import dataclass,asdict
import math
import numpy as np
from scipy.linalg import expm
from scipy.optimize import differential_evolution
if __package__:
    from .nexus_hardware_r11_control import A,I,N,K,EX,TARGET,IDX
    from .nexus_hardware_r12_control import metrics
else:
    from nexus_hardware_r11_control import A,I,N,K,EX,TARGET,IDX
    from nexus_hardware_r12_control import metrics

@dataclass(frozen=True)
class Wave:
    ns:float
    amplitude:float
    detune:float
    coefficients:tuple
    chirp:float
    chirp2:float=0.

def draw(rng,n,observed):
    # EC/h in GHz; Josephson energy follows the nominal transmon approximation.
    # These are hypothetical fabrication tolerances, not fitted process data.
    ec=rng.uniform(.28,.33,(n,2)); ej_nom=(5.+ec)**2/(8*ec)
    ej=ej_nom*(1+rng.uniform(-.015,.015,(n,2)))
    freq=np.sqrt(8*ej*ec)-ec
    # Residual after calibration/tuning, independent of raw fabrication offset.
    detune=2*np.pi*(freq[:,0]-freq[:,1])*.004+rng.uniform(-.0015,.0015,n)
    idx=rng.integers(len(observed),size=(n,2))
    t1=observed[idx,0]*1000;t2=observed[idx,1]*1000
    inv_phi=np.maximum(1/np.minimum(t2,2*t1)-.5/t1,1e-12)
    return dict(alpha=-2*np.pi*ec,freq=freq,drive=rng.uniform(.98,1.02,n),offset=detune,
                t1=t1,tphi=1/inv_phi,tau=rng.uniform(.12,.45,n),temperature=rng.uniform(.012,.030,n))

def delivered(p,s,steps):
    if not (16<=steps and 12<=p.ns<=36 and .9<=p.amplitude<=1.1 and all(math.isfinite(x) for x in (p.ns,p.amplitude,p.detune,p.chirp,p.chirp2,*p.coefficients))):raise ValueError("wave domain")
    time=(np.arange(steps)+.5)/steps
    env=1+sum(v*np.cos(2*np.pi*(j+1)*time) for j,v in enumerate(p.coefficients))
    g=np.pi/4/p.ns*p.amplitude*env
    # Distinct continuous design and quantized digital setpoint; finite bandwidth.
    dac=.13/8191
    g=np.rint(g/dac)*dac;d=p.detune+p.chirp*np.cos(2*np.pi*time)+p.chirp2*np.cos(4*np.pi*time)
    d=np.rint(d/dac)*dac
    if np.min(g)<-dac or np.max(g)*1.02>.13:return None
    dt=p.ns/steps;alpha=np.exp(-dt/s["tau"])
    gg=np.empty((len(alpha),steps));dd=np.empty_like(gg);g0=np.zeros_like(alpha);d0=np.zeros_like(alpha)
    for k in range(steps):
        g0=alpha*g0+(1-alpha)*g[k];d0=alpha*d0+(1-alpha)*d[k]
        gg[:,k]=g0*s["drive"];dd[:,k]=d0+s["offset"]
    return gg,dd,dict(peak=float(np.max(gg)),slew=float(np.max(np.abs(np.diff(np.c_[np.zeros(len(gg)),gg],axis=1)))/dt),tail=float(np.max(np.abs(gg[:,-1]))),energy_proxy=float(np.mean(np.sum(gg**2,axis=1))*dt))

def coherent(p,s,steps=96):
    w=delivered(p,s,steps)
    if w is None:return None
    g,d,limits=w;dt=p.ns/steps;n=len(g)
    h=np.zeros((n,steps,2,2));h[:,:,0,0]=-d/2;h[:,:,1,1]=d/2;h[:,:,0,1]=h[:,:,1,0]=g
    j=np.zeros((n,steps,3,3));j[:,:,1,1]=s["alpha"][:,1,None]-d;j[:,:,2,2]=s["alpha"][:,0,None]+d
    j[:,:,0,1]=j[:,:,1,0]=j[:,:,0,2]=j[:,:,2,0]=np.sqrt(2)*g
    def prop(h):
        val,vec=np.linalg.eigh(h);v=(vec*np.exp(-1j*dt*val)[...,None,:])@vec.swapaxes(-1,-2)
        out=np.broadcast_to(np.eye(h.shape[-1],dtype=complex),(len(h),h.shape[-1],h.shape[-1])).copy()
        for k in range(steps):out=v[:,k]@out
        return out
    u=prop(h);v=prop(j)[:,0,0];pop=3+abs(v)**2
    tr=1+np.einsum("ij,nij->n",TARGET[1:3,1:3].conj(),u)+v
    return metrics((np.maximum(0,1-(pop+abs(tr)**2)/20),np.maximum(0,1-pop/4))),limits

def local_channel(dt,t1,tphi,freq,temp):
    """Finite-temperature oscillator Lindblad evolution, 3-level truncation."""
    if temp<0 or t1<=0 or tphi<=0 or freq<=0 or dt<0:raise ValueError("channel domain")
    nbar=0. if temp==0 or .04799243*freq/temp>700 else 1/math.expm1(.04799243*freq/temp)
    def rhs(r):
        out=np.zeros((3,3),complex)
        for op,rate in ((A,(1+nbar)/t1),(A.conj().T,nbar/t1),(N,2/tphi)):
            m=op.conj().T@op;out+=rate*(op@r@op.conj().T-.5*(m@r+r@m))
        return out
    gen=np.empty((9,9),complex)
    for i in range(9):
        r=np.zeros((3,3),complex);r.flat[i]=1;gen[:,i]=rhs(r).ravel()
    s=expm(dt*gen).reshape(3,3,3,3)
    if np.max(abs(np.einsum("xxij->ij",s)-I))>1e-10:raise ValueError("not trace preserving")
    choi=s.transpose(2,0,3,1).reshape(9,9)
    if np.min(np.linalg.eigvalsh(choi))<-1e-10:raise ValueError("not CP")
    return s

def open_system(p,s,steps=192):
    g,d,_=delivered(p,s,steps);dt=p.ns/steps;out=[]
    for i in range(len(g)):
        diff=np.kron(N,I)-np.kron(I,N)
        h=s["alpha"][i,0]*np.kron(K,I)+s["alpha"][i,1]*np.kron(I,K)+.5*d[i,:,None,None]*diff+g[i,:,None,None]*EX
        val,vec=np.linalg.eigh(h);uu=(vec*np.exp(-1j*dt*val)[:,None,:])@vec.conj().transpose(0,2,1)
        ch=[local_channel(dt,s["t1"][i,k],s["tphi"][i,k],s["freq"][i,k],s["temperature"][i]) for k in range(2)]
        rho=np.zeros((4,4,9,9),complex)
        for a in range(4):
            for b in range(4):rho[a,b,IDX[a],IDX[b]]=1
        for u in uu:
            rho=(u@rho@u.conj().T).reshape(4,4,3,3,3,3)
            rho=np.einsum("xyac,ijabcd->ijxbyd",ch[0],rho,optimize=True)
            rho=np.einsum("xybd,ijabcd->ijaxcy",ch[1],rho,optimize=True).reshape(4,4,9,9)
        v=rho[:,:,IDX,:][:,:,:,IDX]
        pop=float(sum(np.trace(v[a,a]).real for a in range(4)))
        ent=sum((TARGET[:,a].conj()@v[a,b]@TARGET[:,b]).real for a in range(4) for b in range(4))
        if abs(sum(np.trace(rho[a,a]).real for a in range(4))-4)>1e-8:raise ValueError("channel trace")
        out.append((max(0.,1-(pop+ent)/20),max(0.,1-pop/4)))
    return metrics(np.asarray(out).T)

def from_r12(d):
    return Wave(d["ns"],d["amplitude"],d["detune"],(d["c1"],d["c2"],d["c3"]),d["chirp"])

def optimize(observed,baseline,budget=60,policy="leakage"):
    if policy not in ("leakage","balanced"):raise ValueError("policy")
    reseed=0 if policy=="leakage" else 100
    train=draw(np.random.default_rng(130591+reseed),24,observed)
    bm,bl=coherent(baseline,train,96);n=0;feasible=[]
    def objective(x):
        nonlocal n
        n+=1
        ns,amplitude,detune,c2,c3,c4,c5,chirp,chirp2=map(float,x)
        p=Wave(ns,amplitude,detune,(-1-c2-c3-c4-c5,c2,c3,c4,c5),chirp,chirp2)
        v=coherent(p,train,80)
        if v is None:return 100.
        m,lim=v
        # Constraints are explicitly engineering hypotheses, not device specifications.
        excess=max(0.,lim["slew"]/.03-1)+max(0.,lim["tail"]/.003-1)+max(0.,lim["energy_proxy"]/(1.20*bl["energy_proxy"])-1)
        cost=m["mean_infidelity"]/bm["mean_infidelity"]+.35*m["worst_infidelity"]/bm["worst_infidelity"]+.12*m["mean_leakage"]/bm["mean_leakage"]+.05*m["worst_leakage"]/bm["worst_leakage"]+.12*(p.ns/24)+100*excess
        if policy=="balanced":cost=m["mean_infidelity"]/bm["mean_infidelity"]+.6*m["worst_infidelity"]/bm["worst_infidelity"]+.025*m["mean_leakage"]/bm["mean_leakage"]+.015*m["worst_leakage"]/bm["worst_leakage"]+.025*(p.ns/24)+100*excess
        if not excess:feasible.append((cost,p))
        return cost
    bounds=[(18,24) if policy=="leakage" else (20,28),(.985,1.055),(-.003,.003),(-.4,.15),(-.30,.15),(-.22,.15),(-.16,.13),(-.008,.008),(-.006,.006)]
    differential_evolution(objective,bounds,maxiter=budget,popsize=7,seed=130592+reseed,polish=False,tol=0,atol=0)
    if not feasible:raise ValueError("no feasible candidate")
    selected=min(feasible,key=lambda x:x[0])[1]
    held=draw(np.random.default_rng(130593+reseed),80,observed)
    base,base_lim=coherent(baseline,held,384);cand,lim=coherent(selected,held,384)
    check,_=coherent(selected,held,192)
    test=draw(np.random.default_rng(130594+reseed),20,observed)
    ob=open_system(baseline,test,384);oc=open_system(selected,test,384)
    oc0=open_system(selected,test,192)
    admissible=lim["peak"]<=.13 and lim["tail"]<=.003 and lim["slew"]<=.03 and lim["energy_proxy"]<=1.20*base_lim["energy_proxy"]
    return dict(policy=policy,scope="historical measured T1/T2 sample; synthetic fabrication, cryogenic temperature, coupling, control-filter and DAC assumptions; alternative exchange gate, not ECR",proposals=n,feasible=len(feasible),train_scenarios=24,holdout_scenarios=80,open_scenarios=20,baseline=asdict(baseline),selected=asdict(selected),coherent_baseline=base,coherent_candidate=cand,open_baseline=ob,open_candidate=oc,baseline_constraints=base_lim,candidate_constraints=lim,coherent_convergence=max(abs(check[k]-cand[k]) for k in check),open_convergence=max(abs(oc0[k]-oc[k]) for k in oc),constraint_admission=admissible,strict_admission=admissible and all(cand[k]<=base[k] and oc[k]<=ob[k] for k in base))

if __name__=="__main__":
    import json,sys
    from pathlib import Path
    raw=json.loads(Path(sys.argv[1]).read_text())
    observed=np.array([[q["T1"],q["T2"]] for q in raw["qubits"] if q["T1"]>0 and q["T2"]>0])
    baseline=from_r12(json.loads(Path(sys.argv[2]).read_text())["selected"])
    print(json.dumps(optimize(observed,baseline,policy=sys.argv[3] if len(sys.argv)>3 else "leakage"),indent=2))

def cnot_sequence():
    """Ideal two sqrt-iSWAP compilation, control first. Global phase ignored."""
    h=np.array([[1,1],[1,-1]],complex)/np.sqrt(2);x=np.array([[0,1],[1,0]],complex);sd=np.diag([1,-1j])
    i=np.eye(2);c=(np.kron(i,h),np.kron(h,i),np.kron(i,h),np.kron(x,i),None,np.kron(x,i),None,np.kron(h,i),np.kron(i,h),np.kron(sd,i),np.kron(i,sd),np.kron(i,h))
    goal=np.eye(4,dtype=complex);goal[[2,3]]=goal[[3,2]]
    u=np.eye(4,dtype=complex)
    for op in c:u=(TARGET if op is None else op)@u
    if abs(abs(np.trace(goal.conj().T@u))-4)>1e-10:raise ValueError("CNOT decomposition")
    return c,goal

def cnot_channel(p,s,steps=192):
    """Two exchange pulses and ideal local gates, with finite-T leakage retained
    between pulses. Returns Pauli-twirled *projected* subchannel plus leakage.
    Does not assert actual available exchange or leakage detection.
    """
    g,d,_=delivered(p,s,steps);dt=p.ns/steps
    if len(g)!=1:raise ValueError("one physical pair per channel")
    diff=np.kron(N,I)-np.kron(I,N)
    h=s["alpha"][0,0]*np.kron(K,I)+s["alpha"][0,1]*np.kron(I,K)+.5*d[0,:,None,None]*diff+g[0,:,None,None]*EX
    val,vec=np.linalg.eigh(h);uu=(vec*np.exp(-1j*dt*val)[:,None,:])@vec.conj().transpose(0,2,1)
    ch=[local_channel(dt,s["t1"][0,k],s["tphi"][0,k],s["freq"][0,k],s["temperature"][0]) for k in range(2)]
    rho=np.zeros((4,4,9,9),complex)
    for a in range(4):
        for b in range(4):rho[a,b,IDX[a],IDX[b]]=1
    seq,goal=cnot_sequence()
    for op in seq:
        if op is not None:
            # Local Clifford acts as identity on the non-computational level
            # of its own transmon, not jointly on the other leaked transmon.
            full=np.eye(9,dtype=complex)
            left=np.linalg.norm(op[:2,:2]-op[2:,2:])<1e-10 and np.max(np.abs(op[:2,2:]))<1e-10
            if left:
                a=op[:2,:2];b=np.eye(2)
                aa=np.eye(3,dtype=complex);aa[:2,:2]=b;bb=np.eye(3,dtype=complex);bb[:2,:2]=a
            else:
                a=op[::2,::2];aa=np.eye(3,dtype=complex);aa[:2,:2]=a;bb=np.eye(3,dtype=complex)
            full=np.kron(aa,bb)
            if np.max(abs(full[np.ix_(IDX,IDX)]-op))>1e-10:raise ValueError("local embedding")
            rho=full@rho@full.conj().T
            continue
        for u in uu:
            rho=(u@rho@u.conj().T).reshape(4,4,3,3,3,3)
            rho=np.einsum("xyac,ijabcd->ijxbyd",ch[0],rho,optimize=True)
            rho=np.einsum("xybd,ijabcd->ijaxcy",ch[1],rho,optimize=True).reshape(4,4,9,9)
    v=rho[:,:,IDX,:][:,:,:,IDX]
    if abs(sum(np.trace(rho[a,a]).real for a in range(4))-4)>1e-8:raise ValueError("CNOT trace")
    one=[np.eye(2),np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
    labels=[];probs=[]
    for j,a in enumerate(one):
        for k,b in enumerate(one):
            u=np.kron(a,b)@goal
            q=sum((u[:,i].conj()@v[i,jj]@u[:,jj]).real for i in range(4) for jj in range(4))/16
            if q<-1e-9:raise ValueError("negative twirl")
            labels.append("IXYZ"[j]+"IXYZ"[k]);probs.append(max(0.,q))
    leak=1-sum(probs)
    if not -1e-8<=leak<=1:raise ValueError("leak simplex")
    return dict(probabilities=dict(zip(labels,probs)),leakage=max(0.,leak),survival=sum(probs))
