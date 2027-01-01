"""Excitation-preserving robust exchange control with a separate open-system test.
Synthetic parameter variation; no experimental transmon or ECR claims.
"""
from dataclasses import dataclass,asdict
import math
import numpy as np
from scipy.optimize import differential_evolution
if __package__:
    from .nexus_hardware_r11_control import A,I,N,K,EX,TARGET,IDX
else:
    from nexus_hardware_r11_control import A,I,N,K,EX,TARGET,IDX

@dataclass(frozen=True)
class Pulse:
    ns:float=24.
    amplitude:float=.995
    detune:float=0.
    c1:float=0.
    c2:float=0.
    c3:float=0.
    chirp:float=0.

def wave(p,steps):
    if type(steps) is not int or steps<16 or not all(math.isfinite(v) for v in asdict(p).values()) or not 0<p.ns<=100 or not 0<p.amplitude<1.2:raise ValueError("pulse domain")
    t=(np.arange(steps)+.5)/steps
    env=1+p.c1*np.cos(2*np.pi*t)+p.c2*np.cos(4*np.pi*t)+p.c3*np.cos(6*np.pi*t)
    if env.min()<-1e-10:return None
    g=np.pi/4/p.ns*p.amplitude*env
    if g.max()*1.025>.13:return None
    return g,p.detune+p.chirp*np.cos(2*np.pi*t)

def scenarios(rng,n):
    return np.column_stack((-2*np.pi*rng.uniform(.28,.33,n),-2*np.pi*rng.uniform(.28,.33,n),rng.uniform(.98,1.02,n),rng.uniform(-.002,.002,n),rng.uniform(100000,300000,n),rng.uniform(90000,260000,n)))

def coherent(p,sc,steps=96):
    w=wave(p,steps)
    if w is None:return None
    g,d=w;g=sc[:,2,None]*g[None,:];d=d[None,:]+sc[:,3,None]
    dt=p.ns/steps
    # |01>,|10> and |11>,|02>,|20> blocks; |00> is fixed.
    h=np.zeros((len(sc),steps,2,2));h[:,:,0,0]=-d/2;h[:,:,1,1]=d/2;h[:,:,0,1]=h[:,:,1,0]=g
    j=np.zeros((len(sc),steps,3,3));j[:,:,1,1]=sc[:,1,None]-d;j[:,:,2,2]=sc[:,0,None]+d
    j[:,:,0,1]=j[:,:,1,0]=j[:,:,0,2]=j[:,:,2,0]=np.sqrt(2)*g
    def prop(h):
        val,vec=np.linalg.eigh(h);v=(vec*np.exp(-1j*dt*val)[...,None,:])@vec.swapaxes(-1,-2)
        out=np.broadcast_to(np.eye(h.shape[-1],dtype=complex),(len(sc),h.shape[-1],h.shape[-1])).copy()
        for k in range(steps):out=v[:,k]@out
        return out
    u=prop(h);v=prop(j)[:,0,0];pop=3+abs(v)**2
    tr=1+np.einsum("ij,nij->n",TARGET[1:3,1:3].conj(),u)+v
    return np.maximum(0,1-(pop+abs(tr)**2)/20),np.maximum(0,1-pop/4)

def metrics(values):
    f,l=values
    return dict(mean_infidelity=float(f.mean()),worst_infidelity=float(f.max()),mean_leakage=float(l.mean()),worst_leakage=float(l.max()))

def open_system(p,sc,steps=192):
    """Split unitary + exact local oscillator loss and number dephasing.
    Propagates all 16 logical matrix units; evaluates target channel fidelity.
    T1/Tphi synthetic, no assumption of hardware-calibrated waveform.
    """
    g,d=wave(p,steps);dt=p.ns/steps
    out=[]
    for a1,a2,drive,offset,t1,tphi in sc:
        diff=np.kron(N,I)-np.kron(I,N)
        h=a1*np.kron(K,I)+a2*np.kron(I,K)+.5*(d+offset)[:,None,None]*diff+drive*g[:,None,None]*EX
        val,vec=np.linalg.eigh(h);uu=(vec*np.exp(-1j*dt*val)[:,None,:])@vec.conj().transpose(0,2,1)
        rho=np.zeros((4,4,9,9),complex)
        for i in range(4):
            for j in range(4):rho[i,j,IDX[i],IDX[j]]=1
        eta=math.exp(-dt/t1);ks=[]
        for k in range(3):
            mat=np.zeros((3,3))
            for n in range(k,3):mat[n-k,n]=math.sqrt(math.comb(n,k)*(1-eta)**k*eta**(n-k))
            ks.append(mat)
        km=[np.kron(x,y) for x in ks for y in ks]
        nn=np.array([(i,j)for i in range(3)for j in range(3)])
        decay=np.exp(-dt/tphi*np.sum((nn[:,None]-nn[None,:])**2,axis=-1))
        for u in uu:
            rho=u@rho@u.conj().T
            rho=sum(k@rho@k.T for k in km)*decay
        v=rho[:,:,IDX,:][:,:,:,IDX]
        pop=float(sum(np.trace(v[i,i]).real for i in range(4)))
        ent=0.
        for i in range(4):
            for j in range(4):ent+=(TARGET[:,i].conj()@v[i,j]@TARGET[:,j]).real
        require_trace=sum(np.trace(rho[i,i]).real for i in range(4))
        if abs(require_trace-4)>1e-8:raise ValueError("non trace preserving channel")
        out.append((max(0.,1-(pop+ent)/20),max(0.,1-pop/4)))
    return metrics(np.asarray(out).T)

def optimize(budget=40):
    train=scenarios(np.random.default_rng(120391),20)
    baseline=Pulse()
    bm=metrics(coherent(baseline,train,96))
    n=0;feasible=[]
    def objective(x):
        nonlocal n
        n+=1
        p=Pulse(24,*map(float,x))
        v=coherent(p,train,64)
        if v is None:return 10
        m=metrics(v)
        value=m["mean_infidelity"]/bm["mean_infidelity"]+.3*m["worst_infidelity"]/bm["worst_infidelity"]+.1*m["mean_leakage"]/bm["mean_leakage"]
        if all(m[k]<=bm[k] for k in bm):feasible.append((value,p))
        return value
    bounds=[(.985,1.015),(-.0015,.0015),(-1.,.35),(-.4,.4),(-.25,.25),(-.008,.008)]
    differential_evolution(objective,bounds,maxiter=budget,popsize=7,seed=120392,polish=False,x0=[baseline.amplitude,0,0,0,0,0],tol=0,atol=0)
    # freeze selected on training only
    selected=min(feasible,key=lambda x:x[0])[1] if feasible else baseline
    held=scenarios(np.random.default_rng(120393),64)
    base=metrics(coherent(baseline,held,384));new=metrics(coherent(selected,held,384))
    co=metrics(coherent(selected,held,192))
    # independent synthetic dissipative test, same scenarios and duration
    test=scenarios(np.random.default_rng(120394),20)
    ob0=open_system(baseline,test);ob=open_system(baseline,test,384);oc=open_system(selected,test);oc2=open_system(selected,test,384)
    return dict(scope="synthetic coherent and dissipative two-transmon exchange, separate from historical ECR circuit model",proposals=n,feasible=len(feasible),train_scenarios=len(train),holdout_scenarios=len(held),open_scenarios=len(test),baseline=asdict(baseline),selected=asdict(selected),coherent_baseline=base,coherent_candidate=new,coherent_convergence=max(abs(co[k]-new[k]) for k in co),open_baseline=ob,open_candidate=oc2,open_convergence=max(max(abs(oc[k]-oc2[k]) for k in oc),max(abs(ob0[k]-ob[k]) for k in ob)),admission=selected!=baseline and all(new[k]<=base[k] for k in base) and all(oc2[k]<=ob[k] for k in ob))

if __name__=="__main__":
    import json
    print(json.dumps(optimize(),indent=2))
