"""Synthetic, conventional metrology and dissipation tests; no physical claims."""
import numpy as np
from scipy.stats import t as student_t

def calibrate(reading,sign,time,temperature):
    reading,sign,time,temperature=(np.asarray(a,float) for a in (reading,sign,time,temperature))
    if reading.ndim!=1 or len(reading)<=4 or any(a.shape!=reading.shape or not np.isfinite(a).all() for a in (reading,sign,time,temperature)):
        raise ValueError("calibration needs finite aligned observations and residual degrees of freedom")
    X=np.column_stack([sign,np.ones_like(sign),time,temperature])
    coef,_,rank,_=np.linalg.lstsq(X,reading,rcond=None)
    if rank!=4:raise ValueError("unidentifiable calibration")
    r=reading-X@coef
    variance=float(r@r/(len(r)-4))
    _,R=np.linalg.qr(X,mode="reduced")
    e=np.eye(4)[0]
    se=float(np.sqrt(variance)*np.linalg.norm(np.linalg.solve(R.T,e)))
    if not np.isfinite(coef).all() or not np.isfinite(se):raise ValueError("nonfinite calibration")
    return float(coef[0]),se

def run(seeds=128):
    base=[];better=[];coverage=0;vector_base=[];vector_fit=[];damping_base=[];damping_fit=[]
    for seed in range(seeds):
        r=np.random.default_rng(91241+seed);n=64
        signal=0.005+r.uniform(-.001,.001);time=np.linspace(-1,1,n)
        # Imperfect order and correlated nuisance; no real gravity measurement.
        sign=np.r_[np.ones(40),-np.ones(24)]
        temp=.7*time+r.normal(0,.2,n)
        reading=signal*sign+.008+.003*time+.002*temp+r.normal(0,.0007,n)
        naive=float(np.mean(reading*sign));estimate,se=calibrate(reading,sign,time,temp)
        base.append(abs(naive-signal));better.append(abs(estimate-signal))
        coverage+=abs(estimate-signal)<=student_t.ppf(.975,n-4)*se
        # Vector sensor gain and cross-axis calibration under known orientations.
        truth=r.normal(0,1,(n,3));test=r.normal(0,1,(n,3))
        M=np.eye(3)+r.normal(0,.04,(3,3));offset=r.normal(0,.12,3)
        measured=truth@M+offset+r.normal(0,.025,(n,3))
        co=np.linalg.lstsq(np.c_[measured,np.ones(n)],truth,rcond=None)[0]
        mt=test@M+offset+r.normal(0,.025,(n,3))
        vector_base.append(np.sqrt(np.mean((mt-test)**2)));vector_fit.append(np.sqrt(np.mean((np.c_[mt,np.ones(n)]@co-test)**2)))
        # Damped resonator envelope, amplitude samples with additive noise.
        t=np.linspace(0,5,n);gamma=r.uniform(.10,.45);amp=np.exp(-gamma*t);obs=amp+r.normal(0,.025,n)
        naive=-np.log(max(obs[-1],1e-3)/max(obs[0],1e-3))/(t[-1]-t[0])
        from scipy.optimize import least_squares
        fit=least_squares(lambda p:p[0]*np.exp(-p[1]*t)-obs,[1.,.2],bounds=(0,np.inf)).x[1]
        damping_base.append(abs(naive-gamma));damping_fit.append(abs(fit-gamma))
    def metric(x,y):return {"baseline_mean_error":float(np.mean(x)),"candidate_mean_error":float(np.mean(y)),"candidate_wins":int(np.sum(np.array(y)<x))}
    return {"scope":"synthetic_sensor_calibration_no_hardware","seeds":seeds,"scalar":metric(base,better),"scalar_95pct_interval_coverage":coverage/seeds,
            "vector":metric(vector_base,vector_fit),"damping":metric(damping_base,damping_fit)}

def energy_balance():
    """Conventional driven spring-damper: account separately for input and dissipation."""
    from scipy.integrate import solve_ivp
    k=1.7;damping=.12;harvest=.25
    def rhs(t,y):
        x,v,work,loss,extracted=y;F=.6*np.cos(1.3*t)
        return (v,F-k*x-(damping+harvest)*v,F*v,damping*v*v,harvest*v*v)
    z=solve_ivp(rhs,(0,60),[0,0,0,0,0],rtol=1e-10,atol=1e-12,dense_output=True)
    if not z.success:raise ValueError("integration")
    x,v,W,D,H=z.sol(np.linspace(0,60,2001));E=(k*x*x+v*v)/2
    residual=W-D-H-E
    if np.max(np.abs(residual))>1e-6 or np.min(H)<-1e-8:raise ValueError("energy balance")
    return {"external_work":float(W[-1]),"mechanical_energy":float(E[-1]),"dissipated":float(D[-1]),"extracted":float(H[-1]),
            "maximum_balance_error":float(np.max(np.abs(residual))),"scope":"externally driven simulated mechanical system"}
