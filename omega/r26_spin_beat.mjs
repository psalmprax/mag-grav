// R26 rotating-frame macrospin, elastic and electrical oscillator; normalized toy model.
import {readFileSync} from 'node:fs';
function experiment(old){
 const f0=old.reference.base.frequencyHz,carrier=28e6/f0,alpha=.001,kappa=.4,eta=.15,ke=1.44;
 if(!(carrier>100&&carrier<1000))throw Error("unexpected scale");
 const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]],dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0);
 function simulate(delta,amplitude2,coupling,dt,phase=0){
  const b1=.04,b2=amplitude2,dm=.02,de=.08,period=2*Math.PI/delta,stepsPerPeriod=Math.ceil(period/dt),h=period/stepsPerPeriod,cycles=90,keep=10;
  const field=t=>[b1+b2*Math.cos(delta*t+phase),b2*Math.sin(delta*t+phase),0];
  const energy=(t,y)=>{const [mx,my,mz,x,v,q,p]=y,b=field(t),r=x-coupling*(1-mz),s=q-eta*x;return carrier*(1-mz)-b[0]*mx-b[1]*my+.5*(r*r+v*v+ke*s*s+p*p)};
  const rhs=(t,y)=>{const m=y.slice(0,3),[x,v,q,p]=y.slice(3,7),r=x-coupling*(1-m[2]),s=q-eta*x,b=field(t),B=[b[0],b[1],carrier-coupling*r],Be=[b[0],b[1],-coupling*r],u=cross(m,B),pre=cross(m,Be),damp=cross(m,u);
   const ds=pre.map((a,i)=>-a-alpha*damp[i]),db=[-b2*delta*Math.sin(delta*t+phase)-carrier*b[1],b2*delta*Math.cos(delta*t+phase)+carrier*b[0],0];
   return [...ds,v,-r+ke*eta*s-dm*v,p,-ke*s-de*p,-dot(db,m),alpha*dot(u,u),dm*v*v,de*p*p];
  };
  const rk=(t,y)=>{const a=rhs(t,y),b=rhs(t+h/2,y.map((v,i)=>v+h*a[i]/2)),c=rhs(t+h/2,y.map((v,i)=>v+h*b[i]/2)),d=rhs(t+h,y.map((v,i)=>v+h*c[i]));return y.map((v,i)=>v+h*(a[i]+2*b[i]+2*c[i]+d[i])/6)};
  let y=[0,0,1,0,0,0,0,0,0,0,0],maxLedger=0,maxNorm=0,coeff=[0,0],elect=[0,0],spin=[0,0],mean=0,n=0,maxTilt=0,start=null;
  for(let i=0;i<cycles*stepsPerPeriod;i++){
   const t=i*h;y=rk(t,y);
   const E=energy(t+h,y);
   maxLedger=Math.max(maxLedger,Math.abs(E+y[8]+y[9]+y[10]-y[7]));
   maxNorm=Math.max(maxNorm,Math.abs(dot(y.slice(0,3),y.slice(0,3))-1));
   maxTilt=Math.max(maxTilt,Math.hypot(y[0],y[1]));
   if(i===(cycles-keep)*stepsPerPeriod-1)start=y.slice();
   if(i>=(cycles-keep)*stepsPerPeriod){const a=Math.cos(delta*(t+h)),b=Math.sin(delta*(t+h));for(const [arr,v] of [[coeff,y[3]],[elect,y[5]],[spin,1-y[2]]]){arr[0]+=v*a;arr[1]+=v*b}mean+=y[3];n++}
  }
  const elapsed=keep*period,powers=[7,8,9,10].map(i=>(y[i]-start[i])/elapsed),response=2*Math.hypot(...coeff)/n;
  if(maxNorm>1e-8||maxLedger>1e-5||powers.slice(1).some(x=>x<0))throw Error("dynamics invariant "+JSON.stringify({maxNorm,maxLedger,powers}));
  return {delta,beatHz:delta*f0,amplitude2,coupling,phase,steps:cycles*stepsPerPeriod,dt:h,mechanicalAmplitude:response,electricAmplitude:2*Math.hypot(...elect)/n,spinPopulationAmplitude:2*Math.hypot(...spin)/n,meanDisplacement:mean/n,maxTransverseMagnetization:maxTilt,meanInputPower:powers[0],meanSpinHeat:powers[1],meanMechanicalHeat:powers[2],meanElectricalHeat:powers[3],mechanicalHeatFraction:powers[2]/powers[0],maxLedger,maxNorm};
 }
 const sweep=[.8,.9,.95,1,1.05,1.1,1.2].map(d=>simulate(d,.04,kappa,.025));
 const winner=sweep.reduce((a,b)=>a.mechanicalAmplitude>b.mechanicalAmplitude?a:b);
 const fine=simulate(winner.delta,.04,kappa,.0125),single=simulate(winner.delta,0,kappa,.025),uncoupled=simulate(winner.delta,.04,0,.025),phase=simulate(winner.delta,.04,kappa,.025,Math.PI/2);
 if(winner.mechanicalAmplitude<1e-4||single.mechanicalAmplitude>winner.mechanicalAmplitude*.01||uncoupled.mechanicalAmplitude!==0||Math.abs(fine.mechanicalAmplitude/winner.mechanicalAmplitude-1)>1e-3||fine.maxLedger>winner.maxLedger/3)throw Error("beat verification");
 // Force metrology: orthogonal matched synthetic controls, not measured force.
 // A sensor with square-law vibration pickup can rectify AC into DC.
 // Both actual and dummy state run with independent vibration and orientation.
 const rows=[];for(const state of [-1,1])for(const orientation of [-1,1])for(const vib of [.2,.7])for(const dummy of [0,1]){
  const activation=state*(1-dummy),x=[1,activation*orientation,vib*vib,activation,vib*vib*orientation],noise=.0001*Math.sin(rows.length*2.7);
  rows.push({x,y:.002+.08*x[2]+.01*x[3]+.025*x[4]+noise});
 }
 function fit(rows){const n=5,M=Array.from({length:n},()=>Array(n+1).fill(0));for(const {x,y} of rows)for(let i=0;i<n;i++){for(let j=0;j<n;j++)M[i][j]+=x[i]*x[j];M[i][n]+=x[i]*y}
  for(let i=0;i<n;i++){let p=i;for(let j=i+1;j<n;j++)if(Math.abs(M[j][i])>Math.abs(M[p][i]))p=j;if(Math.abs(M[p][i])<1e-10)throw Error("rank deficient");[M[i],M[p]]=[M[p],M[i]];const q=M[i][i];M[i]=M[i].map(v=>v/q);for(let j=0;j<n;j++)if(j!==i){const f=M[j][i];M[j]=M[j].map((v,k)=>v-f*M[i][k])}}
  return M.map(r=>r[n]);
 }
 const control=fit(rows),injected=fit(rows.map(r=>({...r,y:r.y+.001*r.x[1]})));
 if(Math.abs(control[1])>.0001||Math.abs(injected[1]-control[1]-.001)>1e-12)throw Error("artifact fit");
 let rankRejected=false;try{fit(rows.filter(r=>r.x[3]===0))}catch(e){if(e.message==="rank deficient")rankRejected=true;else throw e}if(!rankRejected)throw Error("rank control");
 return {reference:{acousticHz:f0,carrierHz:28e6,carrierRatio:carrier,alpha,kappa,eta,ke,units:"normalized; no SI amplitude or power calibration"},sweep,winner,fine,single,uncoupled,phase,refinementRelativeAmplitude:Math.abs(fine.mechanicalAmplitude/winner.mechanicalAmplitude-1),artifact:{synthetic:true,rows:rows.length,nullCoefficient:control[1],injectedCoefficient:injected[1],injectedTruth:.001,rankRejected,indistinguishableOrientationOddStateArtifact:true,exampleVibrationSquaredDC:.08*.7**2},physicalSuccess:false};
}
if(process.argv.length!==3)throw Error('Usage: node omega/r26_spin_beat.mjs omega/r25_material_spectrum_results.json');
console.log(JSON.stringify(experiment(JSON.parse(readFileSync(process.argv[2],'utf8'))),null,2));
