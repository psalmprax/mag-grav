// R27 low-loss proxy search and equal-power nonlinear verification.
import {readFileSync} from 'node:fs';
function experiment(old){
 const f0=old.reference.acousticHz,O=old.reference.carrierRatio,eta=.15,ke=1.44,dm=.02,de=.08,target=.1;
 const mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],abs2=a=>a[0]**2+a[1]**2,div=(a,b)=>mul(a,[b[0]/abs2(b),-b[1]/abs2(b)]);
 function proxy(alpha,k,delta,det,frac){
  const w=O+det,H=[0,delta].map(s=>div([alpha,-1],[alpha*O,s+det]));
  const losses=H.map((u,i)=>-(w+i*delta)*u[1]);
  if(losses.some(x=>x<=0))return null;
  const b1=Math.sqrt(target*frac/losses[0]),b2=Math.sqrt(target*(1-frac)/losses[1]);
  const u1=Math.sqrt(abs2(H[0]))*b1,u2=Math.sqrt(abs2(H[1]))*b2;
  const A=[1+ke*eta**2-delta**2,dm*delta],B=[ke-delta**2,de*delta],C=[-ke*eta,0],D=add(mul(A,B),[-(C[0]**2),0]);
  const pop=u1*u2,x=k*pop*Math.sqrt(abs2(div(B,D))),q=k*pop*Math.sqrt(abs2(div([-C[0],0],D)));
  const mech=.5*dm*delta**2*x*x,elec=.5*de*delta**2*q*q;
  return {alpha,k,delta,det,frac,b1,b2,proxyTilt:u1+u2,proxyAmplitude:x,proxyMechanicalFraction:mech/target,proxyCombinedFraction:(mech+elec)/target,feasible:u1+u2<=.22&&x<=.2&&b1<=.15&&b2<=.15};
 }
 let generated=0,admitted=0;const short=[];
 for(const a of [.001,.0003,.0001,.00003,.00001]){
  let best=null,base=null;
  for(const k of [.4,.8,1.2])for(let i=0;i<17;i++){const d=.9+i*.005;for(const det of [-d,-.75*d,-.5*d,-.25*d,0,.25*d])for(const f of [.2,.35,.5,.65,.8]){
   generated++;const p=proxy(a,k,d,det,f);if(!p||!p.feasible)continue;admitted++;if(!best||p.proxyMechanicalFraction>best.proxyMechanicalFraction)best=p;
   if(k===.4&&det===0&&(!base||p.proxyMechanicalFraction>base.proxyMechanicalFraction))base=p;
  }}
  if(best)short.push(best);
  if(a===.001){if(!base)throw Error("missing baseline");short.unshift({...base,baseline:true})}
 }
 const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]],dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0);
 function simulate(p,scale,dt,cyclesOverride){
  const {alpha,k,delta,det}=p,w=O+det,b1=p.b1*scale,b2=p.b2*scale,T=2*Math.PI/delta,N=Math.ceil(T/dt),h=T/N;
  const cycles=cyclesOverride??Math.max(100,Math.ceil(10/(alpha*O*T)),Math.ceil(20/(dm*T))),keep=10;
  const field=t=>[b1+b2*Math.cos(delta*t),b2*Math.sin(delta*t),0];
  const E=(t,y)=>{const [mx,my,mz,x,v,q,j]=y,b=field(t),r=x-k*(1-mz),s=q-eta*x;return O*(1-mz)-b[0]*mx-b[1]*my+.5*(r*r+v*v+ke*s*s+j*j)};
  const rhs=(t,y)=>{const m=y.slice(0,3),[x,v,q,j]=y.slice(3,7),r=x-k*(1-m[2]),s=q-eta*x,b=field(t),B=[b[0],b[1],O-k*r],Be=[b[0],b[1],-det-k*r],u=cross(m,B),pre=cross(m,Be),damp=cross(m,u);
   const db=[-(w+delta)*b2*Math.sin(delta*t),w*b1+(w+delta)*b2*Math.cos(delta*t),0];
   return [...pre.map((a,i)=>-a-alpha*damp[i]),v,-r+ke*eta*s-dm*v,j,-ke*s-de*j,-dot(db,m),alpha*dot(u,u),dm*v*v,de*j*j];
  };
  let y=[0,0,1,0,0,0,0,0,0,0,0],maxLedger=0,maxNorm=0,peakTilt=0,peakX=0,steadyTilt=0,steadyX=0,start=null,startE=0,ac=[0,0],qc=[0,0],n=0;
  for(let i=0;i<cycles*N;i++){
   const t=i*h,a=rhs(t,y),b=rhs(t+h/2,y.map((v,j)=>v+h*a[j]/2)),c=rhs(t+h/2,y.map((v,j)=>v+h*b[j]/2)),d=rhs(t+h,y.map((v,j)=>v+h*c[j]));
   y=y.map((v,j)=>v+h*(a[j]+2*b[j]+2*c[j]+d[j])/6);const energy=E(t+h,y);
   maxLedger=Math.max(maxLedger,Math.abs(energy+y[8]+y[9]+y[10]-y[7]));maxNorm=Math.max(maxNorm,Math.abs(dot(y.slice(0,3),y.slice(0,3))-1));
   peakTilt=Math.max(peakTilt,Math.hypot(y[0],y[1]));peakX=Math.max(peakX,Math.abs(y[3]));
   if(i===(cycles-keep)*N-1){start=y.slice();startE=energy}
   if(i>=(cycles-keep)*N){const c=Math.cos(delta*(t+h)),s=Math.sin(delta*(t+h));ac[0]+=y[3]*c;ac[1]+=y[3]*s;qc[0]+=y[5]*c;qc[1]+=y[5]*s;n++;steadyTilt=Math.max(steadyTilt,Math.hypot(y[0],y[1]));steadyX=Math.max(steadyX,Math.abs(y[3]));}
  }
  const elapsed=keep*T,powers=[7,8,9,10].map(i=>(y[i]-start[i])/elapsed),storageRate=(E(cycles*T,y)-startE)/elapsed;
  if(maxNorm>2e-7||maxLedger>1e-5||powers[0]<=0||powers.slice(1).some(v=>v<0)||Math.abs(powers[0]-powers.slice(1).reduce((a,b)=>a+b,0)-storageRate)>1e-7)throw Error("ledger "+JSON.stringify({maxNorm,maxLedger,powers,storageRate}));
  return {scale,dt:h,steps:cycles*N,cycles,inputPower:powers[0],spinLoss:powers[1],mechanicalLoss:powers[2],electricalLoss:powers[3],storageRate,mechanicalFraction:powers[2]/powers[0],combinedFraction:(powers[2]+powers[3])/powers[0],mechanicalAmplitude:2*Math.hypot(...ac)/n,electricalAmplitude:2*Math.hypot(...qc)/n,peakTilt,peakX,steadyTilt,steadyX,maxLedger,maxNorm,feasible:peakTilt<=.25&&peakX<=.25&&Math.abs(storageRate)<=target*1e-4&&Math.abs(powers[0]/target-1)<=.001};
 }
 const validated=[];
 for(const p of short){
  let scale=1,r;
  for(let i=0;i<5;i++){r=simulate(p,scale,.025);if(Math.abs(r.inputPower/target-1)<=.0005)break;scale*=Math.sqrt(target/r.inputPower)}
  validated.push({parameters:p,result:r});
 }
 const feasible=validated.filter(x=>x.result.feasible);
 const baseline=feasible.find(x=>x.parameters.baseline);
 if(!baseline||feasible.length<2)throw Error("no validated baseline/alternatives "+JSON.stringify(validated));
 const winner=feasible.reduce((a,b)=>a.result.mechanicalFraction>b.result.mechanicalFraction?a:b);
 const fine=simulate(winner.parameters,winner.result.scale,.0125,winner.result.cycles);
 if(!fine.feasible||Math.abs(fine.mechanicalAmplitude/winner.result.mechanicalAmplitude-1)>1e-3||Math.abs(fine.mechanicalFraction/winner.result.mechanicalFraction-1)>1e-3)throw Error("refinement");
 return {acousticHz:f0,carrierHz:28e6,normalizedInputPower:target,generated,admitted,shortlist:validated,baseline,winner,fine,improvement:winner.result.mechanicalFraction/baseline.result.mechanicalFraction,amplitudeRatio:winner.result.mechanicalAmplitude/baseline.result.mechanicalAmplitude,physicalSuccess:false};
}
if(process.argv.length!==3)throw Error('Usage: node omega/r27_low_loss.mjs omega/r26_spin_beat_results.json');
console.log(JSON.stringify(experiment(JSON.parse(readFileSync(process.argv[2],'utf8'))),null,2));
