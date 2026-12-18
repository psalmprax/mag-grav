// R31 cascade packet ensemble and finite reservoir recovery.
import {readFileSync} from 'node:fs';
function experiment(old){
 const sum=a=>a.reduce((s,v)=>s+v,0);
 const mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],conj=a=>[a[0],-a[1]];
 const pop=y=>[0,1,2].map(i=>y[2*i]**2+y[2*i+1]**2);
 // Unit action high input; seed is on the second daughter.
 function stage(seed,g,T,loss,hmax=.04){
  const N=Math.ceil(T/hmax),h=T/N;let y=[1,0,0,0,Math.sqrt(seed),0,0,0,0],maxMR=0;
  function rhs(t,y){
   const a=y.slice(0,2),b=y.slice(2,4),c=y.slice(4,6),n=pop(y),k=g*Math.sin(Math.PI*t/T)**2;
   return [...[mul(b,c),mul(a,conj(c)),mul(a,conj(b))].flatMap((f,i)=>[k*f[1]-.5*loss[i]*y[2*i],-k*f[0]-.5*loss[i]*y[2*i+1]]),...n.map((v,i)=>v*loss[i])];
  }
  for(let i=0;i<N;i++){
   const t=i*h,a=rhs(t,y),b=rhs(t+h/2,y.map((v,j)=>v+h*a[j]/2)),c=rhs(t+h/2,y.map((v,j)=>v+h*b[j]/2)),d=rhs(t+h,y.map((v,j)=>v+h*c[j]));
   y=y.map((v,j)=>v+h*(a[j]+2*b[j]+2*c[j]+d[j])/6);
   const p=pop(y).map((v,j)=>v+y[6+j]);maxMR=Math.max(maxMR,Math.abs(p[0]+p[1]-1),Math.abs(p[0]+p[2]-1-seed));
  }
  const n=pop(y),lossAction=y.slice(6);if(maxMR>2e-6||[...n,...lossAction].some(v=>!Number.isFinite(v)||v<0))throw Error("stage ledger");
  return {seed,g,T,loss,n,lossAction,maxMR,steps:N};
 }
 const nominal=[.004,.008,.02],lossSets=[1,.25,.05];
 const kernels=[];
 for(const multiplier of lossSets)for(const seed of [.05,.25,1,4])for(const g of [.2,.4])for(const T of [4,6,8,12,16,24]){
   kernels.push({...stage(seed,g,T,nominal.map(x=>x*multiplier)),multiplier});
 }
 const replay=stage(.25,.4,12,nominal,.02);
 if(Math.abs(replay.n[1]-old.bestGrossDown.converted)>1e-10)throw Error("R30 replay");
 // Frequency network with packet ensemble weights. Each parent packet has unit
 // high action, independent seed packet action, no coherent re-use assumed.
 // Leaves are target frequency or sub-target remainder, never round energy.
 function cascade(R,kernel,kind){
  const {n,lossAction,seed}=kernel;
  let target=0,remainder=0,residual=0,heat=0,seedEnergy=0,operations=0,weightedOperations=0,maxDepth=0;
  const stack=[[R,1,0]];
  while(stack.length){
   const [f,w,d]=stack.pop();maxDepth=Math.max(maxDepth,d);
   if(Math.abs(f-1)<1e-10){target+=w;continue}
   if(f<1){remainder+=f*w;continue}
   // Split with integer multiples of target, preserve fractional remainder.
   // Seed on the lower-frequency daughter to avoid expensive high-frequency seed.
   // Sequential peeling is a separate topology.
   let lo=kind==="balanced"?Math.max(1,Math.floor(f/2)):1;
   let hi=f-lo;
   if(hi<lo){[lo,hi]=[hi,lo]}
   // b=high daughter, c=low daughter (seeded).
   seedEnergy+=w*lo*seed;residual+=w*f*n[0];
   heat+=w*(f*lossAction[0]+hi*lossAction[1]+lo*lossAction[2]);
   operations++;weightedOperations+=w;
   if(operations>2000)throw Error("network size");
   stack.push([hi,w*n[1],d+1],[lo,w*n[2],d+1]);
  }
  const input=R+seedEnergy,out=target+remainder+residual+heat,err=Math.abs(out-input)/input;
  if(err>2e-6)throw Error("cascade ledger "+err);
  return {kind,targetEnergy:target,seedEnergy,inputEnergy:input,heat,residual,remainder,efficiency:target/input,operations,weightedOperations,maxDepth,energyResidual:err};
 }
 // Lossless exact complete single-stage conversion oracle. Seed contributes
 // its own daughter energy, fully included in denominator.
 const ideal={seed:0,n:[0,1,1],lossAction:[0,0,0]};
 for(const R of [8,8.5,old.reference.ratio,28e6/182670])for(const kind of ["balanced","sequential"]){
  const r=cascade(R,ideal,kind);if(Math.abs(r.targetEnergy-Math.floor(R))>1e-8||r.heat!==0||r.energyResidual>1e-12)throw Error("ideal network");
 }
 // Recovery uses original R30 topology (seed on difference-frequency mode).
 // All non-target bare energy may be recovered with declared efficiency r.
 // Per cycle fresh source/seed preparation is ideal from reservoir, apart from
 // separately declared charge efficiency. No target energy reused.
 function recycle(R,k,eta,charge,cycles){
  const input=R+(R-1)*k.seed,target=k.n[1],residual=R*k.n[0]+(R-1)*k.n[2],heat=R*k.lossAction[0]+k.lossAction[1]+(R-1)*k.lossAction[2];
  let store=1,output=0,loss=0;
  for(let i=0;i<cycles;i++){
   const usable=store*charge;
   output+=usable*target/input;
   loss+=store-usable+usable*(heat+(1-eta)*residual)/input;
   store=usable*eta*residual/input;
  }
  const err=Math.abs(1-output-loss-store);
  if(err>2e-6)throw Error("recovery ledger");
  return {eta,charge,cycles,output,heatAndRecoveryLoss:loss,remaining:store,energyResidual:err,idealInfiniteOutput:charge*target/input/(1-charge*eta*residual/input)};
 }
 const targets=[old.reference.lowHz,182670];
 const results=[];
 for(const f of targets){
  const R=28e6/f,networks=[];
  for(const k of kernels)for(const kind of ["balanced","sequential"]){
   const r=cascade(R,k,kind);networks.push({kernel:k,...r});
  }
  const best=[];
  for(const multiplier of lossSets)for(const kind of ["balanced","sequential"]){
   const list=networks.filter(r=>r.kind===kind&&r.kernel.multiplier===multiplier);
   const winner=list.reduce((a,b)=>a.efficiency>b.efficiency?a:b);
   const refined=stage(winner.kernel.seed,winner.kernel.g,winner.kernel.T,winner.kernel.loss,.01);
   const check=cascade(R,refined,kind);
   if(Math.abs(check.efficiency-winner.efficiency)>2e-6)throw Error("cascade refinement");
   best.push({...winner,refinementDifference:Math.abs(check.efficiency-winner.efficiency)});
  }
  const recovery=[];
  for(const eta of [0,.9,.99,1])for(const charge of [1,.98]){
   let best=null;for(const k of kernels.filter(k=>k.multiplier===1)){
    const r=recycle(R,k,eta,charge,100);if(!best||r.output>best.output)best={kernel:k,...r};
   }recovery.push(best);
  }
  results.push({targetHz:f,ratio:R,oneStepCeiling:1/R,ideal:cascade(R,ideal,"balanced"),best,recovery});
 }
 return {sourceHz:28e6,kernelCount:kernels.length,networkEvaluations:kernels.length*2*targets.length,recoveryEvaluations:kernels.filter(k=>k.multiplier===1).length*8*targets.length,replayError:Math.abs(replay.n[1]-old.bestGrossDown.converted),maxKernelMR:Math.max(...kernels.map(k=>k.maxMR)),results,physicalSuccess:false};
}
if(process.argv.length!==3)throw Error('Usage: node omega/r31_cascade.mjs omega/r30_finite_pump_results.json');
console.log(JSON.stringify(experiment(JSON.parse(readFileSync(process.argv[2],'utf8'))),null,2));
