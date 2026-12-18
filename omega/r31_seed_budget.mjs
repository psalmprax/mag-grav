// R31 seed-budget follow-up; same independent packet-ensemble model.
import {readFileSync} from 'node:fs';
function experiment(old){
 const mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],conj=a=>[a[0],-a[1]],pop=y=>[0,1,2].map(i=>y[2*i]**2+y[2*i+1]**2);
 function stage(seed,g,T,loss,hmax=.04){
  const N=Math.ceil(T/hmax),h=T/N;let y=[1,0,0,0,Math.sqrt(seed),0,0,0,0],maxMR=0;
  function rhs(t,y){const a=y.slice(0,2),b=y.slice(2,4),c=y.slice(4,6),n=pop(y),k=g*Math.sin(Math.PI*t/T)**2;return [...[mul(b,c),mul(a,conj(c)),mul(a,conj(b))].flatMap((f,i)=>[k*f[1]-.5*loss[i]*y[2*i],-k*f[0]-.5*loss[i]*y[2*i+1]]),...n.map((v,i)=>v*loss[i])]}
  for(let i=0;i<N;i++){const t=i*h,a=rhs(t,y),b=rhs(t+h/2,y.map((v,j)=>v+h*a[j]/2)),c=rhs(t+h/2,y.map((v,j)=>v+h*b[j]/2)),d=rhs(t+h,y.map((v,j)=>v+h*c[j]));y=y.map((v,j)=>v+h*(a[j]+2*b[j]+2*c[j]+d[j])/6);const p=pop(y).map((v,j)=>v+y[6+j]);maxMR=Math.max(maxMR,Math.abs(p[0]+p[1]-1),Math.abs(p[0]+p[2]-1-seed))}
  if(maxMR>2e-6)throw Error("kernel");
  return {seed,g,T,loss,n:pop(y),lossAction:y.slice(6),maxMR};
 }
 function network(R,k,kind){
  let target=0,remainder=0,residual=0,heat=0,seeds=0,stack=[[R,1]],nodes=0;
  while(stack.length){let [f,w]=stack.pop();if(Math.abs(f-1)<1e-10){target+=w;continue}if(f<1){remainder+=f*w;continue}let lo=kind==="balanced"?Math.max(1,Math.floor(f/2)):1,hi=f-lo;if(hi<lo)[lo,hi]=[hi,lo];seeds+=w*lo*k.seed;residual+=w*f*k.n[0];heat+=w*(f*k.lossAction[0]+hi*k.lossAction[1]+lo*k.lossAction[2]);stack.push([hi,w*k.n[1]],[lo,w*k.n[2]]);if(++nodes>2000)throw Error("nodes")}
  const input=R+seeds,err=Math.abs(input-target-remainder-residual-heat)/input;if(err>2e-6)throw Error("ledger");
  return {kind,target,seedEnergy:seeds,seedRatio:seeds/R,input,efficiency:target/input,heat,residual,remainder,energyResidual:err};
 }
 const kernels=[];for(const m of [1,.25,.05])for(const seed of [.0001,.001,.005,.01,.025,.05,.1,.25,1,4])for(const g of [.2,.4])for(const T of [4,6,8,12,16,24,32,48])kernels.push({...stage(seed,g,T,[.004,.008,.02].map(x=>m*x)),m});
 const results=old.results.map(r=>{
  const rows=[];for(const k of kernels)for(const kind of ["balanced","sequential"])rows.push({...network(r.ratio,k,kind),kernel:k});
  const groups=[];for(const m of [1,.25,.05])for(const cap of [.1,1])for(const kind of ["balanced","sequential"]){
   const feasible=rows.filter(x=>x.kernel.m===m&&x.kind===kind&&x.seedRatio<=cap);
   const best=feasible.reduce((a,b)=>!a||b.efficiency>a.efficiency?b:a,null);
   if(best){const check=network(r.ratio,stage(best.kernel.seed,best.kernel.g,best.kernel.T,best.kernel.loss,.01),kind);if(Math.abs(check.efficiency-best.efficiency)>2e-6||check.seedRatio>cap+1e-6)throw Error("refinement");}
   groups.push({m,cap,kind,feasible:feasible.length,best});
  }
  return {targetHz:r.targetHz,groups};
 });
 return {kernelCount:kernels.length,networkEvaluations:kernels.length*4,results,physicalSuccess:false};
}
if(process.argv.length!==3)throw Error('Usage: node omega/r31_seed_budget.mjs omega/r31_cascade_results.json');
console.log(JSON.stringify(experiment(JSON.parse(readFileSync(process.argv[2],'utf8'))),null,2));
