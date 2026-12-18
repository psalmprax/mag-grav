// R32 adaptive packet graph and coherent shared-target conversion.
import {readFileSync} from 'node:fs';
function experiment(old){
 const mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],conj=a=>[a[0],-a[1]],abs2=a=>a[0]**2+a[1]**2,sum=a=>a.reduce((s,v)=>s+v,0);
 const rk=(t,y,h,rhs)=>{const a=rhs(t,y),b=rhs(t+h/2,y.map((v,j)=>v+h*a[j]/2)),c=rhs(t+h/2,y.map((v,j)=>v+h*b[j]/2)),d=rhs(t+h,y.map((v,j)=>v+h*c[j]));return y.map((v,j)=>v+h*(a[j]+2*b[j]+2*c[j]+d[j])/6)};
 function stage(seed,g,T,loss,hmax=.04){
  const N=Math.ceil(T/hmax),h=T/N;let y=[1,0,0,0,Math.sqrt(seed),0,0,0,0],maxMR=0;
  const pop=y=>[0,1,2].map(i=>abs2(y.slice(2*i,2*i+2)));
  const rhs=(t,y)=>{const a=y.slice(0,2),b=y.slice(2,4),c=y.slice(4,6),n=pop(y),k=g*Math.sin(Math.PI*t/T)**2;return [...[mul(b,c),mul(a,conj(c)),mul(a,conj(b))].flatMap((f,i)=>[k*f[1]-.5*loss[i]*y[2*i],-k*f[0]-.5*loss[i]*y[2*i+1]]),...n.map((v,i)=>v*loss[i])]};
  for(let i=0;i<N;i++){y=rk(i*h,y,h,rhs);const p=pop(y).map((v,j)=>v+y[6+j]);maxMR=Math.max(maxMR,Math.abs(p[0]+p[1]-1),Math.abs(p[0]+p[2]-1-seed))}
  if(maxMR>2e-6)throw Error("kernel");
  return {seed,g,T,loss,n:pop(y),lossAction:y.slice(6),maxMR};
 }
 // Fixed finite library and frequency split grammar; select per node via
 // Lagrangian score target-lambda*seed. No claim of constrained global optimum.
 const refinedKernels = new Map();
 const banks={};for(const m of [1,.25,.05,2,4]){
  const bank=[];for(const seed of [.001,.005,.01,.025,.05,.1,.25,1,4])for(const g of [.2,.4])for(const T of [4,6,8,12,16,24,32])bank.push({...stage(seed,g,T,[.004,.008,.02].map(x=>m*x)),m});
  // Dominance in target and seed score is not generally safe when child
  // net score is negative. Retain all kernels, including incumbent parameters.
  banks[m]=bank;
 }
 function solve(R,scenario,lambda){
  const N=Math.floor(R),frac=R-N,exact=[],fractional=[];
  const base=(f)=>({f,target:Math.abs(f-1)<1e-10?1:0,seeds:0,heat:0,residual:0,remainder:f<1?f:0,depth:0,nodes:0,score:Math.abs(f-1)<1e-10?1:0});
  exact[1]=base(1);fractional[0]=base(frac);
  let evaluated=0;
  function choose(f,pairs){
   const bank=banks[scenario==="frequencyLoss"?(f>100?4:f>10?2:1):scenario];let best=null;
   for(let [a,b] of pairs){if(a.f<b.f)[a,b]=[b,a];for(const k of bank){
    evaluated++;const n=k.n,seed=k.seed*b.f+n[1]*a.seeds+n[2]*b.seeds,target=n[1]*a.target+n[2]*b.target,score=target-lambda*seed;
    if(!best||score>best.score){
     const heat=f*k.lossAction[0]+a.f*k.lossAction[1]+b.f*k.lossAction[2]+n[1]*a.heat+n[2]*b.heat,residual=f*n[0]+n[1]*a.residual+n[2]*b.residual,remainder=n[1]*a.remainder+n[2]*b.remainder;
     best={f,target,seeds:seed,score,heat,residual,remainder,depth:1+Math.max(a.depth,b.depth),nodes:1+a.nodes+b.nodes,a,b,k};
    }
   }}return best;
  }
  function splits(n,fraction){
   // Include balanced, sequential and unequal 1/8,1/4,1/3, etc; exact all
   // splits for n<=12. Fractional branch may sit on either side.
   const last=fraction?n:n-1;
   const s=new Set(n<=12?Array.from({length:last},(_,i)=>i+1):[1,2,Math.floor(n/8),Math.floor(n/4),Math.floor(n/3),Math.floor(n/2),Math.ceil(n/2),Math.floor(2*n/3),Math.floor(3*n/4),n-2,n-1,last]);
   return [...s].filter(j=>j>=1&&j<=last);
  }
  for(let n=1;n<=N;n++){
   if(n>=2)exact[n]=choose(n,splits(n,false).map(j=>[exact[j],exact[n-j]]));
   fractional[n]=choose(n+frac,splits(n,true).map(j=>[exact[j],fractional[n-j]]));
  }
  const r=fractional[N],input=R+r.seeds,error=Math.abs(input-r.target-r.heat-r.residual-r.remainder)/input;
  if(error>2e-6)throw Error("adaptive ledger "+error);
  const policy={};function walk(x){if(!x.k)return;const key=[x.k.m,x.k.seed,x.k.g,x.k.T].join("/");policy[key]=(policy[key]||0)+1;walk(x.a);walk(x.b)}walk(r);
  return {tree:r,lambda,target:r.target,seeds:r.seeds,seedRatio:r.seeds/R,input,efficiency:r.target/input,sourceOnlyLower:Math.max(0,r.target-r.seeds)/R,heat:r.heat,residual:r.residual,remainder:r.remainder,depth:r.depth,nodes:r.nodes,error,evaluated,policy,rootSplit:[r.a.f,r.b.f]};
 }
 // Freeze the selected topology and replay at finer timesteps, without
 // using the search score or re-optimizing on the validation result.
 function replay(tree,hmax){
  if(!tree.k)return {target:tree.target,seeds:0,heat:0,residual:0,remainder:tree.remainder};
  const key=[tree.k.m,tree.k.seed,tree.k.g,tree.k.T,hmax].join("/");
  if(!refinedKernels.has(key))refinedKernels.set(key,stage(tree.k.seed,tree.k.g,tree.k.T,tree.k.loss,hmax));
  const k=refinedKernels.get(key),a=replay(tree.a,hmax),b=replay(tree.b,hmax),n=k.n;
  return {
   target:n[1]*a.target+n[2]*b.target,
   seeds:k.seed*tree.b.f+n[1]*a.seeds+n[2]*b.seeds,
   heat:tree.f*k.lossAction[0]+tree.a.f*k.lossAction[1]+tree.b.f*k.lossAction[2]+n[1]*a.heat+n[2]*b.heat,
   residual:tree.f*n[0]+n[1]*a.residual+n[2]*b.residual,
   remainder:n[1]*a.remainder+n[2]*b.remainder
  };
 }
 function auditFrozen(tree,production,R){
  const limit=2e-6;
  return [.02,.01].map(step=>{
   const r=replay(tree,step),input=R+r.seeds;
   const seedRatio=r.seeds/R,efficiency=r.target/input;
   const error=Math.abs(input-r.target-r.heat-r.residual-r.remainder)/input;
   if(![seedRatio,efficiency,error].every(Number.isFinite)||seedRatio>.1||error>limit
      ||Math.abs(seedRatio-production.seedRatio)>limit||Math.abs(efficiency-production.efficiency)>limit)throw Error("frozen cascade refinement");
   return {step,efficiency,seedRatio,error};
  });
 }
 const adaptive=[];for(const r of old.results){
  const R=28e6/r.targetHz;
  for(const scenario of [1,.25,.05,"frequencyLoss"]){
   const candidates=[0,.5,1,1.1,1.25,1.5,2,3,5,10,20,50,100].map(l=>solve(R,scenario,l));
   const feasible=candidates.filter(x=>x.seedRatio<=.1),winner=feasible.reduce((a,b)=>!a||b.efficiency>a.efficiency?b:a,null);
   let best=null,refinement=null;
   if(winner){
    const {tree,...production}=winner;
    best=production;
    refinement=auditFrozen(tree,production,R);
   }
   const incumbent=r.groups.find(x=>x.m===scenario&&x.cap===.1&&x.kind==="balanced")?.best;
   adaptive.push({targetHz:r.targetHz,scenario,candidates:candidates.length,feasible:feasible.length,best,refinement,incumbent:incumbent?{efficiency:incumbent.efficiency,seedRatio:incumbent.seedRatio}:null,searchEvaluations:sum(candidates.map(x=>x.evaluated))});
  }
 }
 // Coherent five-mode diamond: 4 -> 2+2; each intermediate -> shared 1+1.
 // All seeds present from t=0. Physical mode amplitudes, not packet counts.
 function coherent(T,overlap,phase,branch,step=.04,lossScale=1,seedPhase=0){
  const f=[4,2,2,1,1],loss=[.004,.012,.02,.008,.008].map(x=>x*lossScale),init=[1,0,.025,0,.025],E0=sum(f.map((v,i)=>v*init[i])),delay=T*(1-overlap),end=delay+T,N=Math.ceil(end/step),h=end/N;
  let y=[...init.flatMap(x=>[Math.sqrt(x),0]),0,0,0,0,0,0,0,0],maxEnergy=0,maxAction=0,maxCoupling=0,minD=Infinity;
  // The default keeps the original unrotated seed. A fixed nonzero seed
  // phase is used only as a control that breaks the reflection condition.
  if(seedPhase!==0){
   y[4]=Math.sqrt(init[2])*Math.cos(seedPhase);
   y[5]=Math.sqrt(init[2])*Math.sin(seedPhase);
  }
  const pop=y=>f.map((_,i)=>abs2(y.slice(2*i,2*i+2)));
  const pulse=(t,start)=>{const u=(t-start)/T;return u<=0||u>=1?[0,0]:[Math.sin(Math.PI*u)**2,Math.PI/T*Math.sin(2*Math.PI*u)]};
  function edges(t){const [a,da]=pulse(t,0),[b,db]=pulse(t,delay),g=.28,scale=branch==="single"?1:1/Math.sqrt(2);return [[0,1,2,[g*a,0],[g*da,0]],[1,3,4,[g*scale*b,0],[g*scale*db,0]],[2,3,4,branch==="single"?[0,0]:[g*scale*b*Math.cos(phase),g*scale*b*Math.sin(phase)],branch==="single"?[0,0]:[g*scale*db*Math.cos(phase),g*scale*db*Math.sin(phase)]]]}
  const corr=(y,i,j,k,c)=>2*mul(c,mul(conj(y.slice(2*i,2*i+2)),mul(y.slice(2*j,2*j+2),y.slice(2*k,2*k+2))))[0];
  const energy=(t,y)=>sum(pop(y).map((v,i)=>v*f[i]))+sum(edges(t).map(([i,j,k,c])=>corr(y,i,j,k,c)));
  function rhs(t,y){
   const n=pop(y),a=f.map((_,i)=>y.slice(2*i,2*i+2)),dy=y.slice(0,10).map((v,i)=>-.5*loss[Math.floor(i/2)]*v);
   let work=0,D=sum(n.map((v,i)=>v*f[i]*loss[i])),norm=0;
   function add(i,z){dy[2*i]+=z[1];dy[2*i+1]-=z[0]}
   for(const [i,j,k,c,dc] of edges(t)){
    add(i,mul(c,mul(a[j],a[k])));add(j,mul(conj(c),mul(a[i],conj(a[k]))));add(k,mul(conj(c),mul(a[i],conj(a[j]))));
    work+=corr(y,i,j,k,dc);D+=.5*(loss[i]+loss[j]+loss[k])*corr(y,i,j,k,c);norm+=abs2(c);
   }
   minD=Math.min(minD,D);maxCoupling=Math.max(maxCoupling,Math.sqrt(norm));return [...dy,...n.map((v,i)=>v*loss[i]),Math.max(work,0),Math.max(-work,0),D];
  }
  for(let i=0;i<N;i++){y=rk(i*h,y,h,rhs);const n=pop(y);maxAction=Math.max(maxAction,Math.abs(sum(n.map((v,j)=>(v+y[10+j])*f[j]))-E0)/E0);maxEnergy=Math.max(maxEnergy,Math.abs(energy((i+1)*h,y)+y[17]-E0-y[15]+y[16])/E0)}
  const n=pop(y),target=n[3]+n[4],residual=sum(n.slice(0,3).map((v,i)=>v*f[i])),input=E0+y[15];
  if(maxEnergy>2e-6||maxAction>2e-6||minD< -1e-10||maxCoupling>.4+1e-12||!Number.isFinite(target))throw Error("coherent ledger "+JSON.stringify({maxEnergy,maxAction,minD,maxCoupling,target}));
  return {T,overlap,phase,branch,lossScale,steps:N,initialEnergy:E0,seedEnergy:E0-4,finalAction:n,target,residual,positiveWork:y[15],negativeWork:y[16],dissipation:y[17],efficiency:target/input,maxEnergy,maxAction,maxCoupling,minD};
 }
 const grid=[];for(const T of [8,12,16,20,24])for(const overlap of [0,.25,.5,.75]){for(let p=0;p<8;p++)grid.push(coherent(T,overlap,p*Math.PI/4,"dual"));grid.push(coherent(T,overlap,0,"single"))}
 const bestDual=grid.filter(x=>x.branch==="dual").reduce((a,b)=>a.efficiency>b.efficiency?a:b),bestSingle=grid.filter(x=>x.branch==="single").reduce((a,b)=>a.efficiency>b.efficiency?a:b);
 const fine=coherent(bestDual.T,bestDual.overlap,bestDual.phase,"dual",.01);
 // Pair timing, seeds, damping and instantaneous second-stage norm. This
 // comparison changes network topology, not merely the relative phase.
 const matchedSingle=coherent(bestDual.T,bestDual.overlap,0,"single",.01);
 if(Math.abs(fine.efficiency-bestDual.efficiency)>2e-6)throw Error("coherent refinement");
 const phaseScan=grid.filter(x=>x.branch==="dual"&&x.T===bestDual.T&&x.overlap===bestDual.overlap)
  .map(({phase,target,positiveWork,negativeWork,efficiency})=>({phase,target,positiveWork,negativeWork,efficiency}));
 // Conjugating every amplitude and negating mode 1 sends phase to pi-phase
 // while preserving the original real seeds. It preserves populations and
 // reverses signed control work. Positive-only work in the denominator
 // means that the reported efficiency need not share the symmetry.
 const phaseReflection={pairs:0,step:.02,maxTargetDelta:0,maxActionDelta:0,maxWorkSwapDelta:0,maxEfficiencyDelta:0};
 for(const T of [8,12,16,20,24])for(const overlap of [0,.25,.5,.75])for(const phi of [.19,.37,.71,1.08,1.93,2.77]){
  const a=coherent(T,overlap,phi,"dual",phaseReflection.step),b=coherent(T,overlap,Math.PI-phi,"dual",phaseReflection.step);
  phaseReflection.pairs++;
  phaseReflection.maxTargetDelta=Math.max(phaseReflection.maxTargetDelta,Math.abs(a.target-b.target));
  phaseReflection.maxActionDelta=Math.max(phaseReflection.maxActionDelta,...a.finalAction.map((v,i)=>Math.abs(v-b.finalAction[i])));
  phaseReflection.maxWorkSwapDelta=Math.max(phaseReflection.maxWorkSwapDelta,
     Math.abs(a.positiveWork-b.negativeWork),Math.abs(a.negativeWork-b.positiveWork));
  phaseReflection.maxEfficiencyDelta=Math.max(phaseReflection.maxEfficiencyDelta,Math.abs(a.efficiency-b.efficiency));
 }
 const reflectionTol=2e-8;
 if(![phaseReflection.maxTargetDelta,phaseReflection.maxActionDelta,phaseReflection.maxWorkSwapDelta]
     .every(v=>Number.isFinite(v)&&v<=reflectionTol))throw Error("coherent phase reflection");
 const phi=.37,seedPhase=.1,at=bestDual.T,ov=bestDual.overlap;
 const rotated=coherent(at,ov,phi,"dual",.02,1,seedPhase);
 const sameSeed=coherent(at,ov,Math.PI-phi,"dual",.02,1,seedPhase);
 const conjugateSeed=coherent(at,ov,Math.PI-phi,"dual",.02,1,-seedPhase);
 const brokenTargetDelta=Math.abs(rotated.target-sameSeed.target);
 const restoredTargetDelta=Math.abs(rotated.target-conjugateSeed.target);
 if(!(brokenTargetDelta>1e-4&&restoredTargetDelta<=reflectionTol))throw Error("coherent seed phase contrast");
 phaseReflection.seedControl={phase:phi,seedPhase,lossScale:1,brokenTargetDelta,restoredTargetDelta};
 // Reuse residual bare energy and negative control work via declared common
 // reservoir; independent identical packets, not coherent phase recycling.
 const recycle=[];for(const eta of [0,.9,.99]){let store=1,out=0,loss=0;const input=bestDual.initialEnergy+bestDual.positiveWork,p=bestDual.target/input,r=(bestDual.residual+bestDual.negativeWork)/input;
  if(p+r>1+1e-8)throw Error("recovery ratio");for(let i=0;i<20;i++){const available=.98*store;out+=available*p;loss+=store-available+available*(1-p-eta*r);store=available*eta*r}if(Math.abs(1-store-out-loss)>1e-10)throw Error("reservoir");recycle.push({eta,charge:.98,cycles:20,output:out,remaining:store,loss});
 }
 return {kernels:sum(Object.values(banks).map(b=>b.length)),adaptive,coherent:{evaluated:grid.length,bestDual,bestSingle,fine,matchedSingle,phaseScan,phaseReflection,recycle},physicalSuccess:false};
}
if(process.argv.length!==3)throw Error('Usage: node omega/r32_adaptive_network.mjs omega/r31_seed_budget_results.json');
console.log(JSON.stringify(experiment(JSON.parse(readFileSync(process.argv[2],'utf8'))),null,2));
