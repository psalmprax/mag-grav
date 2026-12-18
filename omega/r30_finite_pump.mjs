// R30 finite-pump three-wave conversion, normalized canonical mode amplitudes.
import {readFileSync} from 'node:fs';
function experiment(old){
 const R=old.reference.carrierRatio,lowHz=old.reference.acousticHz,nominal=[.004,.008,.02];
 const mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],conj=a=>[a[0],-a[1]],abs2=a=>a[0]**2+a[1]**2,minusI=a=>[a[1],-a[0]];
 const sum=a=>a.reduce((s,v)=>s+v,0);
 function simulate(direction,seed,g,T,det=0,loss=nominal,step=.02){
  const freq=[R+det,1,R-1],init=direction==="down"?[1,0,seed]:[0,1,seed],E0=sum(init.map((n,i)=>n*freq[i]));
  const N=Math.ceil(T/step),h=T/N;
  let y=[Math.sqrt(init[0]),0,Math.sqrt(init[1]),0,Math.sqrt(init[2]),0,0,0,0,0,0,0];
  const pop=y=>[0,1,2].map(i=>abs2(y.slice(2*i,2*i+2)));
  const coupling=t=>g*Math.sin(Math.PI*t/T)**2;
  const derivative=t=>g*Math.PI/T*Math.sin(2*Math.PI*t/T);
  const corr=y=>2*mul(conj(y.slice(0,2)),mul(y.slice(2,4),y.slice(4,6)))[0];
  const energy=(t,y)=>sum(pop(y).map((n,i)=>n*freq[i]))+coupling(t)*corr(y);
  let maxMR=0,maxEnergy=0,minDamping=Infinity;
  function rhs(t,y){
   const a=y.slice(0,2),b=y.slice(2,4),c=y.slice(4,6),n=pop(y),k=coupling(t);
   const fields=[mul(b,c),mul(a,conj(c)),mul(a,conj(b))];
   const ds=fields.flatMap((f,i)=>minusI(f.map((v,j)=>k*v+(i===0?det*a[j]:0))).map((v,j)=>v-loss[i]*y[2*i+j]/2));
   const w=derivative(t)*corr(y),d=sum(n.map((v,i)=>v*freq[i]*loss[i]))+.5*sum(loss)*k*corr(y);
   minDamping=Math.min(minDamping,d);
   return [...ds,...n.map((v,i)=>v*loss[i]),Math.max(w,0),Math.max(-w,0),d];
  }
  for(let i=0;i<N;i++){
   const t=i*h,a=rhs(t,y),b=rhs(t+h/2,y.map((v,j)=>v+h*a[j]/2)),c=rhs(t+h/2,y.map((v,j)=>v+h*b[j]/2)),d=rhs(t+h,y.map((v,j)=>v+h*c[j]));
   y=y.map((v,j)=>v+h*(a[j]+2*b[j]+2*c[j]+d[j])/6);
   const n=pop(y),adjust=n.map((v,i)=>v+y[6+i]);
   maxMR=Math.max(maxMR,Math.abs(adjust[0]+adjust[1]-init[0]-init[1]),Math.abs(adjust[0]+adjust[2]-init[0]-init[2]));
   maxEnergy=Math.max(maxEnergy,Math.abs(energy((i+1)*h,y)+y[11]-E0-y[9]+y[10])/E0);
  }
  const n=pop(y),target=direction==="down"?1:0,converted=n[target],input=E0+y[9],gross=n[target]*freq[target]/input;
  if(![...n,...y,maxEnergy,maxMR].every(Number.isFinite)||maxMR>2e-6||maxEnergy>2e-6||minDamping< -1e-10||converted>Math.min(direction==="down"?1:seed,1)+2e-6)throw Error("ledger "+JSON.stringify({direction,seed,g,T,det,maxMR,maxEnergy,minDamping,converted}));
  return {direction,seed,g,T,det,loss,steps:N,initialAction:init,finalAction:n,actionLoss:y.slice(6,9),converted,targetEnergy:n[target]*freq[target],initialEnergy:E0,positiveWork:y[9],negativeWork:y[10],dissipatedEnergy:y[11],finalBareEnergy:sum(n.map((v,i)=>v*freq[i])),grossEfficiency:gross,maxMR,maxEnergy,minDamping,pumpActionChange:n[2]-seed,pumpEnergyChange:(n[2]-seed)*freq[2]};
 }
 const zero=simulate("up",1,0,5,0,[0,0,0]);if(zero.converted!==0)throw Error("zero coupling");
 // Exact equal-seed lossless upconversion: n_high=tanh²(integral g dt).
 const oracle=simulate("up",1,.2,10,0,[0,0,0],.005),expected=Math.tanh(1)**2;
 if(Math.abs(oracle.converted-expected)>1e-9)throw Error("analytic oracle");
 // With neither daughter seeded, classical downconversion cannot start.
 const unseeded=simulate("down",0,.4,10,0,[0,0,0]);if(unseeded.converted!==0)throw Error("unseeded classical control");
 let evaluated=0;const winners=[];
 for(const direction of ["down","up"])for(const seed of [.25,1,4,16]){
  let best=null;for(const g of [.1,.2,.4])for(const T of [2,3,4,6,8,12,16,24,32]){
   evaluated++;const r=simulate(direction,seed,g,T);if(!best||r.converted>best.converted)best=r;
  }winners.push(best);
 }
 const bestDown=winners.filter(x=>x.direction==="down").reduce((a,b)=>a.converted>b.converted?a:b);
 const bestUp=winners.filter(x=>x.direction==="up").reduce((a,b)=>a.converted>b.converted?a:b);
 const bestGrossDown=winners.filter(x=>x.direction==="down").reduce((a,b)=>a.grossEfficiency>b.grossEfficiency?a:b);
 const bestGrossUp=winners.filter(x=>x.direction==="up").reduce((a,b)=>a.grossEfficiency>b.grossEfficiency?a:b);
 const refined=[bestDown,bestUp,bestGrossDown,bestGrossUp].map(r=>simulate(r.direction,r.seed,r.g,r.T,r.det,r.loss,.005));
 for(let i=0;i<refined.length;i++)if(Math.abs(refined[i].converted-[bestDown,bestUp,bestGrossDown,bestGrossUp][i].converted)>2e-6)throw Error("refinement");
 const stress=[];for(const r of [bestDown,bestUp])for(const det of [-.2,0,.2])for(const scale of [.5,1,2])stress.push(simulate(r.direction,r.seed,r.g,r.T,det,nominal.map(x=>x*scale)));
 return {reference:{highHz:28e6,lowHz,pumpHz:28e6-lowHz,ratio:R,oneStepDownconversionEnergyCeiling:1/R},evaluated,winners,bestDown,bestUp,bestGrossDown,bestGrossUp,refined,oracle:{actual:oracle.converted,expected,error:Math.abs(oracle.converted-expected)},zeroCoupling:zero.converted,unseededClassical:unseeded.converted,stress,physicalSuccess:false};
}
if(process.argv.length!==3)throw Error('Usage: node omega/r30_finite_pump.mjs omega/r26_spin_beat_results.json');
console.log(JSON.stringify(experiment(JSON.parse(readFileSync(process.argv[2],'utf8'))),null,2));
