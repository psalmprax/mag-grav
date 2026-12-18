// R29 accelerated and multi-mode transfer, conditional energy ledger.
import {readFileSync} from 'node:fs';
function experiment(old){
 const carrier=200,nominal={loss:[.004,.8,.08,.008],det:[0,0,0,0],mismatch:0,directError:0};
 const sum=a=>a.reduce((s,v)=>s+v,0);
 function simulate(p,T,env,step=.04){
  const N=Math.ceil(T/step),h=T/N;
  const maxD=(p.shape==="cosine"?Math.PI/2:1)*Math.PI/(2*T),directMax=p.cd*maxD;
  if(directMax>1+1e-14)return null;
  const g=p.strength*Math.sqrt(Math.max(0,1-directMax**2));
  function edges(t){
   const u=t/T,theta=Math.PI/2*(p.shape==="cosine"?.5*(1-Math.cos(Math.PI*u)):u),dtheta=Math.PI/(2*T)*(p.shape==="cosine"?Math.PI/2*Math.sin(Math.PI*u):1),ddtheta=p.shape==="cosine"?Math.PI**3/(4*T*T)*Math.cos(Math.PI*u):0;
   const a=g*Math.sin(theta)*(1+env.mismatch),b=g*Math.cos(theta)*(1-env.mismatch),da=g*Math.cos(theta)*dtheta*(1+env.mismatch),db=-g*Math.sin(theta)*dtheta*(1-env.mismatch);
   const v=Math.sqrt(p.low),w=Math.sqrt(1-p.low);
   return [[0,1,a*w,0,da*w,0],[1,3,b*w,0,db*w,0],[0,2,a*v,0,da*v,0],[2,3,b*v,0,db*v,0],[0,3,0,p.cd*dtheta*(1+env.directError),0,p.cd*ddtheta*(1+env.directError)]];
  }
  // 4 real, 4 imaginary, 4 action losses, positive and negative work,
  // energy lost, integral coupling norm² and integral slew².
  let y=[1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],peak=0,peakHigh=0,actionError=0,energyError=0,maxCoupling=0;
  const pop=y=>y.slice(0,4).map((v,i)=>v*v+y[i+4]*y[i+4]);
  const corr=(y,i,j,a,b)=>2*(a*(y[i]*y[j]+y[i+4]*y[j+4])-b*(y[i]*y[j+4]-y[i+4]*y[j]));
  const E=(t,y,bare=false)=>sum(pop(y).map((x,i)=>x*(carrier+env.det[i])))+(bare?0:sum(edges(t).map(([i,j,a,b])=>corr(y,i,j,a,b))));
  const initial=E(0,y,true);
  function rhs(t,y){
   const es=edges(t),r=y.slice(0,4),v=y.slice(4,8),P=pop(y),l=env.loss,det=env.det;
   const dr=r.map((x,i)=>det[i]*v[i]-.5*l[i]*x),dv=v.map((x,i)=>-det[i]*r[i]-.5*l[i]*x);
   let work=0,loss=sum(P.map((x,i)=>x*l[i]*(carrier+det[i]))),norm=0,slew=0;
   const diag=l.map((x,i)=>x*(carrier+det[i]));
   for(const [i,j,a,b,da,db] of es){
    dr[i]+=a*v[j]+b*r[j];dv[i]+=-a*r[j]+b*v[j];dr[j]+=a*v[i]-b*r[i];dv[j]+=-a*r[i]-b*v[i];
    work+=corr(y,i,j,da,db);loss+=.5*(l[i]+l[j])*corr(y,i,j,a,b);
    norm+=a*a+b*b;slew+=da*da+db*db;
    const off=.5*(l[i]+l[j])*Math.hypot(a,b);diag[i]-=off;diag[j]-=off;
   }
   if(Math.min(...diag)<-1e-12||loss< -1e-12)throw Error("nonpassive energy damping");
   maxCoupling=Math.max(maxCoupling,Math.sqrt(norm));
   return [...dr,...dv,...P.map((x,i)=>x*l[i]),Math.max(work,0),Math.max(-work,0),loss,norm,slew];
  }
  // Sudden engagement of coupling: initial pure source gives zero interaction energy.
  const startJump=E(0,y)-initial;y[12]+=Math.max(0,startJump);y[13]+=Math.max(0,-startJump);
  for(let n=0;n<N;n++){
   const t=n*h,a=rhs(t,y),b=rhs(t+h/2,y.map((x,i)=>x+h*a[i]/2)),c=rhs(t+h/2,y.map((x,i)=>x+h*b[i]/2)),d=rhs(t+h,y.map((x,i)=>x+h*c[i]));
   y=y.map((x,i)=>x+h*(a[i]+2*b[i]+2*c[i]+d[i])/6);
   const P=pop(y);peak=Math.max(peak,P[1]+P[2]);peakHigh=Math.max(peakHigh,P[1]);
   actionError=Math.max(actionError,Math.abs(sum(P)+sum(y.slice(8,12))-1));
   energyError=Math.max(energyError,Math.abs(E((n+1)*h,y)+y[14]-initial-y[12]+y[13]));
  }
  const endJump=E(T,y,true)-E(T,y);y[12]+=Math.max(0,endJump);y[13]+=Math.max(0,-endJump);
  const P=pop(y),output=(carrier+env.det[3])*P[3],bare=E(T,y,true);
  energyError=Math.max(energyError,Math.abs(bare+y[14]-initial-y[12]+y[13]));
  if(![...P,...y,energyError].every(Number.isFinite)||energyError>1e-4||actionError>1e-6)throw Error("ledger "+JSON.stringify({p,T,energyError,actionError}));
  // Nonregenerative positive work and hypothetical controller overhead.
  const cost=rho=>initial+y[12]+rho*y[15]+.1*rho*y[16];
  return {p,T,steps:N,transfer:P[3],final:P,actionLoss:y.slice(8,12),peakIntermediate:peak,peakHigh,initialEnergy:initial,finalBareEnergy:bare,targetEnergy:output,positiveControlWork:y[12],negativeControlWork:y[13],dissipatedEnergy:y[14],couplingIntegral:y[15],slewIntegral:y[16],maxCoupling,actionError,energyError,efficiencies:[0,1,5,20].map(rho=>({rho,efficiency:output/cost(rho),input:cost(rho)}))};
 }
 const replay=simulate({low:0,cd:0,shape:"linear",strength:1},20,nominal);
 if(Math.abs(replay.transfer-old.best.dark.transfer)>1e-8)throw Error("R28 mismatch");
 const lossless={loss:[0,0,0,0],det:[0,0,0,0],mismatch:0,directError:0};
 const oracle=simulate({low:0,cd:1,shape:"linear",strength:.75},3,lossless,.01);
 if(Math.abs(oracle.transfer-1)>1e-8||oracle.peakIntermediate>1e-12)throw Error("shortcut oracle");
 const all=[];let evaluated=0;
 for(const T of [2,3,4,6,8,12,16,20,24])for(const low of [0,.5,1])for(const cd of [0,.5,1])for(const shape of ["linear","cosine"])for(const strength of [.5,.75,1]){
  evaluated++;const r=simulate({low,cd,shape,strength},T,nominal);if(r&&r.maxCoupling<=1+1e-12)all.push(r);
 }
 // Independent direct-only reference, same additional channel permitted.
 for(const T of [2,3,4,6,8,12,16,20,24])for(const shape of ["linear","cosine"]){evaluated++;const r=simulate({low:0,cd:1,shape,strength:0},T,nominal);if(r&&r.maxCoupling<=1+1e-12)all.push(r)}
 const groups={original:all.filter(r=>r.p.low===0&&r.p.cd===0),parallel:all.filter(r=>r.p.low===.5&&r.p.cd===0),lowLoss:all.filter(r=>r.p.low===1&&r.p.cd===0),shortcut:all.filter(r=>r.p.strength>0&&r.p.cd>0),directOnly:all.filter(r=>r.p.strength===0)};
 const best=Object.fromEntries(Object.entries(groups).map(([k,a])=>[k,a.reduce((x,y)=>x.transfer>y.transfer?x:y)]));
 const winners=[0,1,5,20].map((rho,i)=>({rho,byFamily:Object.fromEntries(Object.entries(groups).map(([k,a])=>[k,a.reduce((x,y)=>x.efficiencies[i].efficiency>y.efficiencies[i].efficiency?x:y)]))}));
 const refined=Object.fromEntries(Object.entries(best).map(([k,r])=>[k,simulate(r.p,r.T,nominal,.01)]));
 for(const k of Object.keys(best))if(Math.abs(best[k].transfer-refined[k].transfer)>1e-6||refined[k].energyError>1e-5)throw Error("refinement");
 const sensitivity=[];for(const det of [-.1,0,.1])for(const mismatch of [-.05,0,.05])for(const directError of [-.1,0,.1]){
  const env={...nominal,det:[0,.05,-.05,det],mismatch,directError};const values=Object.fromEntries(Object.entries(best).map(([k,r])=>[k,simulate(r.p,r.T,env).transfer]));sensitivity.push({det,mismatch,directError,values});
 }
 const stressSummary=Object.fromEntries(Object.keys(best).map(k=>[k,{min:Math.min(...sensitivity.map(x=>x.values[k])),max:Math.max(...sensitivity.map(x=>x.values[k]))}]));
 return {model:{carrier,nominal,costs:[0,1,5,20],actionUnits:"normalized",energyUnits:"normalized common carrier",physicalPumpCostCalibrated:false},evaluated,admitted:all.length,replay,oracle,best,refined,winners,sensitivity,stressSummary,physicalSuccess:false};
}
if(process.argv.length!==3)throw Error('Usage: node omega/r29_accelerated.mjs omega/r28_dark_mode_results.json');
console.log(JSON.stringify(experiment(JSON.parse(readFileSync(process.argv[2],'utf8'))),null,2));
