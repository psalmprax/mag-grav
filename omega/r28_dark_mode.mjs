// R28 coherent dark-mode transfer; normalized classical mode-action model.
function experiment(){
 const sum=a=>a.reduce((s,v)=>s+v,0);
 const nominal={loss:[.004,.8,.008],det:[0,0,0],mismatch:0};
 function simulate(protocol,T,env,step=.04,trace=false){
  const N=Math.ceil(T/step),h=T/N;let y=[1,0,0,0,0,0,0,0,0],peak=0,res=0,area=0,history=[];
  const shape=u=>protocol.shape==="linear"?u:protocol.shape==="cosine"?.5*(1-Math.cos(Math.PI*u)):u*u*(3-2*u);
  const control=t=>{let u=Math.max(0,Math.min(1,t/T)),g=protocol.g;
   if(protocol.type==="dark"){let a=Math.PI/2*shape(u);return [g*Math.sin(a),g*Math.cos(a)]}
   if(protocol.type==="constant"){return [g/Math.sqrt(2),g/Math.sqrt(2)]}
   // Sequential swaps with smooth sin² envelopes; no discontinuities.
   if(u<.5)return [g*Math.sin(2*Math.PI*u)**2,0];
   return [0,g*Math.sin(2*Math.PI*u)**2];
  };
  function rhs(t,y){
   const [g1,g2]=control(t),a=g1*(1+env.mismatch),b=g2*(1-env.mismatch),d=env.det,l=env.loss;
   const r=y.slice(0,3),v=y.slice(3,6);
   const H=x=>[d[0]*x[0]+a*x[1],a*x[0]+d[1]*x[1]+b*x[2],b*x[1]+d[2]*x[2]];
   const hr=H(r),hv=H(v),p=r.map((x,i)=>x*x+v[i]*v[i]);
   return [...r.map((x,i)=>hv[i]-l[i]*x/2),...v.map((x,i)=>-hr[i]-l[i]*x/2),...p.map((x,i)=>l[i]*x)];
  }
  const pop=y=>y.slice(0,3).map((v,i)=>v*v+y[i+3]*y[i+3]);
  if(trace)history.push({t:0,p:pop(y)});
  for(let i=0;i<N;i++){const t=i*h,a=rhs(t,y),b=rhs(t+h/2,y.map((v,j)=>v+h*a[j]/2)),c=rhs(t+h/2,y.map((v,j)=>v+h*b[j]/2)),d=rhs(t+h,y.map((v,j)=>v+h*c[j]));
   const prev=pop(y)[1];y=y.map((v,j)=>v+h*(a[j]+2*b[j]+2*c[j]+d[j])/6);const p=pop(y);
   area+=h*(prev+p[1])/2;peak=Math.max(peak,p[1]);res=Math.max(res,Math.abs(sum(p)+sum(y.slice(6))-1));
   if(trace&&(i%Math.max(1,Math.floor(N/100))===0||i===N-1))history.push({t:(i+1)*h,p});
  }
  const final=pop(y),loss=y.slice(6);
  if(![...final,...loss,res].every(Number.isFinite)||res>2e-6||loss.some(x=>x<0))throw Error("ledger "+res);
  return {protocol,T,env,steps:N,final,transfer:final[2],loss,peakIntermediate:peak,integratedIntermediate:area,ledgerResidual:res,...(trace?{history}:{})};
 }
 const noLoss={loss:[0,0,0],det:[0,0,0],mismatch:0};
 const oracle=simulate({type:"constant",g:1},Math.PI,noLoss,.01);
 if(Math.abs(oracle.transfer-1)>1e-8||Math.abs(oracle.peakIntermediate-.5)>1e-4)throw Error("lossless oracle");
 const sweep=[],times=[4,8,12,16,20,24,32,40,48,64];
 // All nominal candidates same duration and peak coupling-vector norm <=1.
 // Constant and sequential controls optimize strength rather than forcing long oscillations.
 for(const T of times){
  let dark=null,constant=null,sequential=null;
  for(const g of [.1,.2,.3,.4,.5,.6,.7,.8,.9,1]){
   for(const [type,shape] of [["dark","linear"],["dark","cosine"],["dark","smoothstep"],["constant","linear"],["sequential","linear"]]){
    const r=simulate({type,shape,g},T,nominal);
    if(type==="dark"&&(!dark||r.transfer>dark.transfer))dark=r;
    if(type==="constant"&&(!constant||r.transfer>constant.transfer))constant=r;
    if(type==="sequential"&&(!sequential||r.transfer>sequential.transfer))sequential=r;
   }
  }
  sweep.push({T,dark,constant,sequential});
 }
 const best=sweep.reduce((a,b)=>a.dark.transfer>b.dark.transfer?a:b);
 const bestConventional=sweep.flatMap(r=>[r.constant,r.sequential]).reduce((a,b)=>a.transfer>b.transfer?a:b);
 const selected=best.dark,refined=simulate(selected.protocol,selected.T,nominal,.01,true);
 const same=best.constant.transfer>best.sequential.transfer?best.constant:best.sequential;
 if(Math.abs(selected.transfer-refined.transfer)>1e-6||refined.transfer<=same.transfer||refined.peakIntermediate>=same.peakIntermediate)throw Error("comparison replay");
 // Predeclared systematic sensitivity on nominal winner; no retuning.
 const stress=[];for(const det of [-.1,0,.1])for(const mismatch of [-.05,0,.05])for(const loss of [.4,.8,1.2]){
  const env={loss:[.004,loss,.008],det:[0,.05,det],mismatch};
  const r=simulate(selected.protocol,selected.T,env),c=simulate(same.protocol,same.T,env);
  stress.push({det,mismatch,intermediateDecay:loss,dark:r.transfer,conventional:c.transfer,darkLoss:r.loss[1],conventionalLoss:c.loss[1]});
 }
 // Equal nominal coupling norm, but perturbations can exceed it; only nominal
 // protocol comparisons are equal coupling. Analytic instantaneous eigenvector.
 let darkResidual=0;for(let i=0;i<=100;i++){const a=i/100*Math.PI/2,g1=Math.sin(a),g2=Math.cos(a);darkResidual=Math.max(darkResidual,Math.abs(g1*g2-g2*g1))}
 // Mode-action budget does not include physical pump work; no gravity model.
 return {model:{nominal,maxCouplingNorm:1,initialAction:1,units:"dimensionless rotating-wave mode action",pumpEnergyIncluded:false},evaluated:times.length*10*5,sweep,best,refined,sameDurationConventional:same,bestConventional,oracle,darkResidual,stress,stressSummary:{cases:stress.length,minDark:Math.min(...stress.map(x=>x.dark)),maxDark:Math.max(...stress.map(x=>x.dark)),darkWins:stress.filter(x=>x.dark>x.conventional).length},physicalSuccess:false};
}
console.log(JSON.stringify(experiment(),null,2));
