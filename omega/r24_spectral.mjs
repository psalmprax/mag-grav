// R24 spectral interaction discovery: normalized passive and scalar controls.
function experiment(){
 const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[0],-a[1]],mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],conj=a=>[a[0],-a[1]],abs2=a=>a[0]**2+a[1]**2,scale=(a,s)=>a.map(v=>v*s),div=(a,b)=>scale(mul(a,conj(b)),1/abs2(b));
 const power=.01,d=[.05,.08];let maxPowerError=0,maxEquationError=0;
 function harmonic(w,k,phase,port){
  const A=[1-w*w,w*d[0]],B=[1.44-w*w,w*d[1]],C=[-k,0],det=add(mul(A,B),neg(mul(C,C)));
  let f=port===0?[[1,0],[0,0]]:port===1?[[0,0],[1,0]]:[[1,0],[Math.cos(phase),Math.sin(phase)]];
  let q=[div(add(mul(B,f[0]),neg(mul(C,f[1]))),det),div(add(mul(A,f[1]),neg(mul(C,f[0]))),det)];
  const P=.5*w*w*q.reduce((s,v,i)=>s+d[i]*abs2(v),0),a=Math.sqrt(power/P);
  q=q.map(v=>scale(v,a));f=f.map(v=>scale(v,a));
  const delivered=.5*f.reduce((s,v,i)=>s+mul(v,conj(mul([0,w],q[i])))[0],0);
  maxPowerError=Math.max(maxPowerError,Math.abs(delivered-power));
  maxEquationError=Math.max(maxEquationError,...[add(add(mul(A,q[0]),mul(C,q[1])),neg(f[0])),add(add(mul(C,q[0]),mul(B,q[1])),neg(f[1]))].map(v=>Math.sqrt(abs2(v))));
  const displacement=q.map(v=>Math.sqrt(abs2(v))),force=Math.sqrt(f.reduce((s,v)=>s+abs2(v),0));
  return {omega:w,coupling:k,phaseDeg:phase*180/Math.PI,port,outputAmplitude:displacement[1],displacement,driveNorm:force,inputPower:delivered,feasible:force<=.3&&Math.max(...displacement)<=.8};
 }
 const sweep=[];let evaluated=0,admitted=0;
 for(const k of [.1,.25,.4]){
  let single=null,dual=null;
  for(let i=0;i<=100;i++){const w=.6+i*.01;for(let p=0;p<26;p++){
   const r=harmonic(w,k,p<2?0:(p-2)*Math.PI/12,p<2?p:2);evaluated++;if(!r.feasible)continue;admitted++;
   if(p<2){if(!single||r.outputAmplitude>single.outputAmplitude)single=r}else if(!dual||r.outputAmplitude>dual.outputAmplitude)dual=r;
  }}
  if(!single||!dual)throw Error("no feasible candidate");
  sweep.push({coupling:k,single,dual,dualToSingle:dual.outputAmplitude/single.outputAmplitude});
 }
 if(maxPowerError>1e-12||maxEquationError>1e-12)throw Error("harmonic replay");
 // Independent RK4 controls.
 const rk=(y,t,h,rhs)=>{const a=rhs(t,y),b=rhs(t+h/2,y.map((v,i)=>v+h*a[i]/2)),c=rhs(t+h/2,y.map((v,i)=>v+h*b[i]/2)),e=rhs(t+h,y.map((v,i)=>v+h*c[i]));return y.map((v,i)=>v+h*(a[i]+2*b[i]+2*c[i]+e[i])/6)};
 // Reciprocal energy V=.5*(x²+1.44y²+1.21(z-kxy)²), unit masses.
 // Drive x and y at frequencies 1, 1.5; analyse integer harmonics of .5.
 function mixing(k,stepsPerPeriod,phase){
  const T=4*Math.PI,dt=T/stepsPerPeriod,cycles=32,keep=8;
  const V=q=>.5*(q[0]**2+1.44*q[1]**2+1.21*(q[2]-k*q[0]*q[1])**2);
  const energy=y=>V(y)+.5*y.slice(3,6).reduce((s,v)=>s+v*v,0);
  const damping=[.16,.16,.12];
  const rhs=(t,y)=>{const [x,v,z,px,py,pz]=y,r=z-k*x*v,fx=.08*Math.cos(t),fy=.08*Math.cos(1.5*t+phase);return [px,py,pz,fx-x+1.21*k*v*r-damping[0]*px,fy-1.44*v+1.21*k*x*r-damping[1]*py,-1.21*r-damping[2]*pz,fx*px+fy*py,damping[0]*px*px+damping[1]*py*py+damping[2]*pz*pz]};
  let y=[0,0,0,0,0,0,0,0],maxLedgerError=0,mean=0,count=0,coeff=Array.from({length:11},()=>[0,0]);
  for(let i=0;i<cycles*stepsPerPeriod;i++){
   const t=i*dt;y=rk(y,t,dt,rhs);
   maxLedgerError=Math.max(maxLedgerError,Math.abs(energy(y)+y[7]-y[6]));
   if(i>=(cycles-keep)*stepsPerPeriod){const s=(i+1)*dt;mean+=y[2];count++;for(let j=1;j<=10;j++){coeff[j][0]+=y[2]*Math.cos(.5*j*s);coeff[j][1]+=y[2]*Math.sin(.5*j*s)}}
  }
  const spectrum=coeff.slice(1).map((v,i)=>({omega:.5*(i+1),amplitude:2*Math.hypot(...v)/count}));
  return {coupling:k,phase,steps:cycles*stepsPerPeriod,maxLedgerError,work:y[6],heat:y[7],stored:energy(y),mean:mean/count,difference:spectrum[0].amplitude,sum:spectrum[4].amplitude,spectrum};
 }
 const mixed=mixing(.4,512,0),refined=mixing(.4,1024,0),uncoupled=mixing(0,512,0),phaseShift=mixing(.4,512,Math.PI/2);
 if(mixed.difference<1e-4||mixed.sum<1e-4||uncoupled.difference!==0||uncoupled.sum!==0||mixed.maxLedgerError>1e-5||refined.maxLedgerError>mixed.maxLedgerError/4||Math.abs(mixed.difference-refined.difference)>1e-6)throw Error("mixing replay");
 // Floquet multipliers: monodromy of q''+2 gamma q'+(1+h cos Omega*t)q=0.
 function floquet(h,omega,N){
  const gamma=.03,T=2*Math.PI/omega,dt=T/N;
  const rhs=(t,y)=>[y[1],-2*gamma*y[1]-(1+h*Math.cos(omega*t))*y[0]];
  let a=[1,0],b=[0,1];for(let i=0;i<N;i++){a=rk(a,i*dt,dt,rhs);b=rk(b,i*dt,dt,rhs)}
  const det=a[0]*b[1]-a[1]*b[0],tr=a[0]+b[1],disc=tr*tr-4*det,rho=disc<0?Math.sqrt(det):Math.max(Math.abs((tr+Math.sqrt(disc))/2),Math.abs((tr-Math.sqrt(disc))/2));
  return {modulation:h,omega,multiplierMagnitude:rho,stable:rho<1,detError:Math.abs(det-Math.exp(-2*gamma*T))};
 }
 const floquetCases=[];for(const h of [0,.08,.2,.4])for(let i=0;i<=20;i++){const w=1.6+.04*i;const a=floquet(h,w,256),b=floquet(h,w,512);if(Math.abs(a.multiplierMagnitude-b.multiplierMagnitude)>1e-6||b.detError>1e-8)throw Error("Floquet replay");floquetCases.push(b)}
 const stable=floquetCases.find(d=>d.modulation===0&&Math.abs(d.omega-2)<1e-9),unstable=floquetCases.find(d=>d.modulation===.2&&Math.abs(d.omega-2)<1e-9);
 if(!stable.stable||unstable.stable)throw Error("parametric controls");
 // Linear massive scalar, outgoing harmonic Green factor relative to 1/r.
 // Dimensionless r/lambda=3, frequency ratio f/fc. Above cutoff only outward
 // wave energy flux relative to massless at same frequency and amplitude.
 const scalar=[];for(const length of [1,100,10000,1e6,6371000,1e8]){
  const fc=299792458/(2*Math.PI*length);
  scalar.push({rangeM:length,thresholdHz:fc,cases:[0,.5,.9,1,1.1,2].map(r=>{const s=r*r-1;return {ratio:r,frequencyHz:r*fc,regime:s<0?"evanescent":s===0?"threshold":"propagating",relativeAmplitude:s<0?Math.exp(-3*Math.sqrt(-s)):1,phaseRad:s>0?3*Math.sqrt(s):0,fluxRatio:s>0?Math.sqrt(s)/r:0}})});
 }
 // Complete-system momentum accounting for arbitrary periodic internal force.
 // Two unequal masses, velocity and position integrated with exact per-step constant
 // force; no environmental force. A rectified internal signal remains internal.
 let v=[0,0],x=[0,0],maxMomentum=0,maxCOM=0,meanInternal=0,dt=.01;
 for(let i=0;i<10000;i++){const F=.3+Math.sin(i*dt)+.2*Math.cos(2.5*i*dt),a=[F/2,-F/3];meanInternal+=F/10000;for(let j=0;j<2;j++){x[j]+=v[j]*dt+.5*a[j]*dt*dt;v[j]+=a[j]*dt}maxMomentum=Math.max(maxMomentum,Math.abs(2*v[0]+3*v[1]));maxCOM=Math.max(maxCOM,Math.abs((2*x[0]+3*x[1])/5))}
 if(maxMomentum>1e-9||maxCOM>1e-8)throw Error("momentum replay");
 // Favorable natural-field dipole-gradient control; bounded moment amplitude.
 const gradient=3*50e-6/6371000,earthForce=100*gradient;
 return {harmonic:{evaluated,admitted,power,maxPowerError,maxEquationError,sweep},mixing:{mixed,refined,uncoupled,phaseShift},floquet:{cases:floquetCases.length,unstableCount:floquetCases.filter(d=>!d.stable).length,stable,unstable,grid:floquetCases},scalar,momentum:{steps:10000,meanInternalForce:meanInternal,maxMomentumResidual:maxMomentum,maxCOMDisplacement:maxCOM},naturalField:{gradient,assumedMaximumMoment:100,maxRadialForce:earthForce,fractionOf981N:earthForce/981},physicalSuccess:false};
}
console.log(JSON.stringify(experiment(),null,2));
