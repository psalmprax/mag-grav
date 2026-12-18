// R25 dimensional elastic surrogate and spectral inverse controls.
import {readFileSync} from 'node:fs';
function experiment(old){
 const eps=1e-12;
 const material={terfenol:{E:30e9,rho:9250},PZT8:{E:1/10e-12,rho:7500},PZT5A:{E:1/15e-12,rho:7500},PZT4:{E:1/12.3e-12,rho:7600}};
 function rod(L,Am,Ap,E,ceramic){
  if(!(L>0&&Am>=0&&Ap>=0&&Am+Ap>0&&E>0))throw Error("invalid rod");
  const p=material[ceramic],EA=Am*E+Ap*p.E,lineMass=Am*material.terfenol.rho+Ap*p.rho,v=Math.sqrt(EA/lineMass),f=v/(2*L);
  return {lengthM:L,magAreaM2:Am,piezoAreaM2:Ap,ceramic,magModulusPa:E,massKg:L*lineMass,EA,lineMass,waveSpeedMps:v,frequencyHz:f};
 }
 const measured=62000,base=rod(.02,10e-6,6e-6,30e9,"PZT8");
 const sensitivity=[25,30,35].map(E=>rod(.02,10e-6,6e-6,E*1e9,"PZT8"));
 const geom=[];for(const ceramic of ["PZT4","PZT5A","PZT8"])for(const L of [.01,.015,.02,.025,.03,.04])for(const fraction of [.25,.5,.625,.75])geom.push(rod(L,16e-6*fraction,16e-6*(1-fraction),30e9,ceramic));
 // Verify the homogenized free-free longitudinal eigenmode with a cell-centered
 // mass-spring discretization, independent application of stiffness operator.
 const spatial=[16,32,64,128].map(N=>{
  const dx=base.lengthM/N,shape=Array.from({length:N},(_,i)=>Math.cos(Math.PI*(i+.5)/N)),K=base.EA/dx,m=base.lineMass*dx;
  const F=shape.map((q,i)=>K*((i?shape[i-1]-q:0)+(i<N-1?shape[i+1]-q:0)));
  const omega2=-F.reduce((s,v,i)=>s+v*shape[i],0)/(m*shape.reduce((s,v)=>s+v*v,0));
  const residual=Math.max(...F.map((v,i)=>Math.abs(v+m*omega2*shape[i])))/(m*omega2);
  return {N,frequencyHz:Math.sqrt(omega2)/(2*Math.PI),relativeFrequencyError:Math.abs(Math.sqrt(omega2)/(2*Math.PI)/base.frequencyHz-1),normalizedEigenResidual:residual};
 });
 if(spatial.some((s,i)=>s.normalizedEigenResidual>1e-9||(i&&s.relativeFrequencyError>=spatial[i-1].relativeFrequencyError/3.9)))throw Error("spatial control");
 // Same normalized R24 benchmark, all independent complex drive amplitudes
 // represented by response q2 real >=0, |q1| fixed by dissipation equality.
 // Analytically minimize drive norm over q1 phase at each q2 magnitude.
 const mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],abs2=a=>a[0]**2+a[1]**2,conj=a=>[a[0],-a[1]];
 let candidates=0,feasible=0,maxPowerResidual=0,maxPhaseCheck=0;
 const opt=[];
 for(const k of [.1,.25,.4]){
  let best=null;const prev=old.harmonic.sweep.find(x=>x.coupling===k);
  // Include known feasible R24 optima as incumbents, and search 401 q2
  // amplitudes (power-fraction grid) per frequency.
  for(let i=0;i<=100;i++){const w=.6+i*.01,A=[1-w*w,.05*w],B=[1.44-w*w,.08*w],C=[-k,0],P=.01;
   const cross=add(mul(conj(A),C),mul(conj(C),B)),mag=Math.hypot(...cross);
   for(let j=0;j<=400;j++){
    candidates++;const frac=j/400,r2=Math.sqrt(2*P*frac/(w*w*.08)),r1=Math.sqrt(2*P*(1-frac)/(w*w*.05));
    if(r1>.8+eps||r2>.8+eps)continue;
    const q1=mag?[ -r1*cross[0]/mag,-r1*cross[1]/mag]:[r1,0],q2=[r2,0];
    const f1=add(mul(A,q1),mul(C,q2)),f2=add(mul(C,q1),mul(B,q2)),fn=Math.sqrt(abs2(f1)+abs2(f2));
    if(fn>.3+eps)continue;
    feasible++;const actual=.5*(mul(f1,conj(mul([0,w],q1)))[0]+mul(f2,conj(mul([0,w],q2)))[0]);maxPowerResidual=Math.max(maxPowerResidual,Math.abs(actual-P));
    if(!best||r2>best.outputAmplitude)best={omega:w,coupling:k,outputAmplitude:r2,otherAmplitude:r1,forceNorm:fn,inputPower:actual,driveAmplitudeRatio:Math.sqrt(abs2(f1))/Math.sqrt(abs2(f2)),relativePhaseDeg:((Math.atan2(f2[1],f2[0])-Math.atan2(f1[1],f1[0]))*180/Math.PI+360)%360,q1,q2,f1,f2};
   }
  }
  if(!best||best.outputAmplitude+eps<prev.single.outputAmplitude)throw Error("incumbent regression");
  // Independent phase sweep at the selected magnitudes must not improve force norm.
  const w=best.omega,A=[1-w*w,.05*w],B=[1.44-w*w,.08*w],C=[-k,0];
  for(let i=0;i<720;i++){const p=2*Math.PI*i/720,q1=[best.otherAmplitude*Math.cos(p),best.otherAmplitude*Math.sin(p)],q2=best.q2,fn=Math.sqrt(abs2(add(mul(A,q1),mul(C,q2)))+abs2(add(mul(C,q1),mul(B,q2))));maxPhaseCheck=Math.max(maxPhaseCheck,best.forceNorm-fn)}
  opt.push({...best,previousSingle:prev.single.outputAmplitude,previousEqualDual:prev.dual.outputAmplitude,improvement:best.outputAmplitude/prev.single.outputAmplitude-1});
 }
 if(maxPowerResidual>1e-12||maxPhaseCheck>1e-12)throw Error("phase or power control");
 // SI dimensional modal proxy: one longitudinal mode, assumed Q and mechanical
 // input 1 mW. Equal-power response from damping P=.5 m_eff w0/Q w² a².
 const response=[];
 for(const Q of [20,50,100]){
  const w0=2*Math.PI*base.frequencyHz,m=base.massKg/2,k=m*w0*w0,d=m*w0/Q,P=.001;
  const a=Math.sqrt(2*P/(d*w0*w0)),strain=Math.PI*a/base.lengthM;
  response.push({Q,mechanicalInputW:P,tipDisplacementM:a,peakStrain:strain,peakInternalAcceleration:w0*w0*a,peakGeneralizedDriveN:d*w0*a,storedEnergyJ:k*a*a/2,heatW:P,adiabaticTemperatureRiseKPerS:P/(base.massKg*400)});
 }
 // Bounded synthetic spectral identification from complex transfer:
 // H=(1-r²+i r/Q)^-1. Known dimensionless gain, injected complex noise.
 // Train on alternating frequencies; heldout interleaved.
 const trueF=base.frequencyHz,trueQ=50;
 function H(f,f0,Q){const r=f/f0,a=1-r*r,b=r/Q,z=a*a+b*b;return [a/z,-b/z]}
 const rows=Array.from({length:32},(_,i)=>{const f=40000+i*1500,h=H(f,trueF,trueQ);return {f,y:[h[0]+.002*Math.sin(i*1.7),h[1]+.002*Math.cos(i*2.1)],split:i%2?"hold":"train"}});
 const loss=(f0,Q,set)=>{const r=rows.filter(x=>x.split===set);return Math.sqrt(r.reduce((s,x)=>{const h=H(x.f,f0,Q);return s+(h[0]-x.y[0])**2+(h[1]-x.y[1])**2},0)/(2*r.length))};
 let winner=null,fitCount=0;for(let f0=45000;f0<=80000;f0+=100)for(let Q=20;Q<=100;Q+=2){fitCount++;const l=loss(f0,Q,"train");if(!winner||l<winner.trainRMSE)winner={f0,Q,trainRMSE:l}}
 // Refine only training data, around coarse result.
 const coarse={...winner};for(let f0=coarse.f0-100;f0<=coarse.f0+100;f0+=2)for(let Q=coarse.Q-2;Q<=coarse.Q+2;Q+=.1){fitCount++;const l=loss(f0,Q,"train");if(l<winner.trainRMSE)winner={f0,Q,trainRMSE:l}}
 winner.holdoutRMSE=loss(winner.f0,winner.Q,"hold");
 if(Math.abs(winner.f0/trueF-1)>1e-3||Math.abs(winner.Q-trueQ)>1||winner.holdoutRMSE>.03)throw Error("spectral identification");
 // Small-signal macrospin frequency: isotropic effective field only.
 // This is a separate control, not coupled spin-lattice dynamics.
 const spin=[.001,.01,.1].map(B=>({effectiveFieldT:B,precessionHz:28e9*B,ratioToAcoustic:28e9*B/base.frequencyHz}));
 // Peak local vibration acceleration is not COM acceleration: for homogeneous
 // axial mode, paired positions cancel momentum (discrete antisymmetry).
 const N=128,modeSum=Array.from({length:N},(_,i)=>Math.cos(Math.PI*(i+.5)/N)).reduce((a,b)=>a+b,0)/N;
 if(Math.abs(modeSum)>1e-12)throw Error("COM mode");
 return {material,reference:{measuredHz:measured,base,relativeDiscrepancy:base.frequencyHz/measured-1,sensitivity,geometry:geom,spatial},optimization:{candidates,feasible,maxPowerResidual,maxPhaseCheck,results:opt},dimensionalResponse:response,identification:{synthetic:true,train:16,holdout:16,candidates:fitCount,trueF,trueQ,winner},spin,modeSum,physicalSuccess:false};
}
if(process.argv.length!==3)throw Error('Usage: node omega/r25_material_spectrum.mjs omega/r24_spectral_results.json');
console.log(JSON.stringify(experiment(JSON.parse(readFileSync(process.argv[2],'utf8'))),null,2));
