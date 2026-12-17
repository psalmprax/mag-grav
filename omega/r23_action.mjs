// R23 bounded scalar-material action and scoped fifth-force controls.
function experiment(){
 const lib=["q1","q2","q1^2","q1*q2","q2^2"],grid=[-2,-1,1,2],models=[[]];
 for(let i=0;i<5;i++)for(const c of grid){models.push([[i,c]]);for(let j=i+1;j<5;j++)for(const d of grid)models.push([[i,c],[j,d]])}
 // normalized fields phi,q1,q2; J in integer units 1/64 at q=ticks/4.
 const sourceTicks=(q,m)=>m.reduce((v,[i,c])=>v+c*[4*q[0],4*q[1],q[0]**2,q[0]*q[1],q[1]**2][i],0);
 let seed=127823;const rng=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed};const used=new Set();
 function samples(n,isNull=false){
  const out=[];while(out.length<n){const q=[rng()%9-4,rng()%9-4],phi=rng()%9-4,key=[...q,phi].join(",");if(used.has(key))continue;used.add(key);
   const j=isNull?0:8*q[0]-q[0]*q[1],y=16*phi-j+(rng()%3-1);
   out.push({q,phi,y});
  }return out;
 }
 const train=samples(12),hold=samples(8),fits=(m,rows)=>rows.every(d=>Math.abs(16*d.phi-sourceTicks(d.q,m)-d.y)<=1);
 const admitted=models.filter(m=>fits(m,train)),selected=admitted.filter(m=>fits(m,hold));
 if(selected.length!==1||JSON.stringify(selected[0])!==JSON.stringify([[0,2],[3,-1]]))throw Error("source recovery");
 const nt=samples(12,true),nh=samples(8,true);const nulls=models.filter(m=>fits(m,nt)&&fits(m,nh));if(nulls.length!==1||nulls[0].length!==0)throw Error("null recovery");
 const bad=hold.map((d,i)=>i===0?{...d,y:d.y+10000}:d);if(admitted.some(m=>fits(m,bad)))throw Error("contradiction accepted");
 const model=selected[0];
 function J(q){let j=0,d=[0,0];for(const [id,t] of model){const c=t/4,x=q[0],y=q[1];j+=c*[x,y,x*x,x*y,y*y][id];const v=[[1,0],[0,1],[2*x,0],[y,x],[0,2*y]][id];d=d.map((a,i)=>a+c*v[i])}return {j,d}}
 function V(s){const [p,x,y]=s,j=J([x,y]).j;return (p-j)**2/2+(x*x+2*y*y)/2+(x**4+y**4)/4}
 function grad(s){const [p,x,y]=s,{j,d}=J([x,y]),r=p-j;return [r,x+x**3-r*d[0],2*y+y**3-r*d[1]]}
 let maxGradientError=0,maxReciprocalError=0,maxIndependentMaterialResidual=0;const h=1e-5;
 for(const d of hold){const [x,y]=d.q.map(v=>v/4),p=d.phi/4,s=[p,x,y],g=grad(s),r=p-x/2+x*y/4;
  const independent=[r,x+x**3-r*(.5-y/4),2*y+y**3+r*x/4];
  maxIndependentMaterialResidual=Math.max(maxIndependentMaterialResidual,...g.map((v,i)=>Math.abs(v-independent[i])));
  for(let i=0;i<3;i++){const a=s.slice(),b=s.slice();a[i]+=h;b[i]-=h;maxGradientError=Math.max(maxGradientError,Math.abs((V(a)-V(b))/(2*h)-g[i]));const ga=grad(a),gb=grad(b);for(let j=0;j<3;j++){const c=s.slice(),e=s.slice();c[j]+=h;e[j]-=h;maxReciprocalError=Math.max(maxReciprocalError,Math.abs((ga[j]-gb[j]-grad(c)[i]+grad(e)[i])/(2*h)))}}
 }
 if(maxGradientError>1e-8||maxReciprocalError>1e-8||maxIndependentMaterialResidual>1e-14)throw Error("variational verification");
 // Positive gauge kinetic function, fixed homogeneous canonical D and B control.
 // This is a reduced Hamiltonian at fixed D,B, not a Maxwell evolution solver.
 let maxEMGradientError=0,minZ=Infinity,maxZ=0;
 function em(s,D,B){const logZ=.2*s[0]-.1*s[1]*s[2],Z=Math.exp(logZ),uD=D*D/(2*Z),uB=Z*B*B/2;
  return {Z,U:uD+uB,gradient:[.2,-.1*s[2],-.1*s[1]].map(v=>v*(uB-uD))}}
 for(const d of train.concat(hold)){const s=[d.phi/4,...d.q.map(v=>v/4)];for(const [D,B] of [[1,0],[0,1],[1,.5]]){const e=em(s,D,B);minZ=Math.min(minZ,e.Z);maxZ=Math.max(maxZ,e.Z);if(e.U<0||!(e.Z>0))throw Error("gauge energy");for(let i=0;i<3;i++){const a=s.slice(),b=s.slice();a[i]+=h;b[i]-=h;maxEMGradientError=Math.max(maxEMGradientError,Math.abs((em(a,D,B).U-em(b,D,B).U)/(2*h)-e.gradient[i]))}}}
 if(maxEMGradientError>1e-8)throw Error("EM gradient");
 // Canonical three-field 1D periodic lattice; stagger-free velocity Verlet.
 function simulate(dt,steps){
  const N=32,dx=2*Math.PI/N;let q=Array.from({length:N},(_,i)=>[.1*Math.sin(i*dx),.2*Math.cos(i*dx),.15*Math.sin(2*i*dx)]),p=q.map(()=>[0,0,0]);
  const acc=q=>q.map((s,i)=>grad(s).map((g,j)=>(q[(i+1)%N][j]+q[(i+N-1)%N][j]-2*s[j])/dx**2-g));
  const energy=(q,p)=>dx*q.reduce((sum,s,i)=>sum+V(s)+p[i].reduce((a,v)=>a+v*v/2,0)+s.reduce((a,v,j)=>a+((q[(i+1)%N][j]-v)/dx)**2/2,0),0);
  const e0=energy(q,p);let drift=0,amplitude=0;
  for(let i=0;i<steps;i++){let a=acc(q);const half=p.map((s,k)=>s.map((v,j)=>v+dt*a[k][j]/2));q=q.map((s,k)=>s.map((v,j)=>v+dt*half[k][j]));a=acc(q);p=half.map((s,k)=>s.map((v,j)=>v+dt*a[k][j]/2));drift=Math.max(drift,Math.abs(energy(q,p)/e0-1));amplitude=Math.max(amplitude,...q.flat().map(Math.abs));}
  return {N,dt,steps,initialEnergy:e0,finalEnergy:energy(q,p),maxRelativeEnergyDrift:drift,maxAmplitude:amplitude};
 }
 const coarse=simulate(.005,1000),fine=simulate(.0025,2000);
 if(!(coarse.maxRelativeEnergyDrift<1e-3&&fine.maxRelativeEnergyDrift<coarse.maxRelativeEnergyDrift/3))throw Error("time refinement");
 // Linear, unscreened scalar exchange, uniform Earth sphere, surface.
 // F_s/F_N=2 beta_E beta_probe S(R/lambda); S includes derivative of Yukawa.
 const R=6371000,g=9.81,active=1,mass=100;
 function shape(x){if(x<.5){let term=1,sum=1;for(let k=0;k<20;k++){term*=x*x/((2*k+2)*(2*k+5));sum+=term}return (1+x)*Math.exp(-x)*sum}
  return 3*(1+x)*((x-1)+(x+1)*Math.exp(-2*x))/(2*x**3)}
 const ranges=[1,100,10000,1e6,R,1e8].map(lambda=>{const s=shape(R/lambda);if(!(s>0&&s<=1.000000000001))throw Error("shape");
  return {lambda,surfaceShape:s,requiredAlpha:-mass/active/s,requiredBetaProduct:-mass/active/(2*s),mediatorRestEnergyEV:1.973269804e-7/lambda,forceForOppositeUnitCharges:2*s*active*g};});
 // Independent radial shell quadrature in moderate x. A uniform sphere form factor
 // =3 int_0^1 t^2 sinh(xt)/(xt) dt. Avoid cancellation near zero.
 let maxShapeError=0;for(const x of [.1,.5,1,5,10]){let sum=0;const n=4096;for(let i=0;i<n;i++){const t=(i+.5)/n;sum+=3*t*t*Math.sinh(x*t)/(x*t)/n}const ref=sum*(1+x)*Math.exp(-x);maxShapeError=Math.max(maxShapeError,Math.abs(shape(x)-ref))}
 if(maxShapeError>1e-6)throw Error("sphere oracle");
 // Differential free-fall screen only for the measured Ti/Pt pair. Exact
 // signed ratio for positive downward accelerations in this toy central field.
 function eta(alphaTi,alphaPt,S){const a=1+alphaTi*S,b=1+alphaPt*S;if(a<=0||b<=0)throw Error("outside positive free-fall comparison");return (alphaTi-alphaPt)*S/(1+(alphaTi+alphaPt)*S/2)}
 const ep={equalChargeEta:eta(.1,.1,1),exampleDifferentialEta:eta(0,1e-12,1),reportedCentral:-1.5e-15,stat:2.3e-15,syst:1.5e-15,illustrativeThreeSigmaLinearEnvelope:3*(2.3+1.5)*1e-15,scope:"Ti/Pt tested compositions only; no activated-state bound"};
 if(ep.equalChargeEta!==0||Math.abs(ep.exampleDifferentialEta-ep.reportedCentral)<=ep.illustrativeThreeSigmaLinearEnvelope)throw Error("EP replay");
 return {discovery:{library:lib,generated:models.length,train:train.length,holdout:hold.length,noiseBound:1/64,trainingSurvivors:admitted.length,heldoutSurvivors:selected.length,selected:model.map(([i,c])=>({term:lib[i],coefficient:c/4})),maxHeldoutResidual:Math.max(...hold.map(d=>Math.abs(16*d.phi-sourceTicks(d.q,model)-d.y)))/64,nullSurvivors:nulls.length,contradictionRejected:true,maxGradientError,maxReciprocalError,maxIndependentMaterialResidual},em:{cases:60,minZ,maxZ,maxEMGradientError},dynamics:{coarse,fine,driftReduction:coarse.maxRelativeEnergyDrift/fine.maxRelativeEnergyDrift},fifthForce:{ranges,maxShapeError,ep,referenceMass:mass,activeMass:active,targetN:mass*g,sameSignChargesAttractive:true,calibratedCharge:false},physicalSuccess:false};
}
console.log(JSON.stringify(experiment(),null,2));
