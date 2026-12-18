// R22 normalized coupled-state discovery and energy ledger; synthetic only.
function experiment(){
 const n=4,k=[2,3,4,5],lambda=[1,1,1,1],dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0),norm=a=>Math.max(...a.map(Math.abs));
 const lib=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){lib.push({type:"bilinear",i,j});lib.push({type:"quartic",i,j})}
 const terms=(kind,i,j)=>lib.findIndex(t=>t.type===kind&&t.i===i&&t.j===j);
 const truth=[[terms("bilinear",0,2),-2],[terms("quartic",1,3),1]];
 // q=ticks/4, coefficients=ticks/4. Residual gradients scaled by 256 are integers.
 function feature(q,id){
  const {type,i,j}=lib[id],a=[0,0,0,0];
  if(type==="bilinear"){a[i]=16*q[j];a[j]=16*q[i]}else{a[i]=a[j]=(q[i]+q[j])**3}
  return a;
 }
 function response(q,model){const a=[0,0,0,0];for(const [id,c] of model){const f=feature(q,id);for(let i=0;i<n;i++)a[i]+=c*f[i]}return a}
 function stability(model){const r=k.slice();for(const [id,c] of model){const {type,i,j}=lib[id];if(type==="bilinear"){r[i]-=Math.abs(c)/4;r[j]-=Math.abs(c)/4}else if(c<0)return -Infinity}return Math.min(...r)}
 const models=[[]];for(let i=0;i<lib.length;i++){const cs=lib[i].type==="bilinear"?[-2,-1,1,2]:[1,2];for(const c of cs){models.push([[i,c]]);for(let j=i+1;j<lib.length;j++)for(const d of lib[j].type==="bilinear"?[-2,-1,1,2]:[1,2])models.push([[i,c],[j,d]])}}
 const admissible=models.filter(m=>stability(m)>0);
 // Fixed, disjoint state vectors and deterministic integer noise.
 let seed=812734;const random=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed};
 const used=new Set();function samples(count,model){const out=[];while(out.length<count){const q=Array.from({length:n},()=>random()%9-4),key=q.join(",");if(used.has(key))continue;used.add(key);const y=response(q,model).map(v=>v+(random()%5-2));out.push({q,y})}return out}
 const train=samples(12,truth),hold=samples(8,truth),epsilon=2;
 function match(model,data){return data.every(d=>norm(response(d.q,model).map((v,i)=>v-d.y[i]))<=epsilon)}
 const trainCandidates=admissible.filter(m=>match(m,train)),survivors=trainCandidates.filter(m=>match(m,hold));
 if(survivors.length!==1||JSON.stringify(survivors[0])!==JSON.stringify(truth))throw Error("discovery replay failed "+JSON.stringify(survivors));
 const nullTrain=samples(12,[]),nullHold=samples(8,[]),nullSurvivors=admissible.filter(m=>match(m,nullTrain)&&match(m,nullHold));
 if(nullSurvivors.length!==1||nullSurvivors[0].length!==0)throw Error("null failed");
 const impossible=hold.map((d,i)=>i===0?{q:d.q,y:d.y.map(v=>v+10000)}:d);
 if(trainCandidates.some(m=>match(m,impossible)))throw Error("contradiction failed");
 const selected=survivors[0],coeff=selected.map(([id,c])=>({...lib[id],coefficient:c/4}));
 // Dimensionless energy; quartic coefficient c means c*(qi+qj)^4/4.
 function V(q){let v=q.reduce((s,x,i)=>s+k[i]*x*x/2+lambda[i]*x**4/4,0);for(const t of coeff){const x=q[t.i],y=q[t.j];v+=t.type==="bilinear"?t.coefficient*x*y:t.coefficient*(x+y)**4/4}return v}
 function grad(q){const a=q.map((v,i)=>k[i]*v+lambda[i]*v**3);for(const t of coeff){const {i,j,coefficient:c}=t;if(t.type==="bilinear"){a[i]+=c*q[j];a[j]+=c*q[i]}else{const f=c*(q[i]+q[j])**3;a[i]+=f;a[j]+=f}}return a}
 let gradientError=0,reciprocityError=0;const h=1e-5;
 for(const d of train.concat(hold)){const q=d.q.map(x=>x/4),g=grad(q);for(let i=0;i<n;i++){let a=q.slice(),b=q.slice();a[i]+=h;b[i]-=h;gradientError=Math.max(gradientError,Math.abs((V(a)-V(b))/(2*h)-g[i]));const ga=grad(a),gb=grad(b);for(let j=0;j<n;j++){let x=q.slice(),y=q.slice();x[j]+=h;y[j]-=h;reciprocityError=Math.max(reciprocityError,Math.abs((ga[j]-gb[j]-grad(x)[i]+grad(y)[i])/(2*h)))}}}
 if(gradientError>1e-8||reciprocityError>1e-8)throw Error("gradient control");
 // Exact average gradient for cubic gradient by 2-point Gauss (up to roundoff).
 function avf(q,Q){const a=(1-1/Math.sqrt(3))/2,b=1-a,g=grad(q.map((v,i)=>v+a*(Q[i]-v))),j=grad(q.map((v,i)=>v+b*(Q[i]-v)));return g.map((v,i)=>(v+j[i])/2)}
 const H=(q,p)=>V(q)+dot(p,p)/2;
 function simulate(dt,steps,damping,drive){
  let q=[.2,-.1,.1,.05],p=[0,0,0,0],initial=H(q,p),work=0,heat=0,maxResidual=0,maxChainError=0,maxIterations=0;
  for(let step=0;step<steps;step++){
   const f=[drive*Math.sin((step+.5)*dt*1.7),0,0,0];let P=p.slice(),Q,iterations=0,converged=false;
   for(;iterations<60;iterations++){
    Q=q.map((v,i)=>v+dt*(p[i]+P[i])/2);const g=avf(q,Q);
    const next=p.map((v,i)=>v+dt*(f[i]-g[i]-damping*(v+P[i])/2));
    const err=norm(next.map((v,i)=>v-P[i]));P=next;if(err<1e-14){converged=true;break}
   }
   if(!converged)throw Error("implicit solve failed");
   Q=q.map((v,i)=>v+dt*(p[i]+P[i])/2);
   const v=p.map((v,i)=>(v+P[i])/2),dq=Q.map((x,i)=>x-q[i]),g=avf(q,Q);
   maxChainError=Math.max(maxChainError,Math.abs(V(Q)-V(q)-dot(g,dq)));
   work+=dt*dot(f,v);heat+=dt*damping*dot(v,v);q=Q;p=P;
   maxResidual=Math.max(maxResidual,Math.abs(H(q,p)+heat-initial-work));maxIterations=Math.max(maxIterations,iterations+1);
  }
  if(maxResidual>1e-9||maxChainError>1e-12||heat<0)throw Error("energy replay");
  return {dt,steps,initial,final:H(q,p),work,heat,maxResidual,maxChainError,maxIterations,finalQ:q,finalP:p};
 }
 const isolated=simulate(.005,2000,0,0),driven=simulate(.005,2000,.12,.3),refined=simulate(.0025,4000,.12,.3);
 // Soft-mode enhancement: symmetric pair q1=q2, V quadratic plus positive quartic,
 // solve k_eff*q+q^3=f. A near-zero eigenvalue increases small-signal response only.
 const soft=[1,.1,.01,.001].map(k=>{
  const f=.001;let lo=0,hi=1;for(let j=0;j<90;j++){const m=(lo+hi)/2;if(k*m+m**3>f)hi=m;else lo=m}const q=(lo+hi)/2;
  if(Math.abs(k*q+q**3-f)>1e-14)throw Error("soft mode");
  return {stiffness:k,linearSusceptibility:1/k,finiteResponse:q,finiteSecantSusceptibility:q/f,linearPrediction:f/k};
 });
 // Hypothetical gravity charge must be learned from independent force observations.
 // No conversion of constitutive coefficients into gravitational charge.
 const missionMass=100,activeMass=1,gravity=9.81;
 const gravityGate={missionMass,activeMass,target:missionMass*gravity,requiredBetaAtFullActivation:missionMass/activeMass,gravitationalCoefficientIdentified:false,physicalSuccess:false};
 return {modes:["electric-like","magnetic-like","elastic-like","scalar-order-parameter"],library:lib,generated:models.length,admitted:admissible.length,trainCount:train.length,holdoutCount:hold.length,scalarObservations:(train.length+hold.length)*n,noiseBound:epsilon/256,trainingSurvivors:trainCandidates.length,heldoutSurvivors:survivors.length,selected:coeff,globalHessianLowerBound:stability(selected),maxTrainingResidual:Math.max(...train.map(d=>norm(response(d.q,selected).map((v,i)=>v-d.y[i]))))/256,maxHeldoutResidual:Math.max(...hold.map(d=>norm(response(d.q,selected).map((v,i)=>v-d.y[i]))))/256,nullSurvivors:nullSurvivors.length,contradictionRejected:true,gradientError,reciprocityError,isolated,driven,refined,finalStateRefinementDifference:Math.max(norm(driven.finalQ.map((v,i)=>v-refined.finalQ[i])),norm(driven.finalP.map((v,i)=>v-refined.finalP[i]))),soft,gravityGate,physicalSuccess:false};
}
console.log(JSON.stringify(experiment(),null,2));
