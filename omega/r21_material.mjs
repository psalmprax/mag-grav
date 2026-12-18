// R21 material-state screening and synthetic metrology controls.
function experiment(){
 const c=299792458,G=6.67430e-11,g=9.81,mu0=4*Math.PI*1e-7,R=6371000;
 const mass=100,active=1,E=1e6,target=mass*g;
 const close=(a,b,t=1e-10)=>{if(!Number.isFinite(a)||Math.abs(a-b)>t*Math.max(1,Math.abs(b)))throw Error("control mismatch "+a+" "+b)};
 function stress(B,V){
  if(!(B>=0&&V>0&&Number.isFinite(B*B*V)))throw Error("invalid field");
  const u=B*B/(2*mu0),U=u*V;
  // Integrated T^ij for uniform B along z. Ideal stationary isolated support
  // cancels integrated stress; its own rest energy is not included in U.
  const field=[U,U,-U],support=field.map(x=>-x),total=field.map((x,i)=>x+support[i]);
  return {B,V,energy:U,energyMass:U/c**2,externalEnergyWeight:g*U/c**2,fieldStressDiagonal:field,idealSupportStressDiagonal:support,totalStressDiagonal:total,fieldOnlyTolmanTerm:(U+field.reduce((a,b)=>a+b,0))/c**2};
 }
 function naturalMagnetic(B,moment){
  if(!(B>=0&&moment>=0&&Number.isFinite(B*moment)))throw Error("invalid moment");
  const gradient=3*B/R;
  return {B,moment,radialGradient:gradient,optimisticRadialForce:moment*gradient,fractionOfWeight:moment*gradient/target,requiredMoment:target/gradient};
 }
 // Local constant-g conservative potential U=(M-beta*m_active*s)g*z,
 // beta is a hypothetical fractional reduction referenced to active mass.
 // This is a local prescribed potential only; does not determine intrinsic
 // transition energy or the absolute scalar-field value.
 function stateCycle(beta,z0,z1,s0,s1){
  if(![beta,z0,z1,s0,s1].every(Number.isFinite)||beta<0||s0<0||s0>1||s1<0||s1>1||z1<z0)throw Error("invalid cycle");
  const U=(z,s)=>(mass-beta*active*s)*g*z;
  const steps=[U(z0,s1)-U(z0,s0),U(z1,s1)-U(z0,s1),U(z1,s0)-U(z1,s1),U(z0,s0)-U(z1,s0)];
  return {beta,steps,activationWork:steps[0]+steps[2],translationWork:steps[1]+steps[3],cycleWork:steps.reduce((a,b)=>a+b,0),upwardCorrection:beta*active*g,netDownwardForce:(mass-beta*active*s1)*g};
 }
 // Orthogonal full-factorial synthetic metrology: independent state, reversal,
 // gradient sign and matched thermal dummy. Interaction columns identify
 // magnetic (state*gradient) and thermal state dependence; state-only artifact
 // remains indistinguishable from anomalous gravity.
 const features=(s,r,b,t)=>[1,s,r,b,t,s*b,s*t];
 function fit(rows){
  const p=7,A=Array.from({length:p},()=>Array(p+1).fill(0));
  for(const d of rows){const x=features(...d.factors);for(let i=0;i<p;i++){for(let j=0;j<p;j++)A[i][j]+=x[i]*x[j];A[i][p]+=x[i]*d.y;}}
  for(let i=0;i<p;i++){let k=i;for(let j=i+1;j<p;j++)if(Math.abs(A[j][i])>Math.abs(A[k][i]))k=j;if(Math.abs(A[k][i])<1e-10)throw Error("rank deficient");[A[k],A[i]]=[A[i],A[k]];const q=A[i][i];A[i]=A[i].map(v=>v/q);for(let j=0;j<p;j++)if(j!==i){const f=A[j][i];A[j]=A[j].map((v,n)=>v-f*A[i][n]);}}
  return A.map(row=>row[p]);
 }
 const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0);
 const synthetic=[.2,0,.03,.04,.5,.7,.25];
 const alternative=synthetic.map((v,i)=>i===1?.01:v);
 const rows=(coef,levels)=>{const a=[];for(const s of [-1,1])for(const r of [-1,1])for(const b of levels)for(const t of levels){const factors=[s,r,b,t];a.push({factors,y:dot(features(...factors),coef)})}return a};
 const trial=coef=>{const train=rows(coef,[-1,1]),hold=rows(coef,[-.5,.5]),f=fit(train);return {train:train.length,holdout:hold.length,coefficients:f,maximumHeldoutResidual:Math.max(...hold.map(d=>Math.abs(dot(features(...d.factors),f)-d.y))),naiveStateContrast:2*f[1],stateContrastWithGradientAndThermalAtOne:2*(f[1]+f[5]+f[6])}};
 const nullCase=trial(synthetic),injected=trial(alternative);
 close(nullCase.coefficients[1],0);close(injected.coefficients[1],.01);
 if(nullCase.maximumHeldoutResidual>1e-12||injected.maximumHeldoutResidual>1e-12)throw Error("metrology replay");
 let rejected=false;try{fit(rows(synthetic,[1]))}catch(e){if(e.message==="rank deficient")rejected=true;else throw e;}if(!rejected)throw Error("rank failure");
 const field=stress(1,.001),geomagnetic=naturalMagnetic(50e-6,active*100),cycle=stateCycle(1,0,1,0,1),hoverCycle=stateCycle(mass/active,0,1,0,1);
 close(field.totalStressDiagonal.reduce((a,b)=>a+b,0),0);close(field.fieldOnlyTolmanTerm,2*field.energyMass,1e-20);close(cycle.cycleWork,0);close(hoverCycle.netDownwardForce,0);
 const thermalCopper={reportedFractionPerK:2e-8,deltaK:150,conditionalFraction:2e-8*150,conditionalActiveForce:active*g*2e-8*150};
 const transition={reportedEta:2e-3,conditionalActiveForce:active*g*2e-3,conditionalFractionOfVehicleWeight:active*2e-3/mass,requiredFractionForHover:mass/active,ratioRequiredToReported:mass/active/(2e-3)};
 // Reported NMR resolution is NOT a confidence interval or a bound on arbitrary states.
 const nmr={reportedMassResolutionKg:.38e-9,forceResolution:.38e-9*g};
 const energyTransfer={energy:E,externalEnergyAddedWeight:E*g/c**2,closedInternalRedistributionLeadingMassChange:0,conditionalMassEnergyFraction:E/(mass*c**2),hypotheticalDifferentialEnergyCouplingForHover:mass*c**2/E};
 return {mission:{mass,active,target,E},field,geomagnetic,cycle,hoverCycle,thermalCopper,transition,nmr,energyTransfer,metrology:{nullCase,injected,rankDeficientRejected:rejected,unidentifiableStateOnlyArtifact:true,synthetic:true},physicalSuccess:false};
}
console.log(JSON.stringify(experiment(),null,2));
