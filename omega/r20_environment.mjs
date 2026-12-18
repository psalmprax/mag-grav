// R20 frozen R19 AQUAL embedding and external-field controls.
import {readFileSync} from 'node:fs';
const catalog=[
  [
    "Fornax",
    237.1,
    -65.65,
    147
  ],
  [
    "Leo I",
    225.99,
    49.11,
    254
  ],
  [
    "Sculptor",
    287.53,
    -83.16,
    86
  ],
  [
    "Leo II",
    220.17,
    67.23,
    233
  ],
  [
    "Sextans",
    243.5,
    42.27,
    86
  ],
  [
    "Carina",
    260.11,
    -22.22,
    105
  ],
  [
    "Ursa Minor",
    104.97,
    44.8,
    76
  ],
  [
    "Draco",
    86.37,
    34.72,
    76
  ]
];
function experiment(m,points,catalog){
 const A=1e-10,G=6.67430e-11,kpc=3.0856775814913673e19;
 if(m.family!=="transition-bump"||![m.a,m.p,m.h].every(v=>Number.isFinite(v)&&v>0)||m.c<0||m.c*m.h>1)throw Error("unsupported frozen model");
 function logParts(lx){
  const u=Math.exp(m.p*(Math.log(m.a)-lx)),z=Math.exp(m.h*(lx-Math.log(m.a))),w=z/(1+z)**2;
  return {boost:Math.log1p(u)/(2*m.p)+m.c*w,slope:1-u/(2*(1+u))+m.c*m.h*w*(1-z)/(1+z)};
 }
 function forward(x){if(x===0)return 0;const p=logParts(Math.log(Math.abs(x)));return Math.sign(x)*Math.abs(x)*Math.exp(p.boost)}
 function constitutive(y){
  if(!(y>0&&Number.isFinite(y))||y<1e-16||y>1e16)throw Error("bounded positive physical acceleration");
  const ly=Math.log(y);let lo=ly-80,hi=ly+1;
  for(let i=0;i<100;i++){const mid=(lo+hi)/2;if(mid+logParts(mid).boost>ly)hi=mid;else lo=mid;}
  const lx=(lo+hi)/2,p=logParts(lx),mu=Math.exp(-p.boost),L=1/p.slope-1;
  if(Math.abs(lx+p.boost-ly)>1e-12||!(mu>0&&p.slope>0))throw Error("inverse replay");
  return {mu,L,parallelTangent:mu/p.slope,perpendicularTangent:mu,inverseMuMinusOne:Math.expm1(p.boost),axisBoost:Math.exp(p.boost),equatorialBoost:Math.exp(p.boost)*Math.sqrt(p.slope),equatorialMinusOne:Math.expm1(p.boost+.5*Math.log(p.slope)),slope:p.slope};
 }
 // Anisotropic linearized AQUAL point-source Green function, Gm=1.
 function green(x,y,z,c){const b=1+c.L,r=Math.sqrt(x*x+y*y+z*z/b),K=1/(c.mu*Math.sqrt(b));return {phi:-K/r,gradient:[K*x/r**3,K*y/r**3,K*z/(b*r**3)]}}
 // Independent numerical divergence of tensor times gradient, plus surface flux.
 let maxDivergence=0,maxFluxError=0,maxDerivativeError=0;
 const fields=[.01,.1,1,10,9.81/A].map(y=>{
  const c=constitutive(y);
  const x=y*c.mu,h=1e-5,fd=(Math.log(forward(x*Math.exp(h)))-Math.log(forward(x*Math.exp(-h))))/(2*h);
  maxDerivativeError=Math.max(maxDerivativeError,Math.abs(fd-c.slope));
  const gp=green(1,0,0,c),ga=green(0,0,1,c);
  if(Math.abs(gp.gradient[0]-c.equatorialBoost)>1e-10||Math.abs(ga.gradient[2]-c.axisBoost)>1e-10)throw Error("direction replay");
  for(const pos of [[1,2,3],[-2,1,1],[.5,-1,2]]){
   let d=0;for(let i=0;i<3;i++){const a=pos.slice(),b=pos.slice();a[i]+=h;b[i]-=h;d+=(green(...a,c).gradient[i]-green(...b,c).gradient[i])/(2*h)*(i===2?c.parallelTangent:c.perpendicularTangent)}
   maxDivergence=Math.max(maxDivergence,Math.abs(d));
  }
  // Integrate normal flux on a unit sphere using midpoint quadrature in cos(theta).
  let flux=0;const n=4096;for(let j=0;j<n;j++){const t=-1+2*(j+.5)/n,r=Math.sqrt(1-t*t),g=green(r,0,t,c).gradient;flux+=(c.mu*g[0]*r+c.parallelTangent*g[2]*t)/n}
  maxFluxError=Math.max(maxFluxError,Math.abs(flux-1));
  return {externalAcceleration:y*A,...c};
 });
 if(maxDivergence>1e-8||maxFluxError>1e-6||maxDerivativeError>1e-8)throw Error("field control failed");
 // Exact planar nonlinear solution of d(mu(E)E)/dz = density in normalized units.
 // Flux at left boundary q0; sinusoidal source epsilon*cos(z). Compare first order.
 const planar=[];
 for(const q0 of [.01,.1,1,10]){
  const y0=forward(q0),c=constitutive(y0);
  const errs=[];
  for(const ratio of [.1,.05,.025]){
   const eps=q0*ratio;let err=0,maxSignal=0,residual=0;
   for(let i=0;i<=256;i++){
    const z=2*Math.PI*i/256,flux=q0+eps*Math.sin(z),field=forward(flux),linear=y0+eps*Math.sin(z)/c.parallelTangent;
    err=Math.max(err,Math.abs(field-linear));maxSignal=Math.max(maxSignal,Math.abs(field-y0));
    const hh=1e-4;const q=z=>{const E=forward(q0+eps*Math.sin(z));return E*constitutive(E).mu};
    residual=Math.max(residual,Math.abs((q(z+hh)-q(z-hh))/(2*hh)-eps*Math.cos(z)));
   }
   if(residual>1e-8*Math.max(1,eps))throw Error("planar flux residual");
   errs.push({relativeFluxPerturbation:ratio,maxLinearizationError:err,maxSignal,relativeSignalError:err/maxSignal,maxFluxDerivativeResidual:residual});
  }
  if(!(errs[2].maxLinearizationError<errs[1].maxLinearizationError&&errs[1].maxLinearizationError<errs[0].maxLinearizationError))throw Error("linear refinement");
  planar.push({backgroundNewtonian:q0,backgroundPhysical:y0,errors:errs});
 }
 // Retrospective dwarf diagnostics, only a point-mass EFE proxy, no Jeans solver.
 if(points.length!==8||catalog.length!==8||new Set(catalog.map(x=>x[0])).size!==8)throw Error("catalog size");
 const dwarfSensitivity=[180,200,220].map(v=>{
  const rows=points.map(d=>{
   const found=catalog.find(c=>c[0]===d.id);if(!found)throw Error("missing dwarf");
   const [,l,b,D]=found,R0=8.2,rad=Math.PI/180,R=Math.sqrt(D*D+R0*R0-2*D*R0*Math.cos(l*rad)*Math.cos(b*rad));
   const ge=(v*1000)**2/(R*kpc),c=constitutive(ge/A),iso=A*forward(d.gbar/A);
   const lo=d.gbar*Math.min(c.axisBoost,c.equatorialBoost),hi=d.gbar*Math.max(c.axisBoost,c.equatorialBoost);
   return {id:d.id,galactocentricKpc:R,external:ge,observed:d.gobs,isolated:iso,linearRadialProxy:[lo,hi],maxPredictedInternalToExternal:hi/ge,observedToExternal:d.gobs/ge,eligibleProxy:hi/ge<=.1&&d.gobs/ge<=.1};
  });
  return {hostCircularSpeedKmS:v,rows,eligibleCount:rows.filter(r=>r.eligibleProxy).length};
 });
 // Illustrative 1 kg source at 1 m, weak internal field relative to Earth's field.
 const lab=constitutive(9.81/A);
 const laboratory={sourceMassKg:1,separationM:1,externalAcceleration:9.81,newtonianAcceleration:G,axisExtraAcceleration:G*lab.inverseMuMinusOne,equatorialExtraAcceleration:G*lab.equatorialMinusOne,axisToEquatorialAccelerationDifference:G*(lab.inverseMuMinusOne-lab.equatorialMinusOne),uniformFieldNotShielded:true};
 // Stable equatorial difference at very high acceleration: sqrt(slope) may round to one.
 // Recompute log slope directly using small defect before cancellation.
 const ly=Math.log(9.81/A),u=Math.exp(m.p*(Math.log(m.a)-ly)),z=Math.exp(m.h*(ly-Math.log(m.a))),w=z/(1+z)**2;
 const defect=u/(2*(1+u))-m.c*m.h*w*(1-z)/(1+z);
 const L0=Math.log1p(u)/(2*m.p)+m.c*w;
 laboratory.axisExtraAcceleration=G*Math.expm1(L0);
 laboratory.equatorialExtraAcceleration=G*Math.expm1(L0+.5*Math.log1p(-defect));
 laboratory.axisToEquatorialAccelerationDifference=G*Math.exp(L0)*(-Math.expm1(.5*Math.log1p(-defect)));
 laboratory.highFieldApproximation="evaluate small correction at x=y; relative correction error of order correction, not a certified interval";
 return {model:m,fields,controls:{maxDivergence,maxFluxError,maxDerivativeError},planar,dwarfSensitivity,laboratory,physicalSuccess:false};
}
if(process.argv.length!==4)throw Error('Usage: node omega/r20_environment.mjs omega/r19_constrained_results.json omega/r18_transfer_results.json');
console.log(JSON.stringify(experiment(JSON.parse(readFileSync(process.argv[2],'utf8')).winner,JSON.parse(readFileSync(process.argv[3],'utf8')).points,catalog),null,2));
