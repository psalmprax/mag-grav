// R18 fixed-model transfer and conditional universal-central-force checks.
import {readFileSync} from 'node:fs';
const data=[
  [
    "Fornax",
    20,
    6,
    710,
    70,
    11.8,
    0.2
  ],
  [
    "Leo I",
    5.6,
    1.5,
    250,
    26,
    8.8,
    0.5
  ],
  [
    "Sculptor",
    2.3,
    1.1,
    282,
    42,
    9.2,
    0.2
  ],
  [
    "Leo II",
    0.75,
    0.21,
    176,
    42,
    6.6,
    0.7
  ],
  [
    "Sextans",
    0.44,
    0.2,
    694,
    43,
    7.9,
    0.4
  ],
  [
    "Carina",
    0.37,
    0.17,
    254,
    40,
    6.7,
    0.3
  ],
  [
    "Ursa Minor",
    0.27,
    0.13,
    180,
    27,
    9.5,
    1.2
  ],
  [
    "Draco",
    0.27,
    0.05,
    220,
    16,
    9.1,
    1.2
  ]
];
const models=[
  {
    "family": "Newtonian"
  },
  {
    "family": "RAR",
    "a": 1.1220184543019636
  },
  {
    "family": "MOND-simple",
    "a": 1.1220184543019636
  },
  {
    "family": "additive",
    "a": 0.6309573444801934,
    "p": 0.375
  },
  {
    "family": "composed",
    "a": 3.981071705534973,
    "p": 1.5,
    "q": 0.25
  }
];
function evaluate(data,models,ids){
 const G=6.67430e-11,Ms=1.98847e30,pc=3.0856775814913673e16,A=1e-10,GM=1.32712440018e20,AU=149597870700;
 const norm=s=>s.toLowerCase().replace(/[^a-z0-9]/g,'');
 if(data.length!==8||new Set(data.map(d=>norm(d[0]))).size!==8||ids.length!==175||data.some(d=>ids.map(norm).includes(norm(d[0]))))throw Error("sample overlap or malformed sample");
 const predict=(m,x)=>{
  switch(m.family){
  case "Newtonian":return x;
  case "RAR":return x/(-Math.expm1(-Math.sqrt(x/m.a)));
  case "MOND-simple":return x+2*m.a/(1+Math.sqrt(1+4*m.a/x));
  case "additive":return x+m.a*x**m.p;
  case "composed":return x*Math.exp(m.q*Math.log1p((m.a/x)**m.p));
  default:throw Error("unknown frozen model");
  }
 };
 function measured(row,ml){
  const [id,L,dL,R,dR,s,ds]=row,r=4/3*R*pc;
  return {id,gbar:G*Ms*L*1e6*ml/(2*r*r),gobs:3*(s*1000)**2/r};
 }
 function scores(ml){
  const points=data.map(d=>measured(d,ml));
  return models.map(m=>{
   const residuals=points.map(d=>Math.log10(A*predict(m,d.gbar/A)/d.gobs));
   const rms=a=>Math.sqrt(a.reduce((s,v)=>s+v*v,0)/a.length);
   const loo=residuals.map((_,i)=>rms(residuals.filter((_,j)=>i!==j)));
   return {family:m.family,rmse:rms(residuals),meanBias:residuals.reduce((s,v)=>s+v,0)/residuals.length,leaveOneOutRmse:[Math.min(...loo),Math.max(...loo)],residuals};
  });
 }
 // Exact local circular epicyclic expression under the *assumed universal central force*.
 function slopeDefect(m,x){
  switch(m.family){
  case "Newtonian":return 0;
  case "additive":{const t=m.a*x**(m.p-1);return (1-m.p)*t/(1+t);}
  case "composed":{const t=(m.a/x)**m.p;return m.p*m.q*t/(1+t);}
  case "RAR":{const t=Math.sqrt(x/m.a);return t>700?0:t/(2*Math.expm1(t));}
  case "MOND-simple":{const t=Math.sqrt(1+4*m.a/x);return 2*m.a/x/(t*(1+t));}
  default:throw Error("unknown model");
  }
 }
 function fractional(m,x){
  switch(m.family){
  case "Newtonian":return 0;
  case "additive":return m.a*x**(m.p-1);
  case "composed":return Math.expm1(m.q*Math.log1p((m.a/x)**m.p));
  case "RAR":{const t=Math.exp(-Math.sqrt(x/m.a));return t/(1-t);}
  case "MOND-simple":return 2*m.a/x/(1+Math.sqrt(1+4*m.a/x));
  }
 }
 const orbit=[["Earth",1,-.2,.9],["Mars",1.523679,-.04,.15]].map(([planet,a,observed,quotedError])=>{
  const r=a*AU,x=GM/r**2/A,periodYears=a**1.5;
  return {planet,baryonicAcceleration:x*A,ephemerisResidualMasCentury:observed,quotedErrorMasCentury:quotedError,illustrativeEnvelope:Math.abs(observed)+3*quotedError,models:models.map(m=>{
   const d=slopeDefect(m,x),delta=2*Math.PI*Math.expm1(-.5*Math.log1p(2*d));
   const mas=delta*(180/Math.PI)*3600*1000*100/periodYears;
   return {family:m.family,fractionalCorrection:fractional(m,x),anomalousPrecessionMasCentury:mas,exceedsIllustrativeEnvelope:Math.abs(mas)>Math.abs(observed)+3*quotedError};
  })};
 });
 const earth=models.map(m=>({family:m.family,extraInwardAcceleration:9.81*fractional(m,9.81/A)}));
 const asymptotes=models.map(m=>({family:m.family,lowAccelerationExponent:m.family==="additive"?m.p:m.family==="composed"?1-m.p*m.q:m.family==="Newtonian"?1:.5})).map(d=>({...d,isolatedFiniteMassCircularSpeedRadiusExponent:.5-d.lowAccelerationExponent}));
 const points=data.map(row=>{const d=measured(row,2);return {...d,predictions:Object.fromEntries(models.map(m=>[m.family,A*predict(m,d.gbar/A)]))};});
 const sensitivity=[1,2,3].map(ml=>({massToLight:ml,scores:scores(ml)}));
 if(sensitivity.some(d=>d.scores.some(s=>!Number.isFinite(s.rmse)))||orbit.some(d=>d.models.some(m=>!Number.isFinite(m.anomalousPrecessionMasCentury))))throw Error("nonfinite outcome");
 // Independent algebraic control: numerical central derivative at modest x.
 for(const m of models)for(const x of [.01,1,100]){
   const h=1e-5,fd=(Math.log(predict(m,x*Math.exp(h)))-Math.log(predict(m,x*Math.exp(-h))))/(2*h);
   if(Math.abs(fd-(1-slopeDefect(m,x)))>1e-8)throw Error("slope replay mismatch");
 }
 return {sampleSize:data.length,models,points,sensitivity,orbit,earth,asymptotes,physicalSuccess:false};
}
if(process.argv.length!==3)throw Error('Usage: node omega/r18_transfer.mjs SPARC_Lelli2016c.mrt');
const ids=readFileSync(process.argv[2],'utf8').split(/^[-]{30,}\s*$/m).at(-1).trim().split(/\r?\n/).map(x=>x.trim().split(/\s+/)[0]);
console.log(JSON.stringify(evaluate(data,models,ids),null,2));
