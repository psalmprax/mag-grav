// R17 exploratory SPARC benchmark. Run with Node and two original MRT tables.
import {readFileSync} from 'node:fs';
function experiment(mass,meta){
 const tail=s=>s.split(/^[-]{30,}\s*$/m).at(-1).trimEnd().split(/\r?\n/).filter(x=>x.trim());
 const md=new Map(tail(meta).map(l=>{const p=l.trim().split(/\s+/);return [p[0],{inc:+p[5],q:+p[17]}]}));
 const hash=s=>{let h=2166136261;for(const c of s){h=Math.imul(h^c.charCodeAt(0),16777619)>>>0;}return h%10};
 const rows=tail(mass).map(l=>{const [id,D,r,v,e,gas,disk,bul]=l.trim().split(/\s+/);return {id,r:+r,v:+v,e:+e,gas:+gas,disk:+disk,bul:+bul}}); 
 if(rows.length!==3391||md.size!==175)throw Error(`unexpected source counts ${rows.length} ${md.size}`);
 const conv=1e6/3.0856775814913673e19/1e-10;
 const data=rows.filter(d=>{const m=md.get(d.id);return m&&m.inc>=30&&m.q<=2&&m.q>=1&&d.r>0&&d.v>0&&d.e>=0&&d.e/d.v<=.1}).map(d=>({...d,x:conv*(d.gas*Math.abs(d.gas)+.5*d.disk*Math.abs(d.disk)+.7*d.bul*Math.abs(d.bul))/d.r,y:Math.log10(conv*d.v*d.v/d.r),split:hash(d.id)<6?'train':hash(d.id)<8?'development':'test'})).filter(d=>d.x>0);
 if(data.length<2000||new Set(data.map(d=>d.id)).size<100)throw Error('invalid filtered sample');
 const sets=Object.fromEntries(['train','development','test'].map(s=>[s,data.filter(d=>d.split===s)]));
 if(Object.values(sets).some(v=>v.length<100||new Set(v.map(d=>d.id)).size<10))throw Error('empty or undersized split');
 function pred(m,x){
  if(m.family==='Newtonian')return x;
  if(m.family==='RAR')return x/(-Math.expm1(-Math.sqrt(x/m.a)));
  if(m.family==='MOND-simple')return .5*(x+Math.sqrt(x*x+4*x*m.a));
  if(m.family==='additive')return x+m.a*x**m.p;
  if(m.family==='composed')return x*(1+(m.a/x)**m.p)**m.q;
  throw Error('unknown family');
 }
 const score=(m,ds)=>Math.sqrt(ds.reduce((s,d)=>s+(Math.log10(pred(m,d.x))-d.y)**2,0)/ds.length);
 const grid=Array.from({length:61},(_,i)=>10**(-1.5+i*.05));
 const exps=[.25,.375,.5,.625,.75,1,1.25,1.5];
 const defs=[{family:'Newtonian'}];
 for(const a of grid){defs.push({family:'RAR',a},{family:'MOND-simple',a});for(const p of exps){defs.push({family:'additive',a,p});for(const q of exps)if(p*q<1)defs.push({family:'composed',a,p,q});}}
 // No test observations passed to training or model selection.
 const best={};for(const m of defs){const loss=score(m,sets.train);if(!best[m.family]||loss<best[m.family].train)best[m.family]={...m,train:loss}}
 const candidates=Object.values(best).map(m=>({...m,development:score(m,sets.development)}));
 const winner=candidates.filter(m=>['composed','additive'].includes(m.family)).sort((a,b)=>a.development-b.development)[0];
 const metrics=candidates.map(m=>({...m,test:score(m,sets.test)}));
 const perGalaxy=m=>{const map=new Map();for(const d of sets.test){const e=(Math.log10(pred(m,d.x))-d.y)**2;if(!map.has(d.id))map.set(d.id,[]);map.get(d.id).push(e)}return Math.sqrt([...map.values()].reduce((s,a)=>s+a.reduce((p,q)=>p+q,0)/a.length,0)/map.size)};
 const tests=metrics.map(m=>({...m,testGalaxyBalanced:perGalaxy(m)}));
 const predictions=[.01,.1,1,10,100].map(x=>({gbar:x*1e-10,generated:pred(winner,x)*1e-10,rar:pred(best.RAR,x)*1e-10}));
 return {rawRows:rows.length,rawGalaxies:md.size,filteredRows:data.length,filteredGalaxies:new Set(data.map(d=>d.id)).size,split:Object.fromEntries(Object.entries(sets).map(([k,v])=>[k,{rows:v.length,galaxies:new Set(v.map(d=>d.id)).size,ids:[...new Set(v.map(d=>d.id))].sort()}])),candidates:defs.length,metrics:tests,winner,predictions};
}
if(process.argv.length!==4)throw Error('Usage: node omega/sparc_benchmark.mjs MassModels_Lelli2016c.mrt SPARC_Lelli2016c.mrt');
console.log(JSON.stringify(experiment(readFileSync(process.argv[2],'utf8'),readFileSync(process.argv[3],'utf8')),null,2));
