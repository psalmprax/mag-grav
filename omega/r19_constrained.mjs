// R19 constrained empirical discovery, retrospective reuse of R17/R18 samples.
import {readFileSync} from 'node:fs';
function run(mass,meta,old,dwarfs){
 const tail=s=>s.split(/^[-]{30,}\s*$/m).at(-1).trimEnd().split(/\r?\n/).filter(x=>x.trim());
 const md=new Map(tail(meta).map(l=>{const p=l.trim().split(/\s+/);return [p[0],{inc:+p[5],q:+p[17]}]}));
 const hash=s=>{let h=2166136261;for(const c of s)h=Math.imul(h^c.charCodeAt(0),16777619)>>>0;return h%10};
 const rows=tail(mass).map(l=>{const [id,D,r,v,e,gas,disk,bul]=l.trim().split(/\s+/);return {id,r:+r,v:+v,e:+e,gas:+gas,disk:+disk,bul:+bul}});
 if(rows.length!==3391||md.size!==175)throw Error("source counts");
 const conv=1e6/3.0856775814913673e19/1e-10;
 const data=rows.filter(d=>{const m=md.get(d.id);return m&&m.inc>=30&&m.q>=1&&m.q<=2&&d.r>0&&d.v>0&&d.e>=0&&d.e/d.v<=.1}).map(d=>({...d,x:conv*(d.gas*Math.abs(d.gas)+.5*d.disk*Math.abs(d.disk)+.7*d.bul*Math.abs(d.bul))/d.r,y:Math.log10(conv*d.v*d.v/d.r),split:hash(d.id)<6?'train':hash(d.id)<8?'development':'test'})).filter(d=>d.x>0);
 const sets=Object.fromEntries(['train','development','test'].map(s=>[s,data.filter(d=>d.split===s)]));
 for(const [k,v] of Object.entries(sets)){if(v.length!==old.split[k].rows||JSON.stringify([...new Set(v.map(d=>d.id))].sort())!==JSON.stringify(old.split[k].ids))throw Error("split mismatch "+k)}
 if(data.length!==2700||data.some(d=>!Number.isFinite(d.x)||!Number.isFinite(d.y)))throw Error("invalid sample");
 // Smooth log-acceleration correction, u=(a/x)^p, z=(x/a)^h.
 // c>=0, c*h<=1 ensures dlogf/dlogx in [1/4,5/4], epicyclic ratio>=1/2.
 const parts=(m,x)=>{const u=(m.a/x)**m.p,z=(x/m.a)**m.h;const w=z/(1+z)**2;return {L:Math.log1p(u)/(2*m.p)+m.c*w,d:u/(2*(1+u))-m.c*m.h*w*(1-z)/(1+z)}};
 const pred=(m,x)=>{
  if(m.family==='Newtonian')return x;
  if(m.family==='RAR')return x/(-Math.expm1(-Math.sqrt(x/m.a)));
  if(m.family==='MOND-simple')return .5*(x+Math.sqrt(x*x+4*x*m.a));
  if(m.family==='additive')return x+m.a*x**m.p;
  if(m.family==='composed')return x*Math.exp(m.q*Math.log1p((m.a/x)**m.p));
  return x*Math.exp(parts(m,x).L);
 };
 const orbit=(m)=>[["Earth",1,2.9],["Mars",1.523679,.49]].map(([planet,r,bound])=>{
  const x=1.32712440018e20/(r*149597870700)**2/1e-10;
  const {L,d}=parts(m,x);
  const precession=2*Math.PI*Math.expm1(-.5*Math.log1p(2*d))*180/Math.PI*3600*1000*100/r**1.5;
  return {planet,precession,bound,correction:Math.expm1(L),pass:Number.isFinite(precession)&&Math.abs(precession)<=bound};
 });
 const score=(m,ds)=>Math.sqrt(ds.reduce((s,d)=>s+(Math.log10(pred(m,d.x))-d.y)**2,0)/ds.length);
 const grid=Array.from({length:61},(_,i)=>10**(-1.5+i*.05));
 const defs=[];for(const a of grid)for(const p of [1,1.25,1.5,2,2.5,3,4]){
   defs.push({family:"transition",a,p,h:2,c:0});
   for(const h of [1,1.5,2,3,4])for(const c of [.0625,.125,.25,.5])if(c*h<=1)defs.push({family:"transition-bump",a,p,h,c});
 }
 const admitted=defs.filter(m=>orbit(m).every(d=>d.pass));
 const rejected=defs.length-admitted.length;
 const best={};for(const m of admitted){const loss=score(m,sets.train);if(!best[m.family]||loss<best[m.family].train)best[m.family]={...m,train:loss}}
 const candidates=Object.values(best).map(m=>({...m,development:score(m,sets.development)}));
 const winner=candidates.slice().sort((a,b)=>a.development-b.development)[0];
 if(!winner)throw Error("no candidate");
 const controls=old.metrics.map(({family,a,p,q})=>Object.fromEntries(Object.entries({family,a,p,q}).filter(([,v])=>v!==undefined)));
 const all=controls.concat(candidates);
 const perGalaxy=m=>{const map=new Map();for(const d of sets.test){const e=(Math.log10(pred(m,d.x))-d.y)**2;if(!map.has(d.id))map.set(d.id,[]);map.get(d.id).push(e)}return [...map.entries()].sort((a,b)=>a[0].localeCompare(b[0])).map(([id,a])=>({id,n:a.length,mse:a.reduce((p,q)=>p+q,0)/a.length}))};
 const metrics=all.map(m=>({...m,train:score(m,sets.train),development:score(m,sets.development),test:score(m,sets.test),testGalaxyBalanced:Math.sqrt(perGalaxy(m).reduce((s,d)=>s+d.mse,0)/perGalaxy(m).length)}));
 const transfer=[1,2,3].map(ml=>({massToLight:ml,scores:all.map(m=>({family:m.family,rmse:Math.sqrt(dwarfs.points.reduce((s,d)=>s+Math.log10(1e-10*pred(m,d.gbar*ml/2/1e-10)/d.gobs)**2,0)/dwarfs.points.length)}))}));
 // Paired galaxy-cluster bootstrap, retrospective/descriptive, not confirmatory.
 const wg=perGalaxy(winner),rg=perGalaxy(controls.find(m=>m.family==="RAR"));
 if(wg.some((d,i)=>d.id!==rg[i].id))throw Error("bootstrap alignment");
 let seed=230917;const rng=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed/2**32};
 const draws=[];for(let b=0;b<2000;b++){let w=0,r=0;for(let i=0;i<wg.length;i++){let j=Math.floor(rng()*wg.length);w+=wg[j].mse;r+=rg[j].mse}draws.push(Math.sqrt(w/wg.length)-Math.sqrt(r/rg.length))}
 draws.sort((a,b)=>a-b);
 // Independently finite-difference analytic derivatives, asymptotic checks.
 let maxDerivativeError=0;
 for(const m of candidates){
  for(const x of [.001,.01,.1,1,10,100,1000]){const h=1e-5,fd=(Math.log(pred(m,x*Math.exp(h)))-Math.log(pred(m,x*Math.exp(-h))))/(2*h);maxDerivativeError=Math.max(maxDerivativeError,Math.abs(fd-(1-parts(m,x).d)))}
  if(Math.abs(pred(m,1e-14)/Math.sqrt(m.a*1e-14)-1)>1e-5||Math.abs(pred(m,1e14)/1e14-1)>1e-5)throw Error("asymptotic replay");
 }
 if(maxDerivativeError>1e-8)throw Error("slope replay");
 // Normalized conservative two-body control. G=A=1; F=-mu f(M/r²) rhat.
 // Compute work potential by independent composite Simpson quadrature, integrate
 // relative orbit by RK4. This verifies the assumed central model, not general gravity.
 const M=3,mu=2/3;
 const acc=(x,y)=>{const r=Math.hypot(x,y),g=pred(winner,M/r**2);return [-g*x/r,-g*y/r]};
 const potential=r=>{const n=256,step=(r-1)/n;let sum=0;for(let i=0;i<=n;i++)sum+=(i===0||i===n?1:i%2?4:2)*mu*pred(winner,M/(1+i*step)**2);return step*sum/3};
 const energy=y=>mu*(y[2]**2+y[3]**2)/2+potential(Math.hypot(y[0],y[1]));
 const rhs=y=>[y[2],y[3],...acc(y[0],y[1])];
 let y=[1,0,0,.8*Math.sqrt(pred(winner,M))],e0=energy(y),j0=mu*(y[0]*y[3]-y[1]*y[2]),de=0,dj=0;const dt=.001,steps=4000;
 const plus=(a,b,h)=>a.map((v,i)=>v+h*b[i]);
 for(let i=0;i<steps;i++){const a=rhs(y),b=rhs(plus(y,a,dt/2)),c=rhs(plus(y,b,dt/2)),d=rhs(plus(y,c,dt));y=y.map((v,j)=>v+dt*(a[j]+2*b[j]+2*c[j]+d[j])/6);if(i%20===0||i===steps-1){de=Math.max(de,Math.abs(energy(y)-e0));dj=Math.max(dj,Math.abs(mu*(y[0]*y[3]-y[1]*y[2])-j0))}}
 if(de>1e-7||dj>1e-8)throw Error("conservative orbit replay failed");
 const xEarth=9.81/1e-10;
 return {rawRows:rows.length,filteredRows:data.length,split:Object.fromEntries(Object.entries(sets).map(([k,v])=>[k,{rows:v.length,galaxies:new Set(v.map(d=>d.id)).size}])),generated:defs.length,admitted:admitted.length,rejected,winner,metrics,transfer,orbit:candidates.map(m=>({family:m.family,screen:orbit(m)})),bootstrap:{draws:2000,metric:"galaxy-balanced RMSE winner minus RAR",percentile95:[draws[50],draws[1949]]},maxDerivativeError,conservation:{steps,dt,energyAbsoluteDrift:de,angularMomentumAbsoluteDrift:dj},earthExtraInward:9.81*Math.expm1(parts(winner,xEarth).L),predictions:[.001,.01,.1,1,10,100].map(x=>({gbar:x*1e-10,generated:pred(winner,x)*1e-10,rar:pred(controls[1],x)*1e-10})),physicalSuccess:false};
}
if(process.argv.length!==6)throw Error('Usage: node omega/r19_constrained.mjs MassModels_Lelli2016c.mrt SPARC_Lelli2016c.mrt omega/sparc_results.json omega/r18_transfer_results.json');
console.log(JSON.stringify(run(readFileSync(process.argv[2],'utf8'),readFileSync(process.argv[3],'utf8'),JSON.parse(readFileSync(process.argv[4],'utf8')),JSON.parse(readFileSync(process.argv[5],'utf8'))),null,2));
