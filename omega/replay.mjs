// Rebuild the dependency chain in a temporary directory, never overwrite evidence.
import {mkdtempSync, rmSync, writeFileSync, readFileSync} from 'node:fs';
import {tmpdir} from 'node:os';
import {join, resolve} from 'node:path';
import {fileURLToPath} from 'node:url';
import {execFileSync} from 'node:child_process';
import {createHash} from 'node:crypto';
import assert from 'node:assert/strict';
const here = fileURLToPath(new URL('.', import.meta.url));
const dir = mkdtempSync(join(tmpdir(), 'omega-'));
const paths = new Map();
const raw = process.argv.slice(2).map(p => resolve(p));
const steps = [
  ['sparc_benchmark'], ['r18_transfer'], ['r19_constrained',17,18],
  ['r20_environment',19,18], ['r21_material'], ['r22_coupled'], ['r23_action'],
  ['r24_spectral'], ['r25_material_spectrum',24], ['r26_spin_beat',25],
  ['r27_low_loss',26], ['r28_dark_mode'], ['r29_accelerated',28],
  ['r30_finite_pump',26], ['r31_cascade',30], ['r31_seed_budget',31],
  ['r32_adaptive_network','seed']
];
try {
  assert.ok(raw.length===0 || raw.length===2, 'expected mass and catalog MRT files together');
  const blobs = ['3f0ea8e3577ec9e0226e4f6a65f1019d45f1aec6','8cdfb503c58bf5f4fc6321e976f7caec6e353bf3'];
  raw.forEach((p,i)=>{
    const data = readFileSync(p);
    const hash = createHash('sha1').update('blob '+data.length+'\0').update(data).digest('hex');
    assert.equal(hash,blobs[i],'R17 mirror input mismatch');
  });
  for (const [i,[name,...deps]] of steps.entries()) {
    const file = (i===0 ? 'sparc' : name) + '_results.json';
    const expected = join(here,file);
    const out = join(dir,file);
    paths.set(name==='r31_seed_budget' ? 'seed' : Number(name.slice(1,3)) || 17, out);
    if (!raw.length && i<3) {
      const data = readFileSync(expected);
      JSON.parse(data);
      writeFileSync(out,data);
      console.log(name, 'cached input only');
      continue;
    }
    const args = i===1 ? raw.slice(1) : i<3 ? raw : [];
    const result = execFileSync(process.execPath,[join(here,name+'.mjs'),...args,
        ...deps.map(d=>paths.get(d))],{maxBuffer: 8*1024*1024});
    console.log('Checking',name);
    execFileSync(process.execPath,[join(here,'r32_verify_receipt.mjs'),expected],{input:result});
    writeFileSync(out,result);
  }
  console.log('All regenerated receipts match');
} finally { rmSync(dir,{recursive:true,force:true}); }
