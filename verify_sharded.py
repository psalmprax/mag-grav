"""Isolate each regression module in a fresh process, with explicit timeout status."""
import argparse, json, os, pathlib, re, subprocess, sys, time

def main():
    p=argparse.ArgumentParser();p.add_argument('--timeout',type=float,default=120);p.add_argument('--modules',nargs='*');p.add_argument('--output',default='sharded_verification');a=p.parse_args()
    if not 0<a.timeout<=3600:p.error('invalid timeout')
    root=pathlib.Path(__file__).resolve().parent
    valid={x.stem for x in root.glob('r[0-9][0-9]_*.py')}
    modules=a.modules or sorted(valid)
    if len(set(modules))!=len(modules) or not set(modules)<=valid:p.error('unknown or duplicate module')
    out=pathlib.Path(a.output);out.mkdir(parents=True,exist_ok=True);records=[]
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    for module in modules:
        start=time.monotonic();count=0
        try:
            r=subprocess.run([sys.executable,'-m','unittest','-v',module],cwd=root,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=a.timeout,text=True)
            log=r.stdout;match=re.search(r'^Ran (\d+) tests? in ',log,re.M);count=int(match.group(1)) if match else 0
            status='passed' if r.returncode==0 and count and re.search(r'^OK$',log,re.M) else 'failed'
        except subprocess.TimeoutExpired as e:
            log=(e.stdout or b'');log=log.decode(errors='replace') if isinstance(log,bytes) else log;status='timeout'
        (out/(module+'.txt')).write_text(log,encoding='utf-8');records.append(dict(module=module,status=status,tests=count,seconds=time.monotonic()-start));print(records[-1],flush=True)
        (out/'summary.json').write_text(json.dumps(records,indent=2),encoding='utf-8')
    return int(any(r['status']!='passed' for r in records))
if __name__=='__main__':sys.exit(main())
