import concurrent.futures, subprocess, pathlib, os, sys, json, time, re
root=pathlib.Path(sys.argv[1]).resolve(); out=pathlib.Path(sys.argv[2]).resolve();out.mkdir(exist_ok=True,parents=True)
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONPATH=str(root),PYTHONDONTWRITEBYTECODE='1')
def run(p):
 d=out/p.stem;d.mkdir(exist_ok=True); t=time.monotonic(); logfile=d/'stdout.txt'; cmd=[sys.executable,'-c',"import runpy,resource,sys; p=sys.argv.pop(1);sys.argv[0]=p;\ntry:runpy.run_path(p,run_name='__main__')\nfinally:print('AUDIT_RSS_KIB='+str(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))",str(p)]
 if p.stem in ('engine','base'): cmd+=['--resolution','96','--output','section.png']
 try:
  with logfile.open('w') as f:r=subprocess.run(cmd,cwd=d,env=env,stdout=f,stderr=subprocess.STDOUT,timeout=90)
  s=logfile.read_text();m=re.findall(r'AUDIT_RSS_KIB=(\d+)',s);row=dict(module=p.stem,status='pass' if r.returncode==0 else 'fail',code=r.returncode,seconds=round(time.monotonic()-t,3),peak_MiB=round(int(m[-1])/1024,3) if m else None,tail=s[-600:] if r.returncode else '')
 except subprocess.TimeoutExpired:row=dict(module=p.stem,status='timeout',seconds=round(time.monotonic()-t,3),peak_MiB=None)
 print(row,flush=True);return row
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool: rows=list(pool.map(run,sorted(p for p in root.glob('*.py') if not p.stem.endswith('43'))))
(out/'results.json').write_text(json.dumps(rows,indent=2))
