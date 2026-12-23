"""Run V47 stages in independent processes to release each working set."""
import subprocess,sys,argparse,os
from pathlib import Path
STAGES={
 'atlas':['organs47.py'],
 'audit':['pack47.py','whole47.py','verify47.py','backlog47.py'],
 'organs':['physiology47.py','voice47.py'],
 'view':['viewer47.py','export47.py'],
 'prior':['verify46.py','verify45.py'],
}
def main():
 p=argparse.ArgumentParser();p.add_argument('stage',choices=[*STAGES,'all']);p.add_argument('--node',action='store_true',help='Also execute optional Node viewer check');a=p.parse_args()
 root=Path(__file__).resolve().parent;env=os.environ.copy();env.setdefault('OPENBLAS_NUM_THREADS','1')
 stages=('atlas','audit','organs','view','prior') if a.stage=='all' else (a.stage,)
 for stage in stages:
  for script in STAGES[stage]:
   print('==>',script,flush=True);subprocess.run([sys.executable,script],cwd=root,env=env,check=True)
  if stage=='view' and a.node:subprocess.run(['node','test_viewer47.mjs'],cwd=root,check=True)
if __name__=='__main__':main()
