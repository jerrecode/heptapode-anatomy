"""Integrated sequential runner; each stage releases its working set."""
import argparse, subprocess, sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent / 'versions' / 'v50'
STAGES={'atlas':['organs47.py'],'audit':['pack47.py','whole47.py','verify47.py','backlog47.py'],'organs':['physiology47.py','voice47.py'],'physiology':['physiology48.py','physiology49.py'],'view':['viewer47.py','export47.py','viewer50.py'],'prior':['verify46.py','verify45.py']}
def main():
 p=argparse.ArgumentParser();p.add_argument('stage',nargs='?',default='all',choices=[*STAGES,'all','refresh']);p.add_argument('--node',action='store_true');a=p.parse_args()
 stages=list(STAGES) if a.stage=='all' else ['physiology','view'] if a.stage=='refresh' else [a.stage]
 for stage in stages:
  for script in STAGES[stage]:
   print('==>',script,flush=True);subprocess.run([sys.executable,script],cwd=ROOT,check=True)
  if stage=='view' and a.node:
   for script in ['test_viewer47.mjs','test_viewer50.mjs']:subprocess.run(['node',script],cwd=ROOT,check=True)
if __name__=='__main__':main()
