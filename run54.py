"""Run V54 using the preserved V50 dependencies, without modifying V50."""
import os,sys,runpy
from pathlib import Path
root=Path(__file__).resolve().parent
base=root/"versions"/"v50"
stage=root/"versions"/"v54"/"reintegrate54.py"
if not base.is_dir() or not stage.is_file():
    raise SystemExit("Missing V50 baseline or V54 source")
os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
sys.path.insert(0,str(base))
os.chdir(base)
runpy.run_path(str(stage),run_name="__main__")
