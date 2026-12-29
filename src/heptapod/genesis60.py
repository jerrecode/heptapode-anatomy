"""Checkout-aware V60 adapter. Keep heavy simulations in child processes."""
from pathlib import Path
import os, subprocess, sys
from heptapod.paths import checkout_root

STEPS = ('init','next','cycle','breathe','digest','circulate','actuate')
CASES = ('fed','quiet','fasted','no_exchange','no_pump','depleted','anoxia')

def register(commands):
    p=commands.add_parser('v60',help='Run V60 physiology, verification or viewer generation')
    p.add_argument('stage',choices=(*STEPS,'verify','viewer','all'))
    p.add_argument('--case',choices=CASES)
    p.add_argument('--file',type=Path,help='Checkpoint path (default outputs/v60/state60.json)')
    p.add_argument('--project',type=Path,help='Full project folder for non-editable installs')
    p.set_defaults(action=run)

def run(args):
    root=args.project.resolve() if args.project else checkout_root()
    if not root or not (root/'cycle60.py').is_file():
        raise SystemExit('Pass --project pointing to the integrated checkout')
    env=os.environ.copy()
    env.setdefault('OPENBLAS_NUM_THREADS','1')
    def execute(script,*arg):
        subprocess.run([sys.executable,str(root/script),*arg],cwd=root,env=env,check=True)
    if args.case and args.stage!='init':
        raise SystemExit('--case is valid only for init')
    if args.stage in STEPS:
        path=args.file.expanduser().resolve() if args.file else root/'outputs/v60/state60.json'
        if args.stage=='init':
            if path.exists():raise SystemExit('Checkpoint already exists. Choose a new --file or resume with next.')
            path.parent.mkdir(parents=True,exist_ok=True)
        elif not path.is_file():raise SystemExit('Initialize a checkpoint first with v60 init')
        execute('cycle60.py',args.stage,'--file',str(path),'--case',args.case or 'fed')
        return
    if args.file:raise SystemExit('--file requires a simulation stage')
    if args.stage in ('verify','all'):execute('verify60.py')
    if args.stage in ('viewer','all'):execute('viewer60.py')
