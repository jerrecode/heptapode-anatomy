"""Small stage-selective runner: no simultaneous high-resolution simulations."""
import json,argparse
from pathlib import Path

def main():
    p=argparse.ArgumentParser()
    p.add_argument('stage',choices=['support','ink','locomotion','geometry'])
    p.add_argument('--input',type=Path,help='support-stage JSON for ink stage')
    p.add_argument('--output',type=Path,default=Path('stage_output.json'))
    p.add_argument('--model-dir',type=Path,default=Path('models43'))
    args=p.parse_args()
    import numpy as np
    if args.stage=='geometry':
        from export43 import main as export
        export(args.model_dir);return
    if args.stage=='locomotion':
        import coupled
        from chain import skeleton
        q,trace=coupled.run(a=np.linspace(.15,.55,7),b=.3,external=0)
        data=dict(stage=args.stage,angles_rad=q.tolist(),joint_positions_m=skeleton(q).tolist(),samples=len(trace),fixed_body=True)
    else:
        import foot43 as f
        if args.stage=='support':
            loads,res=f.static_loads();data=dict(stage=args.stage,loads_N=loads.tolist(),max_equilibrium_residual=float(max(abs(res))))
        else:
            loads=np.asarray(json.loads(args.input.read_text())['loads_N']) if args.input else f.static_loads()[0]
            data=dict(stage=args.stage,**f.ink(loads,np.ones(7)))
    args.output.write_text(json.dumps(data,indent=2));print(args.output)
if __name__=='__main__':main()
