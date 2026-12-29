import json,subprocess,sys,tempfile,unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
class V60Tests(unittest.TestCase):
    def test_restart(self):
        with tempfile.TemporaryDirectory() as d:
            def call(stage,ok=True):
                r=subprocess.run([sys.executable,str(ROOT/'run60.py'),stage,'--file','s.json'],cwd=d,capture_output=True)
                self.assertEqual(r.returncode==0,ok,r.stderr)
            p=Path(d)/'s.json'
            call('init')
            original=p.read_bytes()
            call('init',False)
            call('digest',False)
            self.assertEqual(p.read_bytes(),original)
            for name in ('breathe','digest','circulate','actuate','cycle'):call(name)
            self.assertEqual(json.loads(p.read_bytes())['i'],2)
