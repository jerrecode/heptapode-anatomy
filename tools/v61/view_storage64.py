"""Compare storage and delayed reopening against Feedback."""
import json
from pathlib import Path
s=Path('Genesis-V64-Feedback.html').read_text()
data=json.loads(Path('storage64.json').read_text())
def extract(key):
    i=s.index(key)+len(key)
    value,n=json.JSONDecoder().raw_decode(s[i:])
    return value,i,i+n
base,i,j=extract('window.pinched64=')
_,k,l=extract('const original=')
for new,old in zip(data,base,strict=True):
    new[2]=old[1]
    old[2]=new[1]
    for a,b in zip(new[0],old[0],strict=True):
        assert a[0]==b[0]
        a[4],b[4]=b[3],a[3]
def encode(a):
    return json.dumps(a,separators=(',',':'))
assert j<k
s=s[:i]+encode(data)+s[j:k]+encode(base)+s[l:]
for a,b in [('Wall contact · flow feedback','Vein storage and recovery'),('Feedback change','Storage model change'),('>Feedback<','>Storage<'),('>Baseline<','>Prior feedback<'),('feedback / baseline','storage / prior'),('baseline / feedback','prior / storage'),('The 3D pinch view follows feedback.','3D pinch follows storage. The throat shares branch pressure. Reopening time constant doubles to 180 ms.'),("const gain=1;","const gain=1;"),("'Force per wall '","(trace[i].length>8?'Throat '+trace[i][8].toFixed(2)+' mL · ':'')+'Force per wall '")]:
    assert a in s,a
    s=s.replace(a,b)
Path('Genesis-V64-Storage.html').write_text(s)
