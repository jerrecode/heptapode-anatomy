"""Compare independent pressures against shared storage."""
import json
from pathlib import Path
s=Path('Genesis-V64-Storage.html').read_text()
data=json.loads(Path('segments64.json').read_text())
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
for a,b in [('Vein storage and recovery','Three pressure zones'),('Storage model change','Segment model change'),('>Storage<','>Segmented<'),('>Prior feedback<','>Shared pressure<'),('storage / prior','segments / shared'),('prior / storage','shared / segments'),('3D pinch follows storage. The throat shares branch pressure. Reopening time constant doubles to 180 ms.','3D pinch follows the segmented model. Read from upstream through the throat to downstream. Negative flow indicates reversal.'),("'Force per wall '","""(trace[i].length===14?'Pressure (kPa) '+trace[i].slice(9,12).map(v=>v.toFixed(3)).join(' → ')+' · Throat in / out (mL/s) '+trace[i].slice(12).map(v=>v.toFixed(2)).join(' / ')+' · ':'')+'Force per wall '""")]:
    assert a in s,a
    s=s.replace(a,b)
Path('Genesis-V64-Segments.html').write_text(s)
