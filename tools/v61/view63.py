"""Add the validated local section to an existing V61 build."""
from pathlib import Path
import base64,json
import numpy as np

def encode(vol):
    flat=vol.ravel()
    changes=np.flatnonzero(flat[1:]!=flat[:-1])+1
    stops=np.union1d(np.arange(0,len(flat),65535),changes)
    sizes=np.diff(np.r_[stops,len(flat)])
    rows=np.column_stack([sizes%256,sizes//256,flat[stops]]).astype('u1')
    decoded=np.repeat(rows[:,2],rows[:,0].astype(int)+256*rows[:,1].astype(int))
    if not np.array_equal(decoded,flat):
        raise ValueError('volume roundtrip')
    return base64.b64encode(rows.tobytes()).decode()

if __name__=='__main__':
    folder=Path('outputs/v63')
    report=json.loads((folder/'pelvis.json').read_text())
    with np.load(folder/'pelvis.npz') as data:
        encoded=encode(data['labels'])
    panel=Path(__file__).with_name('pelvis63.html').read_text()
    panel=panel.replace('RLE63',encoded).replace('PORTS63',json.dumps(report['grids'][-1]['ports']))
    s=Path('Heptapod-V61.html').read_text()
    marker='<button id="pulse61"'
    assert s.count(marker)==1
    s=s.replace(marker,'<button id="open63">Pelvic junction</button>'+marker)
    Path('Genesis-V63-Pelvis.html').write_text(s.replace('</body>',panel+'</body>') if '</body>' in s else s+panel)
