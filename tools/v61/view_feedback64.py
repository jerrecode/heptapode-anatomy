"""Generate the comparison viewer after feedback64.py."""
from pathlib import Path
import json

s=Path('Genesis-V64-Reaction.html').read_text()
i=s.index('window.pinched64=')+len('window.pinched64=')
base,n=json.JSONDecoder().raw_decode(s[i:])
data=json.loads(Path('feedback64.json').read_text())
for (rows,mean,control),(old,ref,_) in zip(data,base,strict=True):
    assert abs(control-ref)<1e-8
    for row,r in zip(rows,old,strict=True):
        assert row[4]==r[3]
        r[4]=row[3]
s=s[:i]+json.dumps(data,separators=(',',':'))+s[i+n:]
i=s.index('<label>Effective stiffness')
j=s.index('<div id="measure"',i)
s=s[:i]+"""<label>Section replay <select id="mode64"><option>Feedback</option><option>Baseline</option></select></label>
<p>Contact force opposes compression over an assumed 400 mm² footprint. Both runs use 0.02 kPa/mm. The 3D pinch view follows feedback.</p>"""+s[j:]
s=s.replace('const seriesPinch=', 'let seriesPinch=')
s=s.replace('const gain=Number(el(\'spring64\').value);','const gain=1;')
s=s.replace("el('spring64').onchange=paint;", """const original="""+json.dumps(base,separators=(',',':'))+""";
el('mode64').onchange=()=>{
 seriesPinch=el('mode64').selectedIndex?original:window.pinched64;
 update()
};""")
s=s.replace('(pinched / oval)',"""('+ (el('mode64').selectedIndex?'baseline / feedback':'feedback / baseline') +')""")
s=s.replace('Wall contact and reopening','Wall contact · flow feedback')
s=s.replace("mean.toFixed(2)+' / '+control.toFixed(2)", """mean.toFixed(3)+' / '+control.toFixed(3)
 + ' · Feedback change over 10 beats (sampled) '+window.pinched64[el('peak').selectedIndex][0].reduce((sum,row)=>sum+(row[3]-row[4])/1000,0).toFixed(3)+' mL/s'""")
assert 'spring64'  not in s
Path('Genesis-V64-Feedback.html').write_text(s)
