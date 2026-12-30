from pathlib import Path
s=Path('Genesis-V64-Contact.html').read_text()
def sub(a,b):
    global s
    assert s.count(a)==1,a
    s=s.replace(a,b)
sub('uniform float oval64;', 'uniform float indent64;uniform float oval64;')
sub(' q+=u*dot(rel,u)', ''' float dx=dot(d,u)/.01538;
 float pinch=min(1.,pow(oval64/.35,3.)*exp(-4.*dx*dx)*w);
 pinch*=.8;
 float shift=dot(rel,v)/stretch*pinch*(id==2945u?.72:id==3025u?.86:1.);
 q-=v*shift*indent64;
 q+=u*dot(rel,u)''')
sub('pressure64(sec61);','pressure64(sec61);gl.uniform1f(gl.getUniformLocation(pr,"indent64"),window.pinching64?1:0);')
sub('const seriesPinch=', 'const seriesPinch=window.pinched64=')
sub('<button id="pinchBtn">','<button id="pinch3">3D pinch</button><button id="pinchBtn">')
sub('<div style="font-size:13px;margin:6px 0">','<div id="stressPanel64" style="font-size:13px;margin:6px 0">')
sub('function radialDraw(){', '''function radialDraw(){
 const j=$('forceLoad').selectedIndex,i=+$('stepLoad').value;
 const contact=window.pinching64;
 $('stressPanel64').hidden=contact;
 if(contact){
 const [p,r,eta,q,b]=window.pinched64[j][0][i];
 window.eta64=eta;window.radialDelta64=r/15.05-1;tissue64(window.radialDelta64);dirty=true;
 $('readLoad').textContent=(i*window.radialPeriod64/100).toFixed(2)+' s · '+p.toFixed(2)+' kPa · '+q.toFixed(2)+' mL/s';
 $('wallRead64').textContent=(eta>=.35?'Contact predicted · display capped at 80%':'Open')+' · Oval control '+b.toFixed(2)+' mL/s';
 return
 }''')
sub("$('three64').onclick=()=>{","""$('pinch3').onclick=()=>{
 $('three64').click();window.pinching64=true;
 $('forceLoad').options[0].text='0.75 kPa';$('forceLoad').options[1].text='1.50 kPa';$('forceLoad').options[2].text='2.00 kPa';
 $('forceLoad').selectedIndex=1;$('stepLoad').value=430;radialDraw()
};
$('three64').onclick=()=>{""")
sub('window.eta64=0;tissue64(0);',"""if(window.pinching64){
 const opts=$('forceLoad').options;opts[0].text='Unloaded';opts[1].text='0.75 kPa';opts[2].text='1.50 kPa'
}window.pinching64=false;window.eta64=0;tissue64(0);""")
sub('The 3D atlas retains its elliptical replay.','Use 3D pinch for an approximate surface replay.')
sub('Elliptical section · area preserved at equal radius','Local study · pinch depth limited for mesh stability')
Path('Genesis-V64-Pinch.html').write_text(s)
