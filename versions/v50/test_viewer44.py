from pathlib import Path
import json
from playwright.sync_api import sync_playwright
def test():
    out={}; errors=[]
    with sync_playwright() as p:
        browser=p.chromium.launch(executable_path='/usr/bin/chromium', args=['--no-sandbox'])
        page=browser.new_page(viewport={"width":390,"height":844},device_scale_factor=1)
        page.on("pageerror", lambda e:errors.append(str(e)))
        page.goto(Path(__file__).with_name('viewer44.html').resolve().as_uri())
        for mode in ['body','foot','digit','hub','flow']:
            page.locator(f'[data-mode={mode}]').click()
            page.wait_for_timeout(200)
            vals=page.locator('#stats').inner_text()
            assert len(vals)>10,(mode,vals)
            out[mode]=vals.replace('\n',' | ')
            if mode=='foot':
                page.locator('#seal').click();page.wait_for_timeout(150)
                page.locator('#digitpick').select_option('1')
                page.locator('#close').fill('0.3');page.wait_for_timeout(150)
            elif mode=='digit':page.locator('#station').fill('0.79')
            elif mode=='hub':page.locator('#load').fill('65000')
            elif mode=='flow':page.locator('#act').fill('1')
            page.wait_for_timeout(200)
            page.screenshot(path='/tmp/heptapod44_'+mode+'.png',full_page=True)
            assert page.evaluate('document.documentElement.scrollWidth <= innerWidth+1')
            assert page.evaluate("""(() => {let c=document.querySelector('canvas'),d=c.getContext('2d').getImageData(0,0,c.width,c.height).data;let non=0;for(let i=0;i<d.length;i+=40){if(d[i]>45||d[i+1]>65)non++}return non>20})()""")
        browser.close()
    assert not errors,errors
    out['page_errors']=errors;out['viewport']='390x844';Path(__file__).with_name('viewer44_report.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
if __name__=='__main__':test()
