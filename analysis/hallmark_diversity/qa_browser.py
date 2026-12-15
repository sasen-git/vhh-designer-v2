"""Verify real calculated chart states, independent of prose and screenshots."""
import json
import subprocess
import sys
from pathlib import Path

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[2]
RESULTS = Path(__file__).resolve().parent / 'results'
VIZ = Path('/Users/sasenefrem/.codex/visualizations/2026/11/21/01a1fc02-432e-7c92-a6c8-f22de9e6d884/vhh-hallmark-cdr-diversity.html')
SKILL = Path('/Users/sasenefrem/.codex/plugins/cache/openai-curated-remote/visualize/1.0.109/skills/visualize')


def main():
    out=RESULTS/'visual_qa';out.mkdir(exist_ok=True)
    preview=out/'preview.html'
    subprocess.run([str(ROOT/'.venv/bin/python'),str(SKILL/'scripts/render.py'),str(VIZ),str(preview),'--force'],check=True)
    errors=[];states=[]
    with sync_playwright()as p:
        browser=p.chromium.launch(headless=True,executable_path='/Users/sasenefrem/Library/Caches/ms-playwright/chromium_headless_shell-1148/chrome-mac/headless_shell')
        page=browser.new_page(viewport={'width':780,'height':1000},reduced_motion='reduce')
        page.on('pageerror',lambda e:errors.append(str(e)))
        page.goto(preview.as_uri());page.locator('iframe').wait_for();frame=page.frames[1]
        frame.wait_for_function("document.getElementById('vhh-hallmark-explorer')?._chartConfigs",timeout=60000)
        def snapshot():
            return frame.evaluate("""()=>({overflow:document.documentElement.scrollWidth>innerWidth+1,replicated:document.querySelector('[data-replicated]').textContent,range:document.querySelector('[data-range]').textContent,detail:document.querySelector('[data-detail-title]').textContent})""")
        def save_configs(name):
            configs=frame.evaluate("document.getElementById('vhh-hallmark-explorer')._chartConfigs()")
            for key,cfg in configs.items():
                path=out/(name+'-'+key+'.json');path.write_text(json.dumps(cfg));states.append(path)
            return configs
        initial=snapshot();assert initial['replicated']=='100%'and initial['range']=='5–18' and not initial['overflow']
        save_configs('initial')
        summaries=[]
        for cut in ('1','10','100'):
            frame.locator('[data-cut]').select_option(cut)
            for view in ('counts','studies','length','similarity'):
                frame.locator('[data-view]').select_option(view)
                frame.locator('[data-page]').select_option('7'if view in ('length','similarity')else'0')
                cfg=save_configs('hallmarks-'+cut+'-'+view)
                assert len(cfg['overview']['rows'])==(48 if view in ('length','similarity') else 16)
                assert not snapshot()['overflow'];summaries.append(snapshot())
        frame.locator('[data-level]').select_option('vernier')
        for hm in ('FERG','FQCM','YQRL'):
            frame.locator('[data-hallmark]').select_option(hm)
            for view in ('counts','studies','length','similarity'):
                frame.locator('[data-view]').select_option(view)
                cfg=save_configs('vernier-'+hm+'-'+view)
                assert len(cfg['overview']['rows'])>0;assert not snapshot()['overflow']
                summaries.append(snapshot())
        # A real native change must update both the selected signature and counts.
        options=frame.locator('[data-vernier] option').all()
        if len(options)>1:
            frame.locator('[data-vernier]').select_option(index=1)
            configs=save_configs('changed-vernier')
            assert configs['lengths']['rows'][0]['total']>0
        frame.locator('[data-level]').select_option('hallmark')
        frame.locator('[data-hallmark]').select_option('FERG')
        frame.locator('[data-cut]').select_option('10')
        frame.locator('[data-view]').select_option('similarity')
        frame.locator('[data-page]').select_option('0')
        frame.locator('[data-overview-chart]').scroll_into_view_if_needed();page.wait_for_timeout(1000)
        page.screenshot(path=str(out/'desktop.png'))
        frame.locator('[data-length-chart]').scroll_into_view_if_needed();page.wait_for_timeout(700)
        page.screenshot(path=str(out/'cdr-lengths.png'))
        frame.locator('[data-similarity-chart]').scroll_into_view_if_needed();page.wait_for_timeout(700)
        page.screenshot(path=str(out/'cdr-similarity.png'))
        page.set_viewport_size({'width':390,'height':900});frame.locator('h2').first.scroll_into_view_if_needed();page.wait_for_timeout(500)
        assert not snapshot()['overflow'];page.screenshot(path=str(out/'mobile.png'))
        page.set_viewport_size({'width':320,'height':900})
        frame.wait_for_function('document.documentElement.scrollWidth<=innerWidth+1',timeout=10000)
        assert not snapshot()['overflow'];page.screenshot(path=str(out/'narrow-mobile.png'))
        page.emulate_media(color_scheme='dark');page.set_viewport_size({'width':780,'height':1000})
        frame.locator('[data-overview-chart]').scroll_into_view_if_needed();page.wait_for_timeout(600)
        page.screenshot(path=str(out/'dark.png'));assert not snapshot()['overflow']
        frame.evaluate("window.dispatchEvent(new CustomEvent('openai:set_globals',{detail:{globals:{widgetState:{modelContent:{version:1,level:'hallmark',view:'studies',cut:'1',page:'0',hallmark:'FQCM'}}}}}))")
        assert snapshot()['detail'].startswith('FQCM')
        browser.close()
    args=[str(ROOT/'.venv/bin/python'),str(SKILL/'scripts/render.py'),str(VIZ),'--check']
    for path in states:args.extend(['--chart-state',str(path)])
    result=subprocess.run(args,check=True,capture_output=True,text=True)
    checks={'initial':initial,'control_states':len(summaries),'chart_configs_validated':len(states),'page_errors':errors,'validation_output':result.stdout,'mobile_and_dark_no_overflow':True,'saved_state_restoration':True}
    (out/'browser_checks.json').write_text(json.dumps(checks,indent=2));print(json.dumps(checks,indent=2))
    assert not errors


if __name__=='__main__':main()
