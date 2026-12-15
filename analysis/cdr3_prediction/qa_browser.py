"""Verify the chart selector and actual local rendering at desktop/mobile widths."""
import json,subprocess
from pathlib import Path
from playwright.sync_api import sync_playwright
ROOT=Path(__file__).resolve().parents[2]
HERE=Path(__file__).resolve().parent
VIZ=Path('/Users/sasenefrem/.codex/visualizations/2026/11/21/01a1fc02-432e-7c92-a6c8-f22de9e6d884/vhh-cdr3-length-predictors.html')
SKILL=Path('/Users/sasenefrem/.codex/plugins/cache/openai-curated-remote/visualize/1.0.109/skills/visualize')

def main():
    out=HERE/'results/visual_qa';out.mkdir(exist_ok=True);preview=out/'preview.html'
    subprocess.run([str(ROOT/'.venv/bin/python'),str(SKILL/'scripts/render.py'),str(VIZ),str(preview),'--force'],check=True)
    errors=[];states=[]
    with sync_playwright()as p:
        browser=p.chromium.launch(headless=True,executable_path='/Users/sasenefrem/Library/Caches/ms-playwright/chromium_headless_shell-1148/chrome-mac/headless_shell')
        page=browser.new_page(viewport={'width':780,'height':1050},reduced_motion='reduce');page.on('pageerror',lambda e:errors.append(str(e)))
        page.goto(preview.as_uri());page.locator('iframe').wait_for();frame=page.frames[1]
        frame.wait_for_function("document.querySelector('[data-chart]')?.children.length>0 && document.querySelector('[data-note]').textContent.length>0",timeout=60000)
        for width in [780,390,320]:
            page.set_viewport_size({'width':width,'height':1050})
            for view in ['models','subsets','studies','signals']:
                frame.locator('[data-view]').select_option(view);page.wait_for_timeout(650)
                state=frame.evaluate("()=>({view:document.querySelector('[data-view]').value,note:document.querySelector('[data-note]').textContent,overflow:document.documentElement.scrollWidth>innerWidth+1,chart:document.querySelector('[data-chart]').innerText})")
                assert state['view']==view and len(state['note'])>20 and not state['overflow'],state
                assert 'invalid chart' not in state['chart'].lower(),state
                states.append({'width':width,**state})
                if width==780 or view=='models':page.screenshot(path=str(out/f'{width}-{view}.png'))
        page.emulate_media(color_scheme='dark');page.set_viewport_size({'width':780,'height':1050});frame.locator('[data-view]').select_option('models');page.wait_for_timeout(650);page.screenshot(path=str(out/'dark.png'))
        frame.evaluate("window.dispatchEvent(new CustomEvent('openai:set_globals',{detail:{globals:{widgetState:{modelContent:{version:1,view:'signals'}}}}}))")
        assert frame.locator('[data-view]').input_value()=='signals'
        assert not errors,errors
        browser.close()
    (out/'checks.json').write_text(json.dumps({'control_states':len(states),'states':states,'page_errors':errors,'restoration':True},indent=2));print(json.dumps({'control_states':len(states),'page_errors':errors,'restoration':True}))

if __name__=='__main__':main()
