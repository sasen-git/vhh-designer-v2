"""Inspect the local preview in a fresh browser profile; no existing tabs used."""
import argparse,json
from pathlib import Path
from playwright.sync_api import sync_playwright

def main():
    p=argparse.ArgumentParser();p.add_argument('preview');p.add_argument('output');a=p.parse_args()
    out=Path(a.output);out.mkdir(parents=True,exist_ok=True);errors=[];results={}
    with sync_playwright()as pw:
        browser=pw.chromium.launch(headless=True,executable_path='/Users/sasenefrem/Library/Caches/ms-playwright/chromium_headless_shell-1148/chrome-mac/headless_shell')
        page=browser.new_page(viewport={'width':1100,'height':950},reduced_motion='reduce')
        page.on('pageerror',lambda e:errors.append(str(e)))
        page.goto(Path(a.preview).resolve().as_uri())
        page.locator('iframe').wait_for()
        frame=page.frames[1]
        frame.wait_for_function("document.querySelector('[data-view]') && !document.querySelector('[data-view]').disabled",timeout=45000)
        # The chart runtime paints off-screen charts lazily. A full-page screen
        # capture alone does not visit them, so inspect each as a reader would.
        def visit_charts(capture_prefix=None):
            for name in ['source','coverage']:
                frame.locator('[data-'+name+'-chart]').scroll_into_view_if_needed()
                frame.wait_for_function("""name => {
                  const host=document.querySelector('[data-'+name+'-chart]');
                  function paths(node) {
                    let result=[];
                    for(const el of node.querySelectorAll('*')) {
                      if(el.tagName.toLowerCase()==='path') {
                        const r=el.getBoundingClientRect(),s=getComputedStyle(el);
                        if(r.width>1 && r.height>1 && s.visibility==='visible' && s.opacity!=='0')result.push(el);
                      }
                      if(el.shadowRoot)result.push(...paths(el.shadowRoot));
                    }
                    return result;
                  }
                  return paths(host).length>0;
                }""",arg=name,timeout=15000)
                page.wait_for_timeout(1500 if capture_prefix else 400)
                if capture_prefix:
                    page.screenshot(path=str(out/(capture_prefix+'-'+name+'.png')))
            frame.locator('h2').first.scroll_into_view_if_needed()
            page.wait_for_timeout(300)
        visit_charts('desktop')
        def snap():
            return frame.evaluate("""() => {
              const r=document.getElementById('vhh-diversity-view');
              const chart=r.querySelector('[data-source-chart]').firstElementChild;
              return {threshold:r.querySelector('[data-threshold-label]').textContent,
                view:r.querySelector('[data-view]').value,rows:chart?.config?.rows?.length,
                y:chart?.config?.spec?.y,overflow:document.documentElement.scrollWidth>innerWidth+1,
                groups:r.querySelector('[data-groups]').textContent,
                supported:r.querySelector('[data-supported]').textContent,
                coverage:r.querySelector('[data-coverage]').textContent};
            }""")
        results['initial']=snap();assert not results['initial']['overflow']
        summary=frame.locator('summary').filter(has_text='Exact counts behind this view')
        summary.click()
        results['exact_counts_initial']=frame.locator('[data-counts-rows] tr').first.inner_text()
        assert '29,019,070' in results['exact_counts_initial'] and frame.locator('[data-counts-rows] tr').count()==19
        summary.click()
        page.screenshot(path=str(out/'desktop.png'))
        page.set_viewport_size({'width':768,'height':950});visit_charts('inline-width')
        results['inline_width']=snap();assert not results['inline_width']['overflow']
        page.screenshot(path=str(out/'inline-width.png'))
        frame.locator('[data-view]').select_option('families')
        visit_charts()
        results['all_frameworks']=snap()
        frame.locator('[data-view]').select_option('supported_families')
        frame.locator('[data-identity]').select_option('1')
        frame.locator('[data-cut]').select_option('10')
        visit_charts()
        results['changed']=snap();assert results['changed']['threshold']=='100%'and results['changed']['view']=='supported_families'
        page.set_viewport_size({'width':390,'height':900});visit_charts('mobile')
        results['mobile']=snap();assert not results['mobile']['overflow']
        page.screenshot(path=str(out/'mobile.png'))
        page.set_viewport_size({'width':320,'height':900});visit_charts('narrow-mobile')
        results['narrow_mobile']=snap();assert not results['narrow_mobile']['overflow']
        page.screenshot(path=str(out/'narrow-mobile.png'))
        summary.click();summary.scroll_into_view_if_needed()
        results['mobile_exact_counts']=frame.locator('[data-counts-rows] tr').first.inner_text()
        assert '105,713' in results['mobile_exact_counts'] and not snap()['overflow']
        page.screenshot(path=str(out/'narrow-mobile-counts.png'))
        summary.click()
        page.emulate_media(color_scheme='dark');page.set_viewport_size({'width':1100,'height':950});visit_charts('dark')
        results['dark']=snap();assert not results['dark']['overflow']
        page.screenshot(path=str(out/'dark.png'))
        frame.evaluate("""window.dispatchEvent(new CustomEvent('openai:set_globals',{detail:{globals:{widgetState:{modelContent:{version:2,view:'sequences',identity:'0.9',cut:'1'}}}}}))""")
        visit_charts()
        results['restored']=snap();assert results['restored']['threshold']=='90%'and results['restored']['view']=='sequences'
        results['all_control_states']=[]
        for identity in ['0.9','0.95','1']:
            frame.locator('[data-identity]').select_option(identity)
            for view in ['sequences','families','supported_families']:
                frame.locator('[data-view]').select_option(view);visit_charts()
                state=snap();assert not state['overflow'] and state['rows']>0
                results['all_control_states'].append(state)
            for cut in ['1','3','10']:
                frame.locator('[data-cut]').select_option(cut);visit_charts()
                state=snap();assert not state['overflow']
                results['all_control_states'].append({'minimum_sequences':cut,**state})
        results['rendered_chart_paths_checked']=True
        browser.close()
    results['page_errors']=errors
    (out/'browser_checks.json').write_text(json.dumps(results,indent=2));print(json.dumps(results,indent=2))
    if errors:raise RuntimeError('Browser errors: '+str(errors))

if __name__=='__main__':main()
