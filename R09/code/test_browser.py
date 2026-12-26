"""Headless Chromium real-DOM QA of owned HTML (no account access)."""
from pathlib import Path
from playwright.sync_api import sync_playwright
import json,sys
p=Path(sys.argv[1] if len(sys.argv)>1 else 'R09/public/index.html').resolve()
with sync_playwright() as pw:
 b=pw.chromium.launch(executable_path='/usr/bin/chromium',headless=True,args=['--no-sandbox','--disable-dev-shm-usage']);page=b.new_page(viewport={'width':1360,'height':940});errs=[];page.on('pageerror',lambda e:errs.append(str(e)));page.goto(p.as_uri());page.select_option('#frame','HatchPointSurface');page.select_option('#budget','.4') if '.4' in page.locator('#budget option').evaluate_all('(xs)=>xs.map(x=>x.value)') else page.select_option('#budget','0.4');page.select_option('#share9','.5');assert 'Abstain' in page.locator('#pilot9out').inner_text();page.select_option('#err9','.01');assert '+7.13 pp' in page.locator('#direct9out').inner_text();page.select_option('#err9','.05');assert 'unsupported' in page.locator('#direct9out').inner_text();assert 'Holds' in page.locator('#rank9out').inner_text();assert 'Hatch Point' in page.locator('#scope').inner_text();page.locator('#newaudit').scroll_into_view_if_needed();page.screenshot(path=str(p.parents[1]/'results/app_desktop.png'),full_page=True);page.set_viewport_size({'width':390,'height':844});page.reload();page.select_option('#frame','HatchPointSurface');page.screenshot(path=str(p.parents[1]/'results/app_mobile.png'),full_page=True);assert page.evaluate('document.documentElement.scrollWidth<=innerWidth+2');assert not errs,errs
 print(json.dumps(dict(real_browser=True,desktop_width=1360,mobile_width=390,checks=7,js_errors=errs)))
 b.close()
