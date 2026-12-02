"""Exercise real pointer interactions in an iframe (as in Streamlit)."""
from types import SimpleNamespace
import os, shutil
import numpy as np
import pandas as pd
import pytest
from bpf_postprocess.reports.uv_ms_figures import chromatogram_plot
from bpf_postprocess.reports.adaptive_chromatogram import adaptive_chromatogram_html


def example(mode):
    p=pd.DataFrame([dict(peak_no=1,rt_min=1.,rt_start_min=.9,rt_stop_min=1.1,included=True,uv_window_valid=True,association_status='Identified association',main_ms_label='2:F1-E13/2:F1-E13[1ss]',main_ms_peptide='2:F1-E13/2:F1-E13[1ss]',main_peptide_sequence='FVNQHLCGSHLVE/FVNQHLCGSHLVE',main_peptide_modification='1ss',all_peptide_labels='2:F1-E13/2:F1-E13[1ss]',all_identified_peptides='2:F1-E13/2:F1-E13[1ss]',relative_area_pct=100.)])
    t=np.linspace(0,2,2001); trace=SimpleNamespace(sample_name='Test',wavelength_nm=214,data=pd.DataFrame({'time_min':t,'signal_mau':100*np.exp(-((t-1)/.05)**2)}))
    return adaptive_chromatogram_html(chromatogram_plot(trace,p,mode))


def test_tooltip_dom_exists_before_plot_script():
    html=example('Main peptide')
    assert html.index('id="bpf-peptide-tooltip"') < html.index('id="bpf-plot"')
    assert "document.addEventListener('pointerup'" in html
    assert 'markerTargets' in html and 'labelTargets' in html


@pytest.mark.parametrize('mode',['Main peptide','No labels'])
def test_real_iframe_hover_click_pin_and_dismiss(mode):
    pw=pytest.importorskip('playwright.sync_api'); chromium=os.environ.get('BPF_TEST_CHROMIUM') or shutil.which('chromium')
    if not chromium: pytest.skip('Optional Chromium unavailable')
    with pw.sync_playwright() as p:
        browser=p.chromium.launch(executable_path=chromium,args=['--no-sandbox','--disable-dev-shm-usage'])
        try:
            page=browser.new_page(viewport={'width':1200,'height':800});errors=[];page.on('pageerror',lambda e:errors.append(str(e)))
            page.set_content('<iframe id="chart" sandbox="allow-scripts allow-same-origin" style="width:1050px;height:680px;border:0"></iframe>')
            page.locator('#chart').evaluate('(node,html)=>{node.srcdoc=html}',example(mode))
            fr=page.frame_locator('#chart');tip=fr.locator('#bpf-peptide-tooltip');g=fr.locator('.js-plotly-plot')
            g.wait_for();fr.locator('#bpf-status').filter(has_text='labels ·').wait_for(timeout=20000)
            offset=page.locator('#chart').bounding_box()
            def move(x,y):page.mouse.move(x+offset['x'],y+offset['y'])
            def click(x,y):page.mouse.click(x+offset['x'],y+offset['y'])
            def apex():return g.evaluate('''g=>{const f=g._fullLayout,b=g.getBoundingClientRect();return [b.left+f.xaxis._offset+f.xaxis.l2p(1),b.top+f.yaxis._offset+f.yaxis.l2p(100)]}''')
            x,y=apex();move(x,y);pw.expect(tip).to_be_visible();pw.expect(tip.locator('svg path')).to_have_count(1)
            click(x,y);move(20,20);pw.expect(tip).to_be_visible();pw.expect(tip).to_have_attribute('data-pinned','true')
            page.keyboard.press('Escape');pw.expect(tip).to_be_hidden()
            if mode!='No labels':
                coords=g.locator('.annotation .annotation-text-g').first.evaluate('n=>{const b=n.getBoundingClientRect();return [(b.left+b.right)/2,(b.top+b.bottom)/2]}')
                move(*coords);pw.expect(tip).to_be_visible();click(*coords);pw.expect(tip).to_have_attribute('data-pinned','true');click(*coords);pw.expect(tip).to_be_hidden()
            g.evaluate("g=>Plotly.relayout(g,{'xaxis.range':[.5,1.2]})")
            page.wait_for_timeout(250);x,y=apex();move(x,y);pw.expect(tip).to_be_visible();assert not errors
        finally:browser.close()
