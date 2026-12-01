"""Browser-measured annotations; optional actual Chromium regression tests."""
from itertools import combinations
from pathlib import Path
import shutil
import os
import numpy as np
import plotly.graph_objects as go
import pytest
from bpf_postprocess.reports.chromatogram_layout import add_peak_labels, segments_intersect, MAX_X_SHIFT, MAX_Y_SHIFT
from bpf_postprocess.reports.adaptive_chromatogram import adaptive_chromatogram_html


def example_figure():
    rt=[9.96005,10.59838,11.60005,13.04338,13.26005,13.71505,14.033,14.43505,15.3417,17.26005,18.15505,18.342,18.62005,19.275,19.342,19.64005,19.815,19.931716,20.4667,20.577,22.395,22.5467,23.1734,23.7717]
    h=[390,55,5,8,17,14,24,90,8,380,360,4,8,8,9,10,8,70,12,8,20,8,4,7]
    ids=['2:R22-R32','1:G1-E4','2:R22-R31[nonspecific]','2:R22-K29[nonspecific]','1:N18-G21/2:F1-E13[1ss]','2:F1-E13','','2:F1-E13/2:F1-E13[1ss]','1:L13-E17[nonspecific]','1:N18-G21/2:A14-E21[1ss]','1:Q5-E17/2:F1-E13[2ss]','','1:Q5-E17/2:F1-E13[2ss]','','','1:Q5-E17/1:N18-G21[2ss]','','1:Q5-E17/1:N18-G21[2ss]','','','','1:Q5-E17/2:A14-E21[2ss]','1:Q5-E17/2:A14-E21[2ss]','1:Q5-E17/1:Q5-E17[3ss]']
    x=np.linspace(9,27,15000); y=45+2*(x-9)
    for r,a in zip(rt,h):y+=a*np.exp(-((x-r)/.025)**2)
    labels=[dict(rt=r,y=float(np.interp(r,x,y)),label=f'{i+1}: {s}',show_peptide=bool(s)) for i,(r,s) in enumerate(zip(rt,ids))]
    fig=go.Figure(go.Scattergl(x=x,y=y,mode='lines',line={'color':'#28669b','width':1},name='UV signal'))
    fig.add_trace(go.Scatter(x=rt,y=[p['y'] for p in labels],mode='markers',marker={'color':'#269678','size':6},showlegend=False))
    for r in rt:fig.add_vrect(x0=r-.10,x1=r+.10,fillcolor='#269678',opacity=.08,line_width=0)
    fig.update_layout(height=560,margin={'t':60},title='Synthetic UV trace · experimental RTs',xaxis_title='RT (min)',yaxis_title='UV signal (mAU)')
    return fig,labels


def test_adaptive_export_carries_all_candidates_and_preserves_input():
    fig,labels=example_figure(); out=add_peak_labels(fig,labels,(17,20.6),(0,900))
    meta=out.layout.meta['adaptive_peak_labels']
    assert len(meta['peaks'])==24 and meta['base_shape_count']==24
    assert meta['max_dx']==MAX_X_SHIFT==20 and meta['max_dy']==MAX_Y_SHIFT==15
    before=out.to_json(); html=adaptive_chromatogram_html(out)
    assert out.to_json()==before and out.data[0].type=='scattergl'
    assert 'getBoundingClientRect()' in html and "gd.on('plotly_relayout'" in html
    assert 'ResizeObserver' in html and 'requestFullscreen' in html
    assert '"type":"scattergl"' not in html.split('Plotly.newPlot(')[-1].split(').then(')[0] or '"type":"scatter"' in html
    assert list(out.layout.xaxis.range)==[17,20.6] and list(out.layout.yaxis.range)==[0,900]


def test_browser_measured_bounds_after_zoom_resize_and_reset():
    pw=pytest.importorskip('playwright.sync_api')
    chromium=os.environ.get('BPF_TEST_CHROMIUM') or shutil.which('chromium') or shutil.which('chromium-browser')
    if not chromium:pytest.skip('Optional Chromium executable is not installed')
    fig,labels=example_figure(); html=adaptive_chromatogram_html(add_peak_labels(fig,labels,(9,27)))
    with pw.sync_playwright() as p:
        try: browser=p.chromium.launch(executable_path=chromium,args=['--no-sandbox','--disable-dev-shm-usage'])
        except pw.Error as exc:pytest.skip(f'Chromium unavailable: {exc}')
        try:
            page=browser.new_page(viewport={'width':1400,'height':650})
            errors=[];page.on('pageerror',lambda e:errors.append(str(e)))
            page.set_content(html)
            page.wait_for_function("document.querySelector('.js-plotly-plot')?._bpfPeakLayout?.visible > 0",timeout=20000)
            def check():
                d=page.evaluate('''()=>{let g=document.querySelector('.js-plotly-plot'), d=g._bpfPeakLayout, f=g._fullLayout, r=g.getBoundingClientRect();return {...d, rects:[...g.querySelectorAll('.annotation .annotation-text-g')].map(n=>{let b=n.getBoundingClientRect();return [b.left-r.left-f.xaxis._offset,b.top-r.top-f.yaxis._offset,b.right-r.left-f.xaxis._offset,b.bottom-r.top-f.yaxis._offset]}),types:g._fullData.map(t=>t.type),pointCount:g._fullData[0].x.length,shapeCount:g.layout.shapes.length}}''')
                assert d['types'][0]=='scatter' and d['pointCount']==15000
                assert len(d['rects'])==d['visible']
                assert d['shapeCount']==24+sum(bool(q['leader']) for q in d['positions'])
                for a,c in combinations(d['rects'],2):
                    assert not(a[0]<c[2] and a[2]>c[0] and a[1]<c[3] and a[3]>c[1])
                for a,q in zip(d['rects'],d['positions']):
                    assert abs(q['dx'])<=20 and 0<=q['dy']<=15
                    # Actual browser center/bottom must match the layout model
                    # within SVG rounding tolerance, not only predicted boxes.
                    assert abs((a[0]+a[2])/2-(q['box'][0]+q['box'][2])/2)<2
                    assert abs(a[3]-(q['box'][3]-1))<2
                for a,c in combinations([q['leader'] for q in d['positions'] if q['leader']],2):
                    assert not segments_intersect(a,c)
                assert not errors
                return d
            initial=check();assert initial['visible']==24 and initial['omitted']==0
            assert any(q['leader'] for q in initial['positions'])
            highest=max(initial['positions'],key=lambda q:q['y'])
            assert highest['dx']==highest['dy']==0
            page.evaluate("()=>Plotly.relayout(document.querySelector('.js-plotly-plot'),{'xaxis.range':[17,20.6]})")
            page.wait_for_function("document.querySelector('.js-plotly-plot')._bpfPeakLayout.positions.every(p=>p.rt>=17&&p.rt<=20.6)")
            zoom=check(); assert zoom['visible']==11 and not any(q['leader'] for q in zoom['positions'])
            page.set_viewport_size({'width':800,'height':650})
            page.wait_for_function("document.querySelector('.js-plotly-plot')._bpfPeakLayout.width<700")
            check()
            page.set_viewport_size({'width':1400,'height':650})
            page.evaluate("()=>Plotly.relayout(document.querySelector('.js-plotly-plot'),{'xaxis.range':[9,27]})")
            page.wait_for_function("document.querySelector('.js-plotly-plot')._bpfPeakLayout.width>1000&&document.querySelector('.js-plotly-plot')._bpfPeakLayout.visible===24")
            check()
        finally:browser.close()
