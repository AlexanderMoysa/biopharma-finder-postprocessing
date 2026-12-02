"""Display-only compact peptide details and selectable methodology regressions."""
from pathlib import Path
from types import SimpleNamespace
from contextlib import nullcontext
import sys
import pandas as pd
import numpy as np
from bpf_postprocess.reports.peptide_tooltips import peptide_tooltip,peak_tooltips
from bpf_postprocess.reports.uv_ms_figures import chromatogram_plot
from bpf_postprocess.reports.adaptive_chromatogram import adaptive_chromatogram_html
from bpf_postprocess.ui.methodology import help_for, METHODS
from bpf_postprocess.ui.performance import begin,record


def test_plain_compact_no_quantitative_values():
    rich,plain=peptide_tooltip('2:R22-R32 = 1340m','RGFFYTPKTRR','None','','0')
    assert plain=='2:R22-R32<br>RGFFYTPKTRR'
    assert 'bpf-peptide-note' not in rich
    assert '1340' not in rich and 'MS Area' not in rich


def test_explicit_and_uncertain_modifications():
    seq='QCCTSICSLYQLE'
    rich,plain=peptide_tooltip('1:Q5-E17 = 1400m[Q5+Deamidation]',seq,'Deamidation','Q5')
    assert 'Deamidation · 1:Q5' in plain and 'Q?' not in plain
    assert rich.count('<rect ')==1
    rich,plain=peptide_tooltip('1:Q5-E17 = 1400m[~Q5+Deamidation]',seq,'Deamidation','~Q5')
    assert '1:Q5 or 1:Q15 (?)' in plain and rich.count('stroke-dasharray="2 2"')==2
    rich,plain=peptide_tooltip('1:Q5-E17 = 1400m[Deamidation]',seq,'Deamidation','')
    assert '(?)' in plain and 'Q?' in plain
    assert '+0.984' not in rich


def test_unique_and_ambiguous_ss_and_repeated_occurrences():
    seq='FVNQHLCGSHLVE'
    rich,plain=peptide_tooltip('2:F1-E13/2:F1-E13[1ss]',seq+'/'+seq,'1ss')
    assert rich.count('<path ') == 1 and rich.count('<rect ')==2
    assert '2:C7–2:C7 (sequence-inferred)' in plain
    rich,plain=peptide_tooltip('1:Q5-E17/2:F1-E13[2ss]','QCCTSICSLYQLE/'+seq,'2ss')
    assert 'Ambiguous connectivity' in plain and '<path ' not in rich
    assert rich.count('stroke-dasharray="2 2"')==4
    rich,plain=peptide_tooltip('1:A1-C3[1ss]','ACC','1ss')
    assert '<path ' in rich and '1:C2–1:C3' in plain


def test_unknown_and_untrusted_inputs_are_not_markup():
    rich,plain=peptide_tooltip('<script>alert(1)</script>','<img src=x>','<img src=x onerror=alert(1)>')
    assert '<script>' not in rich and '<img' not in rich and '<img' not in plain
    assert '&lt;' in rich
    rich,plain=peptide_tooltip('2:F1-E13','FVNQHLCGSHLVE','Unknown PTM')
    assert 'Unknown PTM' in plain and '<rect ' not in rich


def test_marker_and_annotation_share_payload_even_without_labels():
    peaks=pd.DataFrame([dict(peak_no=1,rt_min=1.,rt_start_min=.9,rt_stop_min=1.1,included=True,uv_window_valid=True,association_status='Identified association',main_ms_label='2:R22-R32',main_ms_peptide='2:R22-R32',main_peptide_sequence='RGFFYTPKTRR',main_peptide_modification='None',all_peptide_labels='2:R22-R32',all_identified_peptides='2:R22-R32',relative_area_pct=100.)])
    t=np.linspace(0,2,200);trace=SimpleNamespace(sample_name='Test',wavelength_nm=214,data=pd.DataFrame({'time_min':t,'signal_mau':100*np.exp(-((t-1)/.05)**2)}))
    for mode in ('Main peptide','No labels'):
        fig=chromatogram_plot(trace,peaks,mode)
        assert '1' in fig.layout.meta['peptide_tooltips']
        assert list(fig.data[1].customdata)==['1']
        assert 'RGFFYTPKTRR' in fig.data[1].text[0]
        html=adaptive_chromatogram_html(fig)
        assert 'bpf-peptide-tooltip' in html and 'plotly_hover' in html
        if mode=='Main peptide':assert fig.layout.meta['adaptive_peak_labels']['peaks'][0]['tooltip_key']=='1'
        else:assert not fig.layout.meta['adaptive_peak_labels']['peaks']


def test_methodology_selectable_more_and_monitor_hidden(monkeypatch):
    texts=[]
    mock=SimpleNamespace(session_state={},popover=lambda *a,**k:nullcontext(),markdown=lambda text,**k:texts.append(text))
    monkeypatch.setitem(sys.modules,'streamlit',mock)
    help_for(mock,'mc_uv_area',parameters='Dominance threshold: 50%')
    assert len(texts)==2 and '<details>' in texts[1] and 'Σ' in texts[1] and '50%' in texts[1]
    assert 'user-select:text' in texts[1] and len(METHODS)>=30
    begin();record('calculation',.01,True)
    assert mock.session_state['_perf_events']==[('calculation',.01,True)]
    app=(Path(__file__).parents[1]/'src/bpf_postprocess/ui/app.py').read_text()
    assert 'show_monitor()' not in app


def test_routine_import_notes_hidden_but_actual_issues_visible():
    from bpf_postprocess.ui.import_notes import render_import_notes
    notes=['file.resultsbpf: EXPERIMENTAL PMF READER: independently cross-check against Thermo CSV for new proteins',
           'file.resultsbpf: PMF Sequence and Mod are derived from ID text and protein reference; sites uncertain',
           'file.resultsbpf: PMF native run ASR, ID Type and average mass decoded for validated record layout. Details',
           'experiment: PMF + BF CSV verified and enriched: 10 records',
           'file.resultsbpf: Different component counts between runs: check PMF compatibility',
           'Unrecognized warning']
    seen=[]; hidden=[]; panels=[]
    def expand(label,expanded):
        panels.append((label,expanded));return nullcontext()
    render_import_notes(SimpleNamespace(warning=seen.append,write=hidden.append,expander=expand),notes)
    assert seen==notes[4:] and hidden==notes[:4]
    assert panels==[('Import notes and data provenance',False)]
    app=(Path(__file__).parents[1]/'src/bpf_postprocess/ui/app.py').read_text()
    assert 'experimental PMF reader' not in app and 'Experimental research software' not in app
