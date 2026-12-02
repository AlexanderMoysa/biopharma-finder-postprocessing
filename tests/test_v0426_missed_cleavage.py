import ast
import sys
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pandas as pd
import pytest
from pandas.testing import assert_frame_equal
from test_uv_ms_mapping import example
from bpf_postprocess.processing.uv_ms_mapping import map_uv_ms
from bpf_postprocess.processing.missed_cleavage import missed_cleavage,compare_cleavage,UNKNOWN,MIXED,NOID,ARTIFACT
from bpf_postprocess.processing.extended_analysis import digestion_quality,uv_quality,ms_quality,cleavage_sites,modification_quality
from bpf_postprocess.processing.coverage import ProteinChain
from bpf_postprocess.importers.uv_chromatogram_importer import UVData
from bpf_postprocess.reports.uv_ms_figures import chromatogram_plot,chromatogram_bytes,statistics_bytes
from bpf_postprocess.ui.cleavage_panel import details,mc_tables,_plot_bytes,_figure,extended_panel,cleavage_panel,comparison_panel
from bpf_postprocess.project import snapshot_state


def data(raw='sample_1.raw'):
    ms,integ,_=example(raw=raw)
    ms['missed_cleavages']=[0,0,1,np.nan,1,1,2,np.nan]
    ms['missed_cleavages_origin']='bf_csv'
    # Minor MC peptide in first UV peak; real adduct retained only in audit.
    minor=ms.iloc[0].copy();minor['component_no']=9;minor['ms_area']=3.;minor['identification']='minor';minor['missed_cleavages']=1
    ms=pd.concat([ms,pd.DataFrame([minor])],ignore_index=True)
    ms['mono_mass_da']=500.;ms['delta_ppm']=1.;ms['delta_ppm_origin']='bf_csv';ms['charge']=2
    ms['sample']='s';ms['sample_group']='g';ms['preparation']='Reduced';ms['id_type']='MS2'
    return ms,integ


def mapped(raw='sample_1.raw',exclusions=None):
    ms,i=data(raw);return map_uv_ms(ms,i,.125,experiment='e',raw_file=raw,confirmed=True,exclusions=exclusions)


def test_uv_dominance_and_ms_area_denominators():
    m=mapped();old=m.peaks.copy();r=missed_cleavage(m)
    p=r.peaks.set_index('peak_no')
    assert p.loc[1,'mc_category']=='0 MC' and p.loc[1,'mc_associated_ms_area']==3
    assert p.loc[2,'mc_category']=='1 MC' and p.loc[3,'mc_category']==NOID
    assert r.summary['mc_uv_area_pct']==pytest.approx(100*20/35)
    assert r.summary['mc_ms_area_pct']==pytest.approx(100*(3+25+4)/(150+3+25+4))
    assert r.peptides.loc[r.peptides.identification.str.startswith('1:G1-E4'),'component_count'].tolist()==[2]
    assert r.components.loc[r.components.component_no.eq(3),'mc_category'].item()==ARTIFACT
    assert r.uv_stats.uv_area_pct.sum()==pytest.approx(100) and r.ms_stats.ms_area_pct.sum()==pytest.approx(100)
    assert_frame_equal(m.peaks,old)


def test_unknown_threshold_and_exclusions():
    m=mapped(exclusions={2:'reagent'});r=missed_cleavage(m,threshold=95)
    assert r.peaks.loc[r.peaks.peak_no.eq(1),'mc_category'].item()==MIXED
    assert r.peaks.loc[r.peaks.peak_no.eq(2),'mc_category'].item()=='Excluded UV peak'
    assert r.summary['mc_uv_area_pct']==0
    assert r.summary['mc_ms_area_pct']>0 # UV exclusion cannot remove MS from selected pool
    m.components.loc[m.components.component_no.eq(1),'missed_cleavages']=2
    m.components.loc[m.components.component_no.eq(2),'missed_cleavages']=0
    r=missed_cleavage(m,threshold=0)
    assert r.peaks.loc[r.peaks.peak_no.eq(1),'mc_category'].item()==MIXED
    assert MIXED in r.peptides.category.tolist()
    m.components['missed_cleavages']=np.nan;m.unassigned['missed_cleavages']=np.nan
    r=missed_cleavage(m)
    assert np.isnan(r.summary['mc_ms_area_pct']) and UNKNOWN in r.peaks.mc_category.tolist()


def test_empty_and_rt_groups():
    ms,i=data();m=map_uv_ms(ms.iloc[:0],i,.125,experiment='e',raw_file='sample_1.raw',confirmed=True)
    r=missed_cleavage(m);assert r.peptides.empty and np.isnan(r.summary['mc_ms_area_pct'])
    assert set(r.peaks.mc_category)=={NOID}
    a=missed_cleavage(mapped(),gap=.01)
    assert len(a.peptides.loc[a.peptides.identification.str.startswith('1:G1-E4')])==2


def test_mc_comparison_and_projects():
    a=missed_cleavage(mapped());b=missed_cleavage(mapped('test.raw'),threshold=95.)
    summary,dist,samples,groups=compare_cleavage({'ref':a,'test':b},pd.DataFrame({'run':['ref','test'],'sample':['A','B'],'sample_group':['ref','test']}))
    assert summary.delta_mc_uv_area_pct_pp.iloc[0]==0
    assert summary.mc_uv_area_pct.iloc[0]>summary.mc_uv_area_pct.iloc[1] or summary.mc_uv_count_pct.iloc[0]>=summary.mc_uv_count_pct.iloc[1]
    assert len(dist)>0 and samples.sd.isna().all() and groups.sd.isna().all()
    snap=snapshot_state({'uv_mc_dominance_threshold':65,'uv_mc_visible_extended':True,'uv_mc_extended_section':'MS Quality','uv_map_label_mode':'Missed cleavage','table_columns_uv_mc_stats_abc':['category']})
    assert len(snap['widgets'])==5


def test_chromatogram_and_static_exports():
    m=missed_cleavage(mapped());t=np.linspace(0,10,1001);trace=UVData('trace:a','x.txt','sample','UV_VIS_1',214,{},pd.DataFrame({'time_min':t,'signal_mau':100*np.exp(-((t-5)/.05)**2)}))
    fig=chromatogram_plot(trace,m.peaks,'Missed cleavage')
    meta=fig.layout.meta['adaptive_peak_labels'];assert any('1 MC' in str(p['variants']) for p in meta['peaks'])
    assert '0 MC' in [t.name for t in fig.data]
    assert chromatogram_bytes(trace,m.peaks,'Missed cleavage').startswith(b'\x89PNG')
    assert b'<svg' in statistics_bytes(m.ms_stats,'svg',fields=('peptide_count','ms_area_pct'))
    assert len(mc_tables(m))==6


def test_extended_site_and_quality_calcs():
    r=missed_cleavage(mapped());q=uv_quality(r)['UV_MS_Composition'];assert q.loc[q.peak_no.eq(1),'rt_residual_sec'].notna().all()
    assert np.isclose(q.loc[q.peak_no.eq(1),['main_peptide_ms_area_pct','other_identified_pct','unidentified_pct']].sum(axis=1).item(),100)
    assert len(ms_quality(r)['Mass_Error_Summary'])==1
    # Same site evidence counted once per species, unknown counts not imputed.
    d=pd.DataFrame([{'identification':'1:A1-E4 = 400m','peptide_sequence':'AEAE','mc_count':1,'ms_area':20.},{'identification':'1:A1-E2 = 200m','peptide_sequence':'AE','mc_count':0,'ms_area':80.}]);x=SimpleNamespace(peptides=d)
    c=cleavage_sites(x,[ProteinChain(1,'A','AEAE')],'E');assert c.loc[c.site.eq('1:E2'),'missed_signal_index_pct'].item()==pytest.approx(20)
    assert cleavage_sites(x,[ProteinChain(1,'A','AEAE',verified=False)],'E').empty
    assert digestion_quality(r,[],'')['Cleavage_Sites'].empty
    assert 'Site_Specific_PTM_Proxy' in modification_quality(r)
    fig=_figure('scatter','RT vs mass','RT','mass',[('p',[1,2],[4,5],{})]);assert _plot_bytes(fig,'png').startswith(b'\x89PNG')


def test_closed_tables_and_extended_analysis_are_lazy(monkeypatch):
    # No Streamlit installation required; verify actual guard, not just CSS visibility.
    state={};mock=SimpleNamespace(session_state=state,button=lambda *a,**k:False)
    monkeypatch.setitem(sys.modules,'streamlit',mock)
    details(None,'Closed','test');extended_panel(None,None,None)
    assert not state


def test_extended_ui_all_sections_and_comparison_smoke(monkeypatch):
    """Exercise all chart-building branches; this is not a Streamlit browser test."""
    import bpf_postprocess.ui.cleavage_panel as panel
    from bpf_postprocess.processing.extended_analysis import compare_modifications
    from bpf_postprocess.model import as_table
    ms,i=data();ms=as_table(ms);m=map_uv_ms(ms,i,.125,experiment='e',raw_file='sample_1.raw',confirmed=True)
    r=missed_cleavage(m)
    state={'uv_mc_visible_extended':True}; figs=[]
    class Mock:
        session_state=state
        section='Digestion Quality'
        def radio(self,label,options,**kwargs):return self.section if label=='Extended analysis section' else options[0]
        def columns(self,n):return [self]*n
        def plotly_chart(self,fig,**kwargs):figs.append(fig);fig.to_json()
        def button(self,*a,**k):return False
        def __getattr__(self,k):return lambda *a,**kw:None
    st=Mock();monkeypatch.setitem(sys.modules,'streamlit',st)
    monkeypatch.setattr(panel,'cached',lambda func,*args,**kwargs:func(*args,**kwargs))
    monkeypatch.setattr(panel,'lazy_download',lambda *a,**k:None)
    ds=SimpleNamespace(data=ms,experiments=pd.DataFrame([{'experiment':'e','protein_chains':[{'name':'A','sequence':'GIVEQCCTSICSLYQLENYCG'},{'name':'B','sequence':'FVNQHLCGSHLVEALYLVCGERGFFYTPKTRR'}],'digest_simple_cterm':True,'digest_specificity_cterm':'E'}]))
    panel.cleavage_panel(r)
    for section in ['Digestion Quality','UV–MS Quality','MS Quality','Modifications','Sequence Coverage','Sample Comparison']:
        st.section=section;panel.extended_panel(r,ds,'e')
    summary,dist,samples,groups=compare_cleavage({'reference':r,'test':r},pd.DataFrame({'run':['reference','test'],'sample':['A','B'],'sample_group':['ref','test'],'digest_method':['Glu-C','Glu-C']}))
    panel.comparison_panel(summary,dist,samples,groups,'test')
    panel.modification_comparison_panel({'reference':r,'test':r},'test')
    assert len(figs)>=15
    # Export every chart type used, not just a single synthetic scatter.
    for fig in figs:
        assert panel._plot_bytes(fig,'png').startswith(b'\x89PNG')
