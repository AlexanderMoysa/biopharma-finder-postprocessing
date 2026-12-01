import numpy as np
import pandas as pd
import pytest
from test_uv_ms_mapping import example
from bpf_postprocess.processing.uv_ms_mapping import map_uv_ms,compare_uv_peaks
from bpf_postprocess.processing.uv_comparison import match_uv_ordered,comparison_statistics,replicate_statistics
from bpf_postprocess.project import snapshot_state,save_project,read_project,ProjectSource
from test_csv_importer import CSV_BYTES
from bpf_postprocess.reports.exports import excel_bytes
from bpf_postprocess.ui.uv_comparison_panel import _static_chart


def test_uv_first_noid_and_repeated_id_and_provisional():
    _,_,a=example();_,_,b=example(raw='b.raw',shift=.03,duplicate=True,confirmed=False)
    w,l,u=compare_uv_peaks(a,{'b':b},.06)
    assert l.status.tolist()==['Matched']*3
    assert l.ms_comparison_status.tolist()==['Same main peptide','Same main peptide','MS ID missing']
    assert l.uv_area_ratio.tolist()==[1,1,1]
    assert l.iloc[2].cross_sample_ms_status=='Unconfirmed MS alignment'
    assert not u.shape[0]
    assert comparison_statistics(l)[0].uv_profile_similarity_pct.iloc[0]==pytest.approx(100)


def test_both_directions_existing_bf_id_missed_uv_and_full_ms():
    ms,integ,a=example()
    bms,bi,_=example(raw='b.raw',shift=.03,duplicate=True)
    # Remove peak 1 from target UV and remove its MS records from selected data only.
    bi.data.drop(index=0,inplace=True)
    b=map_uv_ms(bms.loc[bms.rt_min.gt(5.5+.125+.03)],bi,.125,experiment='e',raw_file='b.raw',confirmed=True)
    full=pd.concat([ms,bms],ignore_index=True)
    w,l,u=compare_uv_peaks(a,{'b':b},.06,full_ms=full)
    r=l.query('reference_uv_peak_no==1').iloc[0]
    assert r.status=='Reference only'
    assert r.cross_sample_ms_status=='Same BF ID found'
    assert r.cross_sample_ms_area==pytest.approx(150)
    assert r.cross_sample_ms_component_count==2
    assert r.cross_sample_ms_uv_location=='Outside integrated UV peaks'
    assert pd.isna(r.target_uv_area_pct) and pd.isna(r.delta_uv_area_pct_points)
    assert r.cross_sample_ms_rt_delta_min==pytest.approx(.03)
    _,rev,un=compare_uv_peaks(b,{'a':a},.06,full_ms=full)
    r=un.iloc[0]
    assert r.status=='Target only' and r.cross_sample_ms_status=='Same BF ID found'
    assert r.cross_sample_ms_direction=='Test → Reference'
    assert pd.isna(r.reference_uv_area_pct)
    s,_=comparison_statistics(l)
    assert s.reference_only_count.iloc[0]==1 and s.potential_missed_uv_count.iloc[0]==1
    assert s.tvd_pp.iloc[0]==pytest.approx(100*10/35)
    assert excel_bytes({'Audit':l,'Summary':s}).startswith(b'PK')


def test_same_id_other_rt_or_modification_not_evidence():
    ms,integ,a=example();bms,bi,_=example(raw='b.raw',shift=.03)
    bi.data.drop(index=0,inplace=True)
    bms.loc[bms.component_no.eq(1),'modification']='Oxidation'
    bms.loc[bms.component_no.eq(2),'rt_min']+=1
    b=map_uv_ms(bms,bi,.125,experiment='e',raw_file='b.raw',confirmed=True)
    _,l,_=compare_uv_peaks(a,{'b':b},.06,full_ms=bms)
    assert l.query('reference_uv_peak_no==1').cross_sample_ms_status.iloc[0]=='MS ID not found'


def test_manual_ambiguity_order_and_missing():
    _,_,a=example();_,_,b=example(raw='b.raw')
    r=a.peaks.iloc[:1].copy();t=b.peaks.iloc[:2].copy();t['rt_min']=t.rt_min.astype(float)
    t.loc[t.index[0],'rt_min']=4.98;t.loc[t.index[1],'rt_min']=5.02
    # Remove identity tie-breaker to make truly equal candidates.
    t['main_ms_peptide']='';t['main_peptide_modification']='';t['main_peptide_sequence']=''
    pair=match_uv_ordered(r,t,.06)
    assert pair[1][1]=='Ambiguous UV match'
    assert match_uv_ordered(r,t,.001,manual={1:2})[1]==(2,'Matched','Manual')
    assert match_uv_ordered(r,t,.06,manual={1:None})=={}
    with pytest.raises(ValueError):match_uv_ordered(a.peaks,b.peaks,manual={1:2,2:2})
    with pytest.raises(ValueError):match_uv_ordered(a.peaks,b.peaks,manual={1:2,2:1})


def test_excluded_not_missed_and_group_stats():
    _,_,a=example();_,_,b=example(raw='b.raw',exclusions={2:'manual'});_,_,c=example(raw='c.raw')
    w,l,u=compare_uv_peaks(a,{'b':b,'c':c})
    assert l.query("target_run=='b' and reference_uv_peak_no==2").status.iloc[0]=='Target excluded — review'
    s,m=comparison_statistics(l)
    assert pd.isna(s.loc[s.target_run.eq('b'),'tvd_pp']).all()
    assert s.loc[s.target_run.eq('c'),'tvd_pp'].iloc[0]==pytest.approx(0)
    meta=pd.DataFrame({'target_run':['b','c'],'sample':['test','test'],'sample_group':['TP','TP']})
    sample,group=replicate_statistics(l,meta,{'target_run':'ref','sample':'ref','sample_group':'RP'})
    assert sample.query("sample=='test' and reference_uv_peak_no==1").n_injections.iloc[0]==2
    assert group.query("sample_group=='TP' and reference_uv_peak_no==1").n_samples.iloc[0]==1
    assert pd.isna(group.sd_uv_area_pp).all()
    assert _static_chart(l.loc[l.status.eq('Matched')&l.target_run.eq('c')],'delta','png').startswith(b'\x89PNG')
    assert b'<svg' in _static_chart(l.loc[l.status.eq('Matched')&l.target_run.eq('c')],'correlation','svg')


def test_project_new_settings_roundtrip():
    state={'uv_comparison_manual':{'scope|target':{1:2,3:None}},'uv_map_compare_ms_tol':.04,'uv_map_compare_tol':.06,'uv_map_compare_ambiguity':.005,'uv_cmp_review_visible_x':True,'uv_cmp_review_width':.4,'table_columns_uv_map_wide_x':['reference_uv_peak_no']}
    _,restored,_=read_project(save_project([ProjectSource('ms','x.csv',CSV_BYTES)],snapshot_state(state)))
    assert restored['uv_comparison_manual']==state['uv_comparison_manual']
    assert restored['widgets']['uv_map_compare_ms_tol']==.04
    assert restored['widgets']['uv_cmp_review_width']==.4
    assert restored['widgets']['table_columns_uv_map_wide_x']==['reference_uv_peak_no']
