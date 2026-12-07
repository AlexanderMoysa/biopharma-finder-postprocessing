import numpy as np
import pandas as pd
import pytest
from bpf_postprocess.model import as_table
from bpf_postprocess.processing.replicate_comparison import ms_observations,summarize_replicates,reference_matrix,uv_observations,ss_observations
from bpf_postprocess.processing.detailed_comparison import run_catalog
from bpf_postprocess.reports.exports import excel_bytes
from bpf_postprocess.project import snapshot_state


def data():
    # Two independent samples in A, one with three technical injections.
    # A1 mean 10%, A2 90%: group mean 50%, not injection-weighted 30%.
    records=[]
    for raw,sample,group,p,q in [('a1','A1','A',1,9),('a2','A1','A',10,90),('a3','A1','A',100,900),('a4','A2','A',9,1),('b1','B1','B',5,5),('b2','B2','B',None,10),('b3','B3','B',0,10)]:
        for i,(ident,area) in enumerate([('P',p),('Q',q),('NoID',999999),('negative',-1)],1):
            if area is not None:records.append(dict(experiment='e',raw_file=raw,sample=sample,sample_group=group,preparation='Reduced',component_no=i,identification=ident,identified=ident!='NoID',ms_area=area))
    return as_table(records)


def test_normalize_before_equal_sample_weighting_and_missing():
    frame=data(); a=ms_observations(frame); catalog=run_catalog(frame)
    assert set(a.feature)=={'P','Q'}
    assert a.query("run=='e / a1' and feature=='P'").relative_ms_area_pct.iloc[0]==10
    r=summarize_replicates(a.assign(value=a.relative_ms_area_pct),catalog,'Group means')
    s=r.statistics.query("feature=='P'").set_index('entity')
    assert s.loc['A','mean']==50 and s.loc['A','n']==2 and s.loc['A','n_runs']==4
    assert s.loc['A','sd']==pytest.approx(np.sqrt(3200))
    assert s.loc['B','mean']==25 and s.loc['B','n']==2 and s.loc['B','n_expected']==3
    assert s.loc['B','n_positive_runs']==1 and s.loc['B','n_runs']==2
    assert s.loc['B','observed_run_pct']==pytest.approx(200/3)
    w=reference_matrix(r,'A').set_index('feature')
    assert w.loc['P','Delta mean | B']==-25 and w.loc['P','Fold | B']==.5
    assert w.loc['P','Change (%) | B']==-50
    assert excel_bytes({'Comparison':w.reset_index(),'Units':r.units,'Audit':r.observations}).startswith(b'PK')


def test_sample_means_and_invalid_prep():
    frame=data();a=ms_observations(frame);m=run_catalog(frame)
    r=summarize_replicates(a.assign(value=a.relative_ms_area_pct),m,'Sample means')
    p=r.statistics.query("feature=='P'").set_index('entity')
    assert p.loc['A1','n']==3 and p.loc['A1','mean']==10 and p.loc['A1','sd']==0
    assert pd.isna(p.loc['A2','sd']) and pd.isna(p.loc['B2','mean'])
    assert p.loc['B2','n']==0 and p.loc['B2','n_expected']==1
    assert p.loc['B3','mean']==0 and pd.isna(p.loc['B3','rsd_pct'])
    assert pd.isna(reference_matrix(r,'B3').set_index('feature').loc['P','Fold | A1'])
    m.loc[0,'preparation']='Non-reduced'
    with pytest.raises(ValueError,match='preparation'):summarize_replicates(a,m,'Group means')


def test_empty_groups_and_zero_denominator():
    f=data();m=run_catalog(f);m['sample_group']='';a=ms_observations(f)
    assert summarize_replicates(a,m,'Group means').statistics.empty
    f=f.loc[f.identified].copy();f['ms_area']=0
    a=ms_observations(f);assert a.relative_ms_area_pct.isna().all()
    r=summarize_replicates(a.assign(value=a.relative_ms_area_pct),run_catalog(f),'Sample means')
    assert r.statistics['mean'].isna().all() and r.statistics.n.eq(0).all()


def test_uv_reference_and_missing_peak():
    from test_uv_ms_mapping import example
    from bpf_postprocess.processing.uv_ms_mapping import compare_uv_peaks,map_uv_ms
    _,_,a=example();ms,integ,b=example(raw='b.raw');integ.data.drop(index=0,inplace=True)
    b=map_uv_ms(ms,integ,.125,experiment='e',raw_file='b.raw',confirmed=True)
    _,long,_=compare_uv_peaks(a,{'target':b},.06)
    o=uv_observations(long,'ref');assert o.run.eq('ref').sum()==3
    assert not o.loc[o.run.eq('target'),'feature'].str.startswith('UV peak 1').any()
    m=pd.DataFrame([dict(run=x,sample=x,sample_group='G',preparation='Non-reduced') for x in ('ref','target')])
    r=summarize_replicates(o,m,'Group means');p=r.statistics.loc[r.statistics.feature.str.startswith('UV peak 1')].iloc[0]
    assert p.n==1 and p.n_expected==2 and pd.isna(p.sd)


def test_ss_metrics_undefined_not_zero_and_real_plot():
    from test_v0423_disulfide import CHAINS,BONDS,inputs
    from bpf_postprocess.processing.disulfide import analyze_pair
    from bpf_postprocess.ui.replicate_panel import replicate_figure
    n,r=inputs();result=analyze_pair(n,r,CHAINS,BONDS)
    stats=pd.concat([result.statistics.assign(pair_experiment=x) for x in ('1','2','3')]);comp=pd.concat([result.complexes.assign(pair_experiment=x) for x in ('1','2','3')])
    m=pd.DataFrame([dict(run=x,sample=x,sample_group='G',preparation='Non-reduced') for x in ('1','2','3')])
    o=ss_observations(stats,comp,'Non-native SS metrics (%)');s=summarize_replicates(o,m,'Group means');uv=s.statistics.query("feature=='Non-native dominant included UV Area (%)'").iloc[0]
    assert uv.n==0 and uv.n_expected==3 and pd.isna(uv['mean'])
    o=ss_observations(stats,comp,'SS peptide relative MS Area (%)');s=summarize_replicates(o,m,'Group means');f=s.statistics.feature.iloc[0]
    fig=replicate_figure(s,[f],'SS peptide relative MS Area (%)')
    assert len(fig.data[1].y)==3 and np.allclose(fig.data[1].y,s.units.query('feature==@f').value)
    from bpf_postprocess.reports.replicate_figures import replicate_figure_bytes
    assert replicate_figure_bytes(s,[f],'SS peptide relative MS Area (%)','png').startswith(b'\x89PNG')
    assert b'<svg' in replicate_figure_bytes(s,[f],'SS peptide relative MS Area (%)','svg')
    assert snapshot_state({'rep_cmp_level_ms':'Group means'})['widgets']['rep_cmp_level_ms']=='Group means'


def test_two_batches_three_independent_replicates_and_reference_included():
    records=[]
    for batch,values in [('5349',[24,25,26]),('5350',[27,28,29])]:
        for i,v in enumerate(values,1):
            for prep in ['Reduced','Non-reduced']:
                for c,(feature,area) in enumerate([('P',v*(10**i)),('Q',(100-v)*(10**i))],1):
                    records.append(dict(experiment=f'{batch}_{i}',raw_file=f'{prep}_{i}.raw',sample=f'{batch}_{i}',sample_group=batch,preparation=prep,replicate=str(i),component_no=c,identification=feature,identified=True,ms_area=area))
    frame=as_table(records)
    for prep in ('Reduced','Non-reduced'):
        f=frame.loc[frame.preparation.eq(prep)];m=run_catalog(f);a=ms_observations(f)
        r=summarize_replicates(a.assign(value=a.relative_ms_area_pct),m,'Group means')
        p=r.statistics.query("feature=='P'").set_index('entity')
        assert p.n.tolist()==[3,3] and p.n_expected.tolist()==[3,3]
        assert p['mean'].tolist()==[25,28] and p.sd.tolist()==[1,1]
        w=reference_matrix(r,'5349').set_index('feature')
        assert w.loc['P','Delta mean | 5350']==3 and w.loc['P','Fold | 5350']==pytest.approx(1.12)
