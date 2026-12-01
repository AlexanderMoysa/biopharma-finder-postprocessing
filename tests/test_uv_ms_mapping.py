import os
from pathlib import Path
import pandas as pd
import numpy as np
import pytest
from bpf_postprocess.importers.uv_chromatogram_importer import UVData,read_uv_chromatogram
from bpf_postprocess.processing.uv_ms_mapping import map_uv_ms,association_statistics,compare_uv_peaks_legacy,short_label
from bpf_postprocess.processing.peptide_selection import apply_peptide_exclusions
from bpf_postprocess.reports.uv_ms_figures import chromatogram_bytes,statistics_bytes,chromatogram_plot
from bpf_postprocess.reports.exports import excel_bytes


def example(raw='sample_1.raw', shift=0, confirmed=True, duplicate=False, exclusions=None):
    p=pd.DataFrame({'peak_no':[1,2,3], 'peak_name':['','',''], 'rt_min':[5,6,7], 'rt_start_min':[4.9,5.5,6.9], 'rt_stop_min':[5.5,6.1,7.1], 'area_mau_min':[10.,20.,5.], 'height_mau':[100.,200.,50.], 'relative_area_pct':[100/3.5,200/3.5,50/3.5], 'peak_width_min':[.6,.6,.2]})
    p[['rt_min','rt_start_min','rt_stop_min']]+=shift
    integ=UVData('integration:a','x.xls','sample','UV_VIS_1',214,{},p)
    rows=[(1,5,100,True,'1:G1-E4 = 416.2271m','None'),(2,5.03,50,True,'1:G1-E4 = 416.2271m','None'),(3,5.01,10,True,'1:G1-E4 = 416.2271m(Na+)','Na+'),(4,5.08,20,False,'',''),(5,5.5,25,True,'2:A1-A2 = 160.1m','None'),(6,7,0,True,'x','None'),(7,8,4,True,'outside','None'),(8,np.nan,1,True,'missing','None')]
    if duplicate: rows.append((9,7,100,True,'1:G1-E4 = 416.2271m','None'))
    ms=pd.DataFrame(rows,columns=['component_no','rt_min','ms_area','identified','identification','modification']).assign(experiment='e',raw_file=raw,peptide_sequence='AA',site='',positions='1-2',protein='A',confidence_pct=99)
    ms['rt_min']+=.125+shift; ms['rt_start_min']=ms.rt_min-.03; ms['rt_stop_min']=ms.rt_min+.03
    return ms,integ,map_uv_ms(ms,integ,.125,experiment='e',raw_file=raw,confirmed=confirmed,exclusions=exclusions)


def test_mapping_preserves_data_and_selection():
    ms,integ,m=example(); original=ms.copy(deep=True); p=m.peaks.set_index('peak_no')
    assert p.loc[1,'main_ms_peptide']=='1:G1-E4 = 416.2271m'
    assert p.loc[1,'main_peptide_ms_area_pct']==pytest.approx(150/180*100)
    assert p.loc[1,'identified_peptide_count']==2
    assert p.loc[2,'main_ms_peptide']=='2:A1-A2 = 160.1m' # exact shared endpoint assigned once
    assert p.loc[3,'association_status']=='No selected MS signal'
    assert set(m.unassigned.assignment_status)=={'No positive MS area','Outside integrated UV peaks','Missing MS RT'}
    assert len(m.components)+len(m.unassigned)==len(ms)
    assert m.components.component_no.is_unique
    assert m.components.uv_rt_min.notna().all()
    assert m.components.groupby('uv_peak_no').relative_ms_area_within_uv_pct.sum().tolist()==pytest.approx([100,100])
    selected=apply_peptide_exclusions(ms,{'1:G1-E4 = 416.2271m'})
    new=map_uv_ms(selected,integ,.125,experiment='e',raw_file='sample_1.raw')
    assert not new.components.identification.eq('1:G1-E4 = 416.2271m').any()
    pd.testing.assert_frame_equal(ms,original)
    assert short_label('1:Q5-E17/2:F1-E13 = 2967.3024m[2ss]')=='1:Q5-E17/2:F1-E13[2ss]'


def test_exclusion_only_changes_uv_percentages():
    _,_,a=example(); _,_,b=example(exclusions={2:'Reagent candidate'})
    assert b.peaks.recalculated_uv_area_pct.sum()==pytest.approx(100)
    assert pd.isna(b.peaks.loc[b.peaks.peak_no.eq(2),'recalculated_uv_area_pct']).all()
    assert a.peaks.area_mau_min.tolist()==b.peaks.area_mau_min.tolist()
    assert a.components.ms_area.tolist()==b.components.ms_area.tolist()
    assert association_statistics(b.peaks).peak_count.sum()==3
    assert association_statistics(b.peaks).included_uv_area_pct.sum()==pytest.approx(100)


def test_overlapping_windows_and_wrong_raw():
    ms,i,_=example(); i.data.loc[i.data.peak_no.eq(2),'rt_start_min']=5.0
    m=map_uv_ms(ms,i,.125,experiment='e',raw_file='sample_1.raw')
    assert 'Ambiguous overlapping UV windows' in m.unassigned.assignment_status.tolist()
    with pytest.raises(ValueError): map_uv_ms(ms,i,.125,experiment='e',raw_file='wrong.raw')
    with pytest.raises(ValueError): map_uv_ms(ms,i,None,experiment='e',raw_file='sample_1.raw')


def test_comparison_unique_identity_only():
    _,_,a=example(); _,_,b=example(raw='target.raw',shift=.03); _,_,c=example(raw='ambiguous.raw',duplicate=True); _,_,d=example(raw='provisional.raw',confirmed=False)
    wide,long,unmatched=compare_uv_peaks_legacy(a,{'b':b,'c':c,'d':d},.1)
    assert len(wide)==3 and len(long)==9
    assert long.query("target_run=='b'").status.tolist()==['Matched','Matched','No reference MS identification']
    assert long.query("target_run=='c' and reference_uv_peak_no==1").status.iloc[0]=='Ambiguous target peptide'
    assert long.query("target_run=='d' and reference_uv_peak_no==1").status.iloc[0]=='Provisional alignment'
    assert long.loc[long.status.ne('Matched'),'uv_area_ratio'].isna().all()
    assert set(unmatched.comparison_run)=={'b','c','d'}
    assert long.query("target_run=='b' and status=='Matched'").uv_area_ratio.tolist()==[1,1]


def test_render_and_export():
    _,_,m=example(); t=np.linspace(0,10,1001); trace=UVData('trace:a','x.txt','sample','UV_VIS_1',214,{},pd.DataFrame({'time_min':t,'signal_mau':np.exp(-((t-5)/.05)**2)}))
    assert chromatogram_bytes(trace,m.peaks).startswith(b'\x89PNG')
    assert b'<svg' in chromatogram_bytes(trace,m.peaks,ext='svg')
    assert statistics_bytes(association_statistics(m.peaks)).startswith(b'\x89PNG')
    assert len(chromatogram_plot(trace,m.peaks).layout.annotations)==3
    assert excel_bytes({'UV_Peak_Summary':m.peaks,'Components':m.components}).startswith(b'PK')


def test_original_6h_uv_ms():
    folder=os.getenv('BPF_TEST_UV_DIR')
    if not folder: pytest.skip('Set BPF_TEST_UV_DIR')
    pytest.importorskip('xlrd')
    from bpf_postprocess.importers.loader import load_files
    from bpf_postprocess.importers.uv_integration_importer import read_uv_integration
    from bpf_postprocess.processing.rt_alignment import estimate_delay
    folder=Path(folder); ds=load_files([folder/'4197_6h_reduced_non_reduced_peptide.resultsbpf'])
    for fname,raw,expected,n in [('6.txt','4197p26_6h_digest_47.raw',{1:'2:R22-R32',2:'1:G1-E4',7:'1:N18-G21/2:A14-E21[1ss]',8:'1:Q5-E17/2:F1-E13[2ss]'},13),('8.txt','4197p26_with_DTT_6h_digest_49.raw',{1:'1:N18-G21',3:'2:R22-R32',5:'1:G1-E4',7:'2:F1-E13',8:'2:A14-E21',9:'1:Q5-E17'},11)]:
        trace=read_uv_chromatogram((folder/fname).read_bytes(),fname); filename=trace.sample_name+'.xls'; integ=read_uv_integration((folder/filename).read_bytes(),filename)
        ms=ds.data.loc[ds.data.raw_file.eq(raw)]; delay=estimate_delay(ms,trace).delay_min
        ms=ms.loc[~ms.identified|ms.confidence_pct.ge(90)]
        m=map_uv_ms(ms,integ,delay,experiment=ms.experiment.iloc[0],raw_file=raw,confirmed=True,trace=trace)
        assert len(m.peaks)==n
        for k,v in expected.items(): assert short_label(m.peaks.set_index('peak_no').at[k,'main_ms_peptide'])==v
