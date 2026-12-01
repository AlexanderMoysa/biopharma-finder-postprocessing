import numpy as np
import pandas as pd
import pytest
from pathlib import Path
from bpf_postprocess.model import as_table
from bpf_postprocess.processing.coverage import ProteinChain
from bpf_postprocess.processing.disulfide import validate_expected,possible_pairings,regions_for,classify,analyze_pair,cysteines
from bpf_postprocess.processing.uv_ms_mapping import map_uv_ms
from bpf_postprocess.reports.disulfide_figures import cysteine_map,overlay_data,overlay_plot,overlay_bytes
from bpf_postprocess.reports.adaptive_chromatogram import adaptive_chromatogram_html
from bpf_postprocess.project import save_project,read_project,ProjectSource,snapshot_state
from test_csv_importer import CSV_BYTES
from test_uv_ms_mapping import example,UVData

CHAINS=[ProteinChain(1,'A','GIVEQCCTSICSLYQLENYCG'),ProteinChain(2,'B','FVNQHLCGSHLVEALYLVCGERGFFYTPKTRR')]
BONDS=[((1,6),(1,11)),((1,7),(2,7)),((1,20),(2,19))]

def row(i,raw,feature,sequence,mod,rt,area,mass):
    return dict(experiment='e',raw_file=raw,component_no=i,identified=True,identification=feature,peptide_sequence=sequence,modification=mod,rt_min=rt,ms_area=area,mono_mass_da=mass,confidence_pct=99,id_type='MS2')

def inputs():
    a=as_table([
        row(1,'nr.raw','1:N18-G21/2:A14-E21 = 1319.5526m[1ss]','NYCG/ALYLVCGE','1ss',5.01,100,1319.5526),
        row(2,'nr.raw','1:Q5-E17/2:F1-E13 = 2967.3024m[2ss]','QCCTSICSLYQLE/FVNQHLCGSHLVE','2ss',5.04,200,2967.3024),
        row(3,'nr.raw','1:N18-G21/2:F1-E13 = 1934.8404m[1ss]','NYCG/FVNQHLCGSHLVE','1ss',6.01,10,1934.8404),
        row(4,'nr.raw','1:N18-G21/1:N18-G21 = 908.2793m[1ss]','NYCG/NYCG','1ss',6.02,5,908.2793),
        row(5,'nr.raw','1:Q5-E17/2:F1-E13 = 2967.3024m[2ss]','QCCTSICSLYQLE/FVNQHLCGSHLVE','2ss',6.03,20,2967.3024),
    ])
    b=as_table([
        row(1,'r.raw','1:N18-G21 = 455.1475m','NYCG','None',5.02,50,455.147475),
        row(2,'r.raw','2:A14-E21 = 866.4208m','ALYLVCGE','None',5.10,60,866.42077506446),
        row(3,'r.raw','1:Q5-E17 = 1489.6256m','QCCTSICSLYQLE','None',6.01,200,1489.6256),
        row(4,'r.raw','2:F1-E13 = 1481.7085m','FVNQHLCGSHLVE','None',6.02,100,1481.7085),
        row(5,'r.raw','1:N18-G21/2:A14-E21 = 1319.5526m[1ss]','NYCG/ALYLVCGE','1ss',5.08,1,1319.5526),
        row(6,'r.raw','1:N18-G21 = 455.1475m(GasPhase-y2)','NYCG','GasPhase-y2',5.02,500,180),
    ])
    return a,b

def test_expected_validation_and_ambiguous_pairing():
    assert len(cysteines(CHAINS))==6
    assert len(validate_expected(CHAINS,BONDS))==3
    with pytest.raises(ValueError):validate_expected(CHAINS,[BONDS[0],((1,6),(2,7))])
    with pytest.raises(ValueError):validate_expected(CHAINS,[((1,5),(2,7))])
    a,_=inputs(); regs,seqs=regions_for(a.iloc[1],CHAINS)
    sol,complete=possible_pairings(regs,seqs,2)
    assert complete and len(sol)==3
    c=classify(regs,seqs,2,validate_expected(CHAINS,BONDS))
    assert c['native_possible'] and not c['forced'] and 'ambiguous' in c['status']
    assert not possible_pairings(regs,seqs,2,limit=1)[1]

def test_pair_analysis_and_mass_balance_without_raw_data():
    a,b=inputs(); result=analyze_pair(a,b,CHAINS,BONDS)
    c=result.complexes
    assert len(c)==5 and c.nr_ms_area.sum()==335 and c.nr_ss_ms_area_pct.sum()==pytest.approx(100)
    assert len(result.residual)==1
    assert c.connectivity_status.str.contains('Unique native-compatible').sum()==1
    assert c.connectivity_status.str.contains('Unique non-native').sum()==1
    assert c.connectivity_status.str.contains('Possible intermolecular').sum()==1
    native=c.loc[c.connectivity_status.str.contains('Unique native-compatible')].iloc[0]
    assert native.mass_balance_error_ppm==pytest.approx(0,abs=.00001)
    assert native.reduced_same_ss_id_area==1
    assert result.coverage.status.tolist().count('Uniquely inferred')==1
    assert result.coverage.status.tolist().count('Compatible candidate only')==2
    assert result.constituents.loc[result.constituents.sequence.eq('NYCG'),'reduced_component_count'].eq(1).all()
    assert c.nr_uv_area_pct.isna().all()
    assert pd.isna(result.statistics.set_index('metric').loc['NR associated included UV Area (%)','value'])
    with pytest.raises(ValueError):analyze_pair(a,a,CHAINS,BONDS)

def test_intrapeptide_and_no_false_localization():
    a,b=inputs(); a=a.iloc[:1].copy(); a.loc[a.index[0],['identification','peptide_sequence','modification']]=['1:Q5-E17[1ss]','QCCTSICSLYQLE','1ss']
    result=analyze_pair(a,b,CHAINS,BONDS)
    assert result.complexes.iloc[0].possible_connectivity_count==3
    assert not result.complexes.iloc[0].unique_inferred_bonds
    a.loc[a.index[0],'peptide_sequence']='WRONG'
    assert 'Insufficient evidence' in analyze_pair(a,b,CHAINS,BONDS).complexes.iloc[0].connectivity_status
    empty=analyze_pair(a.iloc[:0],b,CHAINS,BONDS)
    assert empty.complexes.empty and empty.coverage.status.eq('Not observed').all()

def test_uv_area_dedup_and_overlay_exports():
    a,b=inputs(); _,integ,_=example();
    a['rt_min']=integ.data.rt_min.iloc[0]+.125;b['rt_min']=integ.data.rt_min.iloc[1]+.125
    x=np.linspace(0,10,1001); trace=UVData('trace:a','x.txt','sample','UV_VIS_1',214,{},pd.DataFrame({'time_min':x,'signal_mau':100*np.exp(-((x-5)/.15)**2)}))
    nm=map_uv_ms(a,integ,.125,experiment='e',raw_file='nr.raw',confirmed=True,trace=trace)
    rm=map_uv_ms(b,integ,.125,experiment='e',raw_file='r.raw',confirmed=True,trace=trace)
    res=analyze_pair(a,b,CHAINS,BONDS,nr_uv=nm,reduced_uv=rm)
    metrics=res.statistics.set_index('metric').value
    assert metrics['NR associated included UV Area (%)']==pytest.approx(nm.peaks.recalculated_uv_area_pct.iloc[0])
    assert metrics['Reduced constituent associated included UV Area (%)']==pytest.approx(rm.peaks.recalculated_uv_area_pct.iloc[1])
    assert res.complexes.nr_uv_peak_numbers.nunique()==1
    series=overlay_data(trace,trace,nm,rm,res.complexes,res.constituents,res.residual)
    assert len(series[0][1])==1 and len(series[1][1])==1
    fig=overlay_plot(series)
    assert len(fig.layout.meta['adaptive_peak_labels']['peaks'])==2
    assert 'plotly_relayout' in adaptive_chromatogram_html(fig)
    assert overlay_bytes(series).startswith(b'\x89PNG')
    assert b'<svg' in overlay_bytes(series,'svg')
    assert len(cysteine_map(CHAINS,BONDS).data)==6

def test_project_state_roundtrip_and_navigation_contract():
    state={'ss_expected_structures':{'sig':{'bonds':BONDS,'confirmed':True,'source_note':'manual'}},'ss_workspace_open':True,'ss_analysis_signature':'sig','ss_experiments_sig':['e'],'ss_nr_sig':'nr.raw','ss_overlay_axes_sig_rt_lo':5.,'table_columns_ss_Complexes_sig':['identification']}
    _,restored,_=read_project(save_project([ProjectSource('ms','x.csv',CSV_BYTES)],snapshot_state(state)))
    assert restored['ss_expected_structures']==state['ss_expected_structures']
    assert restored['widgets']['ss_experiments_sig']==['e'] and restored['widgets']['ss_overlay_axes_sig_rt_lo']==5
    assert restored['widgets']['table_columns_ss_Complexes_sig']==['identification']
    app=(Path(__file__).parents[1]/'src/bpf_postprocess/ui/app.py').read_text()
    assert app.count('on_click=open_disulfide')==2 and 'disulfide_page(dataset)' in app
    from bpf_postprocess.ui.section_styles import section_css
    css=section_css();assert '.st-key-section_project' in css and '#ec4899' in css
