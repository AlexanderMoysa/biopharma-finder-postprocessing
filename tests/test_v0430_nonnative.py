import pandas as pd
import pytest
from bpf_postprocess.model import as_table
from bpf_postprocess.processing.disulfide import analyze_pair, classify, regions_for, validate_expected
from bpf_postprocess.processing.ss_statistics import REQUIRED, NATIVE, AMBIG, NON_NATIVE, UNKNOWN, NO_SS, MIXED, compare_bonds
from bpf_postprocess.processing.uv_ms_mapping import map_uv_ms
from bpf_postprocess.reports.exports import excel_bytes
from bpf_postprocess.project import snapshot_state
from test_v0423_disulfide import CHAINS, BONDS, inputs, row
from test_uv_ms_mapping import example


def homodimer(i=6,rt=5.1,area=25):
    return row(i,'nr.raw','2:F1-E13/2:F1-E13[1ss]','FVNQHLCGSHLVE/FVNQHLCGSHLVE','1ss',rt,area,2960.)


def test_b7_b7_is_required_despite_repeated_peptides():
    nr,red=inputs();nr=pd.concat([nr,as_table([homodimer()])],ignore_index=True)
    res=analyze_pair(nr,red,CHAINS,BONDS)
    r=res.complexes.loc[res.complexes.identification.eq(homodimer()['identification'])].iloc[0]
    assert r.repeated_residue_occurrences and r.non_native_required
    assert r.nonnative_category==NON_NATIVE and r.required_non_native_bonds=='2:C7–2:C7'
    assert r.connectivity_status=='Possible intermolecular complex'
    assert res.coverage.status.tolist().count('Uniquely inferred')==1
    assert res.coverage.status.tolist().count('Compatible candidate only')==2
    b=res.nonnative_bonds.query("bond=='2:C7–2:C7'")
    assert b.evidence.tolist()==['Required specific bond']
    assert b.nr_ms_area.iloc[0]==25
    s=res.connectivity_summary
    assert s.complex_count.sum()==6 and s.ms_area.sum()==360
    assert s.ss_ms_area_pct.sum()==pytest.approx(100)
    assert s.loc[s.category.isin(REQUIRED),'ms_area'].sum()==40


def test_ambiguous_native_candidate_not_non_native_required():
    nr,red=inputs();res=analyze_pair(nr,red,CHAINS,BONDS)
    native=res.complexes.loc[res.complexes.nonnative_category.eq(AMBIG)]
    assert len(native)==2 and not native.non_native_required.any()
    assert native.candidate_non_native_bonds.str.len().gt(0).all()
    b=res.nonnative_bonds.loc[res.nonnative_bonds.complex_no.isin(native.complex_no)]
    assert b.evidence.eq('Candidate only').all()


def test_non_native_required_ambiguous_and_unknown():
    nr,red=inputs();nr=nr.iloc[:1].copy()
    nr.loc[nr.index[0],['identification','peptide_sequence','modification']]=['1:Q5-E17/2:A14-E21[1ss]','QCCTSICSLYQLE/ALYLVCGE','1ss']
    r=analyze_pair(nr,red,CHAINS,BONDS)
    assert r.complexes.non_native_required.all() and r.complexes.possible_connectivity_count.iloc[0]==3
    assert r.complexes.required_non_native_bonds.iloc[0]==''
    assert r.nonnative_bonds.evidence.eq('Candidate only').all()
    nr.loc[nr.index[0],'peptide_sequence']='WRONG'
    r=analyze_pair(nr,red,CHAINS,BONDS)
    assert r.complexes.nonnative_category.iloc[0]==UNKNOWN and r.nonnative_bonds.empty


def test_uv_minor_nonnative_not_full_uv_area_and_threshold():
    _,red=inputs();_,integ,_=example(); rt=integ.data.rt_min.iloc[0]+.125
    nr=as_table([homodimer(rt=rt,area=1),row(7,'nr.raw','2:R22-R32','RGFFYTPKTRR','None',rt,99,1340.)])
    m=map_uv_ms(nr,integ,.125,experiment='e',raw_file='nr.raw',confirmed=True)
    r=analyze_pair(nr,red,CHAINS,BONDS,nr_uv=m)
    assert r.uv_connectivity.iloc[0].category==NO_SS
    stat=r.statistics.set_index('metric').value
    assert stat['NR associated included UV Area (%)']>0
    assert stat['Non-native dominant included UV Area (%)']==0
    assert stat['Non-native required fraction of identified MS Area (%)']==pytest.approx(1)
    nr.loc[nr.component_no.eq(6),'ms_area']=200
    m=map_uv_ms(nr,integ,.125,experiment='e',raw_file='nr.raw',confirmed=True)
    r=analyze_pair(nr,red,CHAINS,BONDS,nr_uv=m)
    assert r.uv_connectivity.iloc[0].category==NON_NATIVE
    assert r.uv_connectivity_summary.uv_area_pct.sum()==pytest.approx(100)
    assert r.statistics.set_index('metric').value['Non-native dominant included UV Area (%)']==pytest.approx(m.peaks.recalculated_uv_area_pct.iloc[0])
    assert analyze_pair(nr,red,CHAINS,BONDS,nr_uv=m,dominance_threshold=90).uv_connectivity.iloc[0].category==MIXED


def test_empty_and_no_uv_and_bond_comparison():
    nr,red=inputs();r=analyze_pair(nr,red,CHAINS,BONDS)
    assert pd.isna(r.statistics.set_index('metric').value['Non-native dominant included UV Area (%)'])
    empty=analyze_pair(nr.iloc[:0],red,CHAINS,BONDS)
    assert empty.nonnative_bonds.empty and empty.connectivity_summary.ss_ms_area_pct.isna().all()
    b=pd.concat([r.nonnative_bonds.assign(pair_experiment='6h'),r.nonnative_bonds.assign(pair_experiment='24h')])
    cmp=compare_bonds(b)
    assert set(cmp.pair_experiment)=={'6h','24h'}
    assert excel_bytes({'NN_Bonds':cmp,'NN_MS':r.connectivity_summary,'NN_UV':r.uv_connectivity_summary}).startswith(b'PK')
    assert snapshot_state({'ss_uv_dominance_threshold':75.})['widgets']['ss_uv_dominance_threshold']==75
