"""Private reference data: the two selected RAWs from the 6 h BF workbook."""
from pathlib import Path
import pandas as pd
import pytest
from bpf_postprocess.model import as_table
from bpf_postprocess.processing.coverage import ProteinChain, calculate_coverage
from bpf_postprocess.processing.coverage_display import display_regions
from bpf_postprocess.reports.coverage_map import recovery_color

REF = [ProteinChain(1,'A','GIVEQCCTSICSLYQLENYCG'),ProteinChain(2,'B','FVNQHLCGSHLVEALYLVCGERGFFYTPKTRR')]

def reference_rows():
    path=Path(__file__).parent/'fixtures'/'6h_selected_components.csv'
    if not path.exists(): pytest.skip('Private 6h validation data not installed')
    return as_table(pd.read_csv(path).rename(columns={'theoretical_mass_da':'mono_mass_theo_da'}))

@pytest.mark.parametrize('raw,peaks,areas,abundance,bars',[
    ('4197p26_6h_digest_47.raw',[38,33],[64.7,35.3],[29.92,70.08],[9,10]),
    ('4197p26_with_DTT_6h_digest_49.raw',[34,45],[21.7,78.3],[13.20,86.80],[10,13]),
])
def test_bf_6h_reference(raw,peaks,areas,abundance,bars):
    rows=reference_rows()
    run='4197_6h_reduced_non_reduced / '+raw
    r=calculate_coverage(rows,run,REF)
    assert r.quantitation.available
    assert r.summary.number_of_ms_peaks.tolist()==peaks
    assert r.summary.selected_ms_peak_area_pct.round(1).tolist()==areas
    assert r.summary.sequence_coverage_pct.tolist()==[100.,100.]
    assert r.summary.abundance_mol_pct.round(2).tolist()==abundance
    assert r.summary.allocated_ms_area.sum()==pytest.approx(rows.loc[rows.raw_file.eq(raw),'ms_area'].sum())
    reg=display_regions(r)
    assert reg.groupby('chain_number').size().tolist()==bars
    intact=reg.query('chain_number==1 and start==1 and end==21').iloc[0]
    assert intact.abundance_representative_mass_da>4000
    assert not intact.top_k
    assert intact.recovery_pct>0
    assert reg.top_k.sum()==4
    assert set(r.segments.raw_file)=={raw}
    # The reconstructed calculation must be independent of sample-preparation label.
    same=calculate_coverage(rows.assign(preparation='Reduced' if 'DTT' not in raw else 'Non-reduced'),run,REF)
    assert same.summary.abundance_mol_pct.tolist()==pytest.approx(r.summary.abundance_mol_pct.tolist())


def test_mass_filter_does_not_remove_full_length_from_recovery():
    rows=as_table([dict(experiment='x',raw_file='x.raw',preparation='Reduced',identified=True,
        component_no=i,identification=f,ms_area=a,rt_min=i) for i,(f,a) in enumerate([
        ('1:G1-G21/2:F1-R32 = 6058m[3ss]',1000),('1:Q5-E17 = 1489m',100),
        ('2:F1-E13 = 1481m',200),('2:F1-E13/2:F1-E13 = 2961m[1ss]',50)],1)])
    r=calculate_coverage(rows,'x / x.raw',REF)
    assert r.quantitation.available
    reg=display_regions(r).set_index(['chain_number','start','end'])
    assert reg.loc[(1,1,21),'regional_ms_area']==1000
    assert not reg.loc[(1,1,21),'top_k']
    assert reg.loc[(2,1,13),'regional_ms_area']==300
    assert r.summary.allocated_ms_area.sum()==1350
    assert r.summary.abundance_mol_pct.tolist()==pytest.approx([25,75])


def test_combined_coverage_is_union_without_quantitative_pooling():
    from bpf_postprocess.processing.combined_coverage import combine_residue_coverage
    rows=as_table([dict(experiment='x', raw_file=raw, preparation=prep, identified=True,
        component_no=i, identification=f,ms_area=a,rt_min=i) for i,(raw,prep,f,a) in enumerate([
        ('a.raw','Reduced','1:G1-E4 = 416m',100),
        ('b.raw','Non-reduced','1:Q5-E17 = 1489m',500),
        ('excluded.raw','Reduced','1:N18-G21 = 455m',5000)],1)])
    reports=[calculate_coverage(rows,'x / '+raw,REF) for raw in ['a.raw','b.raw']]
    summary,residues=combine_residue_coverage(reports)
    assert summary.covered_residues.tolist()==[17,0]
    assert summary.combined_sequence_coverage_pct.tolist()==pytest.approx([1700/21,0])
    assert 'ms_area' not in summary.columns and 'abundance_mol_pct' not in summary.columns
    assert residues.query('chain_number==1 and position==18').covered.iloc[0] == False
    assert residues.query('chain_number==1 and position==1').covered_raw_files.iloc[0]=='a.raw'
    with pytest.raises(ValueError,match='twice'):
        combine_residue_coverage([reports[0],reports[0]])

@pytest.mark.parametrize('raw,colors',[
    ('4197p26_6h_digest_47.raw', {(1,1,21):'#ff8080',(1,1,17):'#ffc080',(1,5,17):'#ff8080',
        (1,18,21):'#ff8080',(2,1,32):'#ff8080',(2,1,13):'#ff8080',(2,14,21):'#ff8080',(2,22,32):'#ff8080'}),
    ('4197p26_with_DTT_6h_digest_49.raw', {(1,1,21):'#ffffff',(1,1,17):'#ffffff',(1,1,4):'#ff8080',
        (1,5,17):'#ff8080',(1,18,21):'#ffc080',(1,13,17):'#809fff',(2,1,32):'#ffffff',
        (2,1,13):'#ff8080',(2,14,21):'#ffc080',(2,22,32):'#ff8080',(2,24,32):'#a0a0a0'}),
])
def test_6h_major_recovery_color_classes(raw,colors):
    r=calculate_coverage(reference_rows(),'4197_6h_reduced_non_reduced / '+raw,REF)
    reg=display_regions(r).set_index(['chain_number','start','end'])
    for pos,color in colors.items():
        assert recovery_color(reg.loc[pos,'recovery_pct'])==color
