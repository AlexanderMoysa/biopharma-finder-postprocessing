"""Synthetic screenshot-shaped regression; not the original 47 selected peaks."""
import pandas as pd
import pytest
from bpf_postprocess.model import as_table
from bpf_postprocess.processing.coverage import ProteinChain, calculate_coverage, default_mapping_proteins
from bpf_postprocess.processing.coverage_display import display_regions
from bpf_postprocess.reports.coverage_map import report_tables

REFS = [ProteinChain(1,'A','GIVEQCCTSICSLYQLENYCG'),
        ProteinChain(2,'B','FVNQHLCGSHLVEALYLVCGERGFFYTPKTRR'),
        ProteinChain(3,'GluC','A'*266)]  # synthetic enzyme sequence, exact length from screenshot
RUN = 'reference / nr.raw'


def screenshot_shaped_rows():
    # 18 linked components, 4 A-only, 21 B-only, 4 enzyme components.
    # Areas constructed to reproduce rounded screenshot summary, NOT real peak areas.
    rows=[]
    def add(n, feature, area, rt):
        for _ in range(n):
            rows.append(dict(experiment='reference',raw_file='nr.raw',preparation='Non-reduced',
                identified=True,component_no=len(rows)+1,identification=feature,ms_area=area/n,
                rt_min=rt,confidence_pct=99))
    add(8,'1:Q5-E17/2:F1-E13 = 2967m[2ss]',400,7.6)
    add(6,'1:N18-G21/2:A14-E21 = 1319m[1ss]',200,7.3)
    add(4,'1:G1-G21/2:F1-R32 = 6058m[3ss]',60.4,8.9)
    add(4,'1:G1-E17 = 1887m',2.6,8.0)
    add(21,'2:R22-R32 = 1427m',335.4,2.9)
    add(1,'3:A82-A89 = 800m',0.3,2.0)
    add(2,'3:A92-A108 = 1700m',0.9,5.7)
    add(1,'3:A144-A154 = 1100m',0.4,1.8)
    return as_table(rows)


def test_screenshot_shaped_summary_primary_owner_and_coverage():
    rows = screenshot_shaped_rows()
    r = calculate_coverage(rows,RUN,REFS)
    assert r.summary.number_of_ms_peaks.tolist() == [22,21,4]
    assert r.summary.number_of_ms_peaks.sum() == len(rows) == 47
    assert r.summary.allocated_ms_area.sum() == pytest.approx(rows.ms_area.sum())
    assert r.summary.selected_ms_peak_area_pct.round(1).tolist() == [66.3,33.5,0.2]
    assert r.summary.sequence_coverage_pct.round(1).tolist() == [100,100,13.5]
    assert r.summary.covered_residues.tolist() == [21,32,36]
    reg = display_regions(r).set_index(['chain_number','start','end'])
    assert reg.loc[(1,5,17),'regional_ms_area'] == pytest.approx(400)
    assert reg.loc[(2,1,13),'regional_ms_area'] == pytest.approx(400)
    assert r.peptides.query('original_chain_count == 2').summary_owner_chain.eq(1).all()


def test_default_target_and_scope_recomputes_all_exports():
    assert default_mapping_proteins(REFS) == [1,2]
    assert default_mapping_proteins([ProteinChain(1,'Glucagon','AAA'),ProteinChain(2,'Glu-C','AAA'),ProteinChain(3,'Trypsin','AAA')]) == [1]
    rows=screenshot_shaped_rows()
    full=calculate_coverage(rows,RUN,REFS)
    r=calculate_coverage(rows,RUN,REFS,selected_protein_numbers=[1,2])
    assert [c.number for c in r.chains] == [1,2]
    assert r.summary.number_of_ms_peaks.tolist() == [22,21]
    assert r.summary.selected_ms_peak_area_pct.sum() == pytest.approx(100)
    assert r.summary.abundance_mol_pct.sum() == pytest.approx(100)
    assert r.summary.sequence_coverage_pct.tolist() == [100,100]
    for name in ['ProteinCoverage','MappedSegments','Residues','BFStyleRegions','BFQuantitationAudit']:
        t=report_tables(r)[name]
        assert set(t.chain_number) <= {1,2}
    assert not r.peptides.feature.str.startswith('3:').any()
    pd.testing.assert_frame_equal(display_regions(full).query('chain_number != 3').reset_index(drop=True),display_regions(r).reset_index(drop=True))
    assert r.parameters['selected_protein_numbers']=='1,2'
    assert r.parameters['excluded_protein_numbers']=='3'
    enzyme=calculate_coverage(rows,RUN,REFS,selected_protein_numbers=[3])
    assert enzyme.summary.number_of_ms_peaks.tolist()==[4]
    assert enzyme.summary.selected_ms_peak_area_pct.tolist()==[100]
    assert enzyme.summary.covered_residues.tolist()==[36]


def test_hidden_owner_keeps_linked_coverage_without_reassignment():
    rows=screenshot_shaped_rows()
    r=calculate_coverage(rows,RUN,REFS,selected_protein_numbers=[2])
    assert r.summary.number_of_ms_peaks.tolist()==[21]
    assert r.summary.allocated_ms_area.tolist()==pytest.approx([335.4])
    assert r.summary.covered_residues.tolist()==[32]
    assert r.quantitation.available
    assert display_regions(r).query('start == 1 and end == 13').regional_ms_area.iloc[0]==pytest.approx(400)
    assert any('unselected summary owner' in w for w in r.warnings)
    with pytest.raises(ValueError,match='Select at least one'):
        calculate_coverage(rows,RUN,REFS,selected_protein_numbers=[])
    with pytest.raises(ValueError,match='Select at least one'):
        calculate_coverage(rows,RUN,REFS,selected_protein_numbers=[99])


def test_summary_owner_is_first_not_lowest_number():
    rows=screenshot_shaped_rows().iloc[:1].copy()
    rows['identification']='2:F1-E13/1:Q5-E17 = 2967m[2ss]'
    r=calculate_coverage(rows,RUN,REFS)
    assert r.summary.number_of_ms_peaks.tolist()==[0,1,0]
    assert r.summary.allocated_ms_area.tolist()==[0,50,0]
    assert r.summary.covered_residues.tolist()==[13,13,0]
