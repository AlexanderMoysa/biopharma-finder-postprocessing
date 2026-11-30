"""Validation of reconstructed quantitative mapping."""
from pathlib import Path
import math

import pandas as pd
import pytest

from bpf_postprocess.model import as_table
from bpf_postprocess.processing.coverage import ProteinChain, calculate_coverage, parse_peptide_regions
from bpf_postprocess.processing.coverage_display import display_regions
from bpf_postprocess.reports.coverage_map import report_tables, recovery_color, coverage_figure_bytes, _compact_lanes

REF = [ProteinChain(1, 'A', 'GIVEQCCTSICSLYQLENYCG'),
       ProteinChain(2, 'B', 'FVNQHLCGSHLVEALYLVCGERGFFYTPKTRR')]
RUN = 'reference / reduced.raw'


def load_reference():
    path = Path(__file__).parent / 'fixtures' / 'reduced_reference_selected80.csv'
    if not path.exists():
        pytest.skip('Private selected-80 validation fixture not installed')
    rows = pd.read_csv(path)
    return as_table([dict(experiment='reference', raw_file='reduced.raw', preparation='Reduced',
        identified=True, component_no=r.no, identification=r.identification, ms_area=r.ms_area,
        rt_min=r.rt, confidence_pct=99, peptide_sequence=REF[0 if r.chain=='A' else 1].sequence[
            parse_peptide_regions(r.identification)[0][1]-1:parse_peptide_regions(r.identification)[0][2]])
        for r in rows.itertuples()])


@pytest.mark.parametrize('excluded,expected_a,n_a,area_a', [
    (set(), 14.931109929522334, 22, 24.1),
    ({320}, 14.931109929522334, 21, 16.8),
    ({536}, 5.053424958982394, 21, 18.1),
    ({545,548,551,525,534,535,536,537,542}, 1.1269865555266756, 13, 14.0),
])
def test_four_measured_selection_scenarios(excluded, expected_a, n_a, area_a):
    rows = load_reference()
    report = calculate_coverage(rows.loc[~rows.component_no.isin(excluded)], RUN, REF)
    assert report.quantitation.available
    assert report.summary.abundance_mol_pct.tolist() == pytest.approx([expected_a, 100-expected_a])
    assert report.summary.number_of_ms_peaks.tolist() == [n_a,58]
    assert report.summary.sequence_coverage_pct.tolist() == [100.,100.]
    assert round(report.summary.selected_ms_peak_area_pct.iloc[0],1) == area_a
    assert report.quantitation.audit.component_count.sum() == n_a+58
    assert report.quantitation.audit.loc[~report.quantitation.audit.quantitation_included,'exclusion_reason'].ne('').all()
    # All exports share the same computed quantitative result.
    tables = report_tables(report)
    pd.testing.assert_frame_equal(tables['BFStyleRegions'],display_regions(report))
    assert 'recovery_pct' in tables['BFStyleRegions']
    assert tables['ProteinCoverage'].abundance_mol_pct.iloc[0] == pytest.approx(expected_a)
    if excluded == {545,548,551,525,534,535,536,537,542}:
        region = display_regions(report).query('chain_number == 1 and start == 5 and end == 17').iloc[0]
        assert region.rt_min == pytest.approx(9.33688449859619)
        assert region.regional_ms_area == pytest.approx(114876.8359375)


def test_recovery_bins_and_reference_color_classes():
    r = calculate_coverage(load_reference(), RUN, REF)
    rows = display_regions(r).set_index(['chain_number','start','end'])
    assert len(rows) == 20
    for pos, color in {(1,1,4):'#ff8080',(1,1,17):'#80ff80',(1,5,17):'#ff8080',
        (1,18,21):'#ffc080',(1,12,17):'#ffffff',(1,13,17):'#a0a0a0',
        (2,1,13):'#ff8080',(2,14,21):'#ffc080',(2,22,32):'#ff8080',
        (2,1,32):'#809fff'}.items():
        assert recovery_color(rows.loc[pos,'recovery_pct']) == color
    assert coverage_figure_bytes(r,'png').startswith(b'\x89PNG')
    assert recovery_color(50) == '#ffc080'
    assert recovery_color(0.5) == '#c0c0c0'


def synthetic_rows():
    return as_table([dict(experiment='reference',raw_file='reduced.raw',preparation='Reduced',identified=True,
        component_no=i,identification=f,ms_area=a,rt_min=rt) for i,(f,a,rt) in enumerate([
        ('1:G1-E4 = 416m',1000,4), ('1:Q5-E17 = 1489m',100,9),
        ('1:Q5-E17 = 1489m(Na+)',500,10), ('1:G1-E17 = 1887m',20,11),
        ('2:F1-E13 = 1481m',180,5), ('2:R22-R32 = 1427m',60,3)],1)])


def test_reconstruction_separates_counts_and_quantitation_and_exclusions():
    rows = synthetic_rows()
    report = calculate_coverage(rows,RUN,REF)
    assert report.summary.number_of_ms_peaks.tolist() == [4,2]
    assert report.summary.allocated_ms_area.tolist() == [1620,240]
    assert report.summary.abundance_mol_pct.tolist() == pytest.approx([100/3,200/3])
    region = display_regions(report).query('chain_number == 1 and start == 5').iloc[0]
    assert region.regional_ms_area == 100
    assert region.rt_min == 9
    assert region.recovery_pct == pytest.approx(100*100/((1000**2+100**2+20**2)/1120))
    assert report.quantitation.audit.query('not quantitation_included').component_count.sum() == 1
    after = calculate_coverage(rows.loc[rows.component_no != 2],RUN,REF)
    assert after.summary.abundance_mol_pct.iloc[0] == pytest.approx(100*20/140)
    assert not (display_regions(after).start == 5).any()


def test_unvalidated_modes_explicit_fallback():
    rows=synthetic_rows()
    for prep, refs in [('Unspecified', REF),
                       ('Reduced',[ProteinChain(c.number,c.name,c.sequence,verified=False) for c in REF])]:
        report=calculate_coverage(rows.assign(preparation=prep),RUN,refs)
        assert not report.quantitation.available
        assert report.summary.abundance_mol_pct.isna().all()
        assert 'relative_signal_pct' in display_regions(report)
    linked=rows.iloc[:1].copy()
    linked['identification']='1:G1-E4/2:F1-E13 = 1900m[1ss]'
    report=calculate_coverage(linked,RUN,REF)
    assert report.quantitation.available
    assert len(report.segments)==2
    assert display_regions(report).regional_ms_area.tolist() == [1000,1000]


def test_no_candidates_or_no_selection_do_not_invent_abundance():
    rows=synthetic_rows().iloc[:1]
    report=calculate_coverage(rows,RUN,REF)
    assert report.quantitation.available  # recovery still available
    assert report.summary.abundance_mol_pct.isna().all()
    report=calculate_coverage(rows.iloc[:0],RUN,REF)
    assert not report.quantitation.available
    assert report.summary.abundance_mol_pct.isna().all()
    assert display_regions(report).empty


def test_reconstructed_lane_order_matches_reference_screenshot():
    report = calculate_coverage(load_reference(), RUN, REF)
    bands = _compact_lanes(display_regions(report).query('chain_number == 2').to_dict('records'), left_first=True)
    actual = [[(r['start'],r['end']) for r,lane in bands if lane==i] for i in range(6)]
    assert actual == [[(1,32)], [(1,13),(14,32)], [(1,9),(14,21),(22,32)],
        [(1,8),(9,13),(14,20),(21,32)], [(5,13),(14,18),(22,31)], [(22,29)]]


def test_nonreduced_disulfide_regional_area_and_summary_are_separate():
    features = [
        ('1:Q5-E17/2:F1-E13 = 2967m[2ss]', 100, 9),
        ('1:Q5-E17/2:F1-E13 = 2967m[2ss]', 20, 9.1),
        ('1:N18-G21/2:A14-E21 = 1319m[1ss]', 60, 6),
        ('1:G1-G21/2:F1-R32 = 6058m[3ss]', 30, 11),
        ('2:R22-R32 = 1427m', 80, 3),
        ('1:Q5-E17/2:F1-E13 = 2967m[2ss](Na+)', 500, 9.2),
        ('2:F1-E13/2:F1-E13 = 2961m[1ss]', 10, 7),
        ('1:G1-E4 = 416m', 5, 4),
    ]
    rows = as_table([dict(experiment='reference',raw_file='nonreduced.raw',preparation='Non-reduced',
         identified=True,component_no=i,identification=f,ms_area=a,rt_min=rt)
         for i,(f,a,rt) in enumerate(features,1)])
    run = 'reference / nonreduced.raw'
    r = calculate_coverage(rows,run,REF)
    assert r.quantitation.status == 'experimental_nonreduced'
    assert r.quantitation.available
    regions = display_regions(r).set_index(['chain_number','start','end'])
    assert regions.loc[(1,5,17),'regional_ms_area'] == 120
    assert regions.loc[(2,1,13),'regional_ms_area'] == 140
    assert regions.loc[(1,18,21),'regional_ms_area'] == 60
    assert regions.loc[(2,14,21),'regional_ms_area'] == 60
    assert regions.loc[(1,1,21),'regional_ms_area'] == 30
    assert regions.loc[(2,1,32),'regional_ms_area'] == 30
    assert regions.loc[(1,5,17),'rt_min'] == 9
    assert regions.loc[(1,5,17),'recovery_pct'] == pytest.approx(100*120/((120**2+60**2+30**2+5**2)/215))
    assert r.summary.allocated_ms_area.sum() == sum(a for _,a,_ in features)
    assert r.summary.sequence_coverage_pct.tolist() == [100,100]
    assert r.summary.abundance_mol_pct.tolist() == pytest.approx([100*120/230,100*110/230])
    assert r.quantitation.audit.interval_multiplicity.eq(2).sum() == 2
    assert r.quantitation.audit.exclusion_reason.eq('Sodium adduct').sum() == 2
    assert 'experimental' in report_tables(r)['Parameters'].linked_quantitation_rule.iloc[0]
    after = calculate_coverage(rows.loc[~rows.component_no.isin([1,2])],run,REF)
    assert not (display_regions(after).query('chain_number == 1').start == 5).any()
    assert display_regions(after).query('chain_number == 2 and start == 1 and end == 13').regional_ms_area.iloc[0] == 20
    assert coverage_figure_bytes(r,'png').startswith(b'\x89PNG')


def test_nonreduced_other_crosslinks_and_nonunique_remain_unsupported():
    rows = synthetic_rows().iloc[:1].assign(preparation='Non-reduced')
    for label in ['1:G1-E4/2:F1-E13 = 1900m[xlink]', '1:G1-E4/2:F1-E13 = 1900m',
                  '1:G1-E4 = 416m[nonunique]']:
        r = calculate_coverage(rows.assign(identification=label),RUN,REF)
        assert not r.quantitation.available
        assert r.summary.abundance_mol_pct.isna().all()


def test_clean_figure_no_algorithm_footnotes():
    from bpf_postprocess.reports.coverage_map import build_coverage_figure
    from matplotlib import pyplot as plt
    report = calculate_coverage(synthetic_rows(),RUN,REF)
    for mode in ['compact','detailed']:
        fig = build_coverage_figure(report,view_mode=mode)
        labels = [t.get_text() for t in fig.axes[0].texts]
        assert not any('Counts/areas include' in t or 'Reduced-reference reconstruction' in t or
                       'eligible regional area / chain self-weighted mean' in t for t in labels)
        plt.close(fig)
