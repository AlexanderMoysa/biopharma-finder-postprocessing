"""Regression checks for native metadata, summary formatting and column visibility."""
import os
from pathlib import Path
import struct
import pandas as pd
import pytest
from bpf_postprocess.importers.pmf_binary import native_peptide_fields, MARKER
from bpf_postprocess.importers.annotation_parser import parse_identification
from bpf_postprocess.importers.peptide_metrics import peptide_mass, internal_cleavages, candidate_disulfide_sites
from bpf_postprocess.importers.results_importer import read_resultsbpf
from bpf_postprocess.reports.coverage_map import bf_summary_table, report_tables
from bpf_postprocess.processing.coverage import calculate_coverage, reference_chains
from bpf_postprocess.ui.table_columns import column_order
from test_bf_quantitation import REF, RUN, synthetic_rows

@pytest.mark.parametrize('annotation,asr,matched,possible,want', [
    ('peptide',1.25,4,20,'MS2'),('peptide',0,0,0,'Full'),('',0,0,0,'NoID'),
    ('peptide',0,3,10,None),('peptide',2,0,0,None)])
def test_validated_run_record(annotation,asr,matched,possible,want):
    b=bytearray(200);start=60;end=120
    struct.pack_into('<ff',b,start-54,4.9,5.2)
    struct.pack_into('<f',b,start-16,455.25)
    struct.pack_into('<fII',b,end+10,asr,matched,possible)
    b[end+30:end+34]=MARKER+b'\x00'
    d=native_peptide_fields(b,start,end,annotation)
    assert d['ID Type']==want
    assert d['Avg Mass Exp. (Da)']==455.25
    assert d['RT Start']==pytest.approx(4.9)
    b[end+30]=0
    assert native_peptide_fields(b,start,end,annotation)['ID Type'] is None


def test_derived_peptide_mass_not_parent_mass():
    refs=[dict(number=c.number,name=c.name,sequence=c.sequence) for c in REF]
    for ident,expected in [('1:N18-G21 = 455.1475m',455.1474688732),
        ('1:N18-G21 = 455.1475m(Na+)',477.1294118732),
        ('2:R22-R32 = 1427.7786m(GasPhase-y7)',920.5191990987),
        ('1:N18-G21/2:A14-E21 = 1319.5526m[1ss]',1319.552609)]:
        a=parse_identification(ident,refs)
        assert peptide_mass(ident,a)==pytest.approx(expected,abs=0.00002)
    ident='1:N18-G21/2:A14-E21 = 1319.5526m[1ss]'
    a=parse_identification(ident,refs)
    assert candidate_disulfide_sites(ident,a)=='1:C20/2:C19'
    assert a['site']==''
    assert internal_cleavages(a,{'SpecificityCTerm':'ED'})==0
    assert peptide_mass('1:N18-G21 = 455.1475a',a) is None
    assert internal_cleavages(a,{'SpecificityCTerm':'ED','NoCleaveSites':'P'}) is None


def test_summary_headers_and_unidentified_row():
    r=calculate_coverage(synthetic_rows(),RUN,REF)
    original=r.summary.copy()
    t=bf_summary_table(r)
    assert list(t.columns)==['Proteins','Number of MS Peaks','MS Peak Area','Sequence Coverage','Abundance (mol)']
    assert t.iloc[-1].tolist()==['Unidentified',0,'0.0%','','']
    assert all('(' not in x for x in t['Sequence Coverage'])
    assert report_tables(r)['BFStyleSummary'].equals(t)
    r.unidentified_count=2;r.unidentified_area=12345
    t=bf_summary_table(r)
    assert t.iloc[-1]['Number of MS Peaks']==2
    assert t.iloc[-1]['MS Peak Area']!='0.0%'
    pd.testing.assert_frame_equal(original,r.summary)


def test_column_selection_is_display_only():
    cols=['Selected','component_no','peptide_sequence','ms_area']
    assert column_order(cols,cols)==cols
    assert column_order(cols,['ms_area'],['Selected'])==['Selected','ms_area']
    assert column_order(cols,[],['Selected'])==['Selected']
    assert column_order(cols,[])==[]
    for file in ['app.py','mapping_dialog.py']:
        source=(Path(__file__).parents[1]/'src/bpf_postprocess/ui'/file).read_text(encoding='utf-8')
        assert 'st.dataframe(' not in source and 'st.data_editor(' not in source


def test_optional_native_6h_reference():
    source=os.getenv('BPF_TEST_6H_PMF'); reference=os.getenv('BPF_TEST_6H_PEPTIDE_REFERENCE')
    if not source or not reference: pytest.skip('Set local native PMF and BF peptide audit reference')
    data,meta,_=read_resultsbpf(source)
    assert len(data)==1060
    r=pd.read_csv(reference)
    m=r.merge(data,left_on=['raw','no'],right_on=['raw_file','component_no'],validate='one_to_one')
    assert len(m)==176
    assert (m.id_type_x==m.id_type_y).all()
    assert (m.overall==m.id_type_overall).all()
    assert (m.asr_x-m.asr_y).abs().max()<1e-5
    assert (m.avg-m.avg_mass_da).abs().max()<1e-5
    assert (m.rt_start-m.rt_start_min).abs().max()<1e-5
    assert (m.rt_stop-m.rt_stop_min).abs().max()<1e-5
    assert (m.best_asr_x-m.best_asr_y).abs().max()<1e-5
    assert (m.missed==m.missed_cleavages).all()
    assert (m.theo-m.mono_mass_theo_da).abs().max()<.0012
    rows=data[data.identified & data.confidence_pct.gt(90) & data.ms_area.gt(0)].copy()
    rows['preparation']=rows.raw_file.map(lambda x:'Reduced' if 'DTT' in x else 'Non-reduced')
    ref=reference_chains(meta['experiment'],data,pd.DataFrame([meta]))
    for raw,expected in [('4197p26_6h_digest_47.raw',[29.92,70.08]),('4197p26_with_DTT_6h_digest_49.raw',[13.2,86.8])]:
        report=calculate_coverage(rows,meta['experiment']+' / '+raw,ref)
        assert report.summary.abundance_mol_pct.round(2).tolist()==expected
