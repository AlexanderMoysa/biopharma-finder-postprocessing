import io
import json
import zipfile
import pandas as pd
import pytest
from bpf_postprocess.project import (ProjectSource, compact_ms_source, save_project, read_project, reopen_sources, snapshot_state, validate_core)
from bpf_postprocess.ui.project_panel import remember_settings,seed_settings
from bpf_postprocess.importers.loader import load_files
from bpf_postprocess.processing.rt_alignment import AlignmentResult
from test_csv_importer import CSV_BYTES

TRACE=b'Channel\tUV_VIS_1\nInjection Information:\nName\ta\nChromatogram Data Information:\nData Points\t2\nSignal Parameter Information:\nSignal Info\tWVL:214 nm\nChromatogram Data:\nTime (min)\tStep (s)\tValue (mAU)\n0\tn.a.\t-0,1\n1\t60\t12,34\n'


def test_project_roundtrip_reopens_from_embedded_originals(tmp_path):
    p=tmp_path/'bf.csv'; p.write_bytes(CSV_BYTES)
    original=load_files([p]); labels=original.runs[['experiment','raw_file','sample','sample_group','preparation','replicate']].copy().fillna('')
    labels.loc[0,'preparation']='Non-reduced'
    ms=compact_ms_source(p,str(p)); uv=ProjectSource('uv_traces','uv.txt',TRACE,r'C:\\data\\uv.txt')
    state={'run_labels':labels,'excluded_component_keys':{'a'},'excluded_peptide_features':{'P1'},'comparison_session_epoch':4,
           'uv_match_overrides':{'trace:a':('bf','a.raw')},'uv_peak_exclusions':{'run':{2:'manual'}},
           'uv_alignment_applied':{'key':{'delay':.125,'confirmed':True,'mode':'Manual'}},
           'uv_alignment_results':{'key':AlignmentResult(.125,pd.DataFrame({'x':[1.1]}),pd.DataFrame(),pd.DataFrame(),('note',),'OK')},
           'filter_confidence':90.,'filter_samples':['bf'],'id_type_selector_4_abc':['MS2'],
           'id_type_overall_selector_4_abc':['Both'],'uv_map_label_mode':'Main peptide','uv_map_chrom_r_rt_lo':9.,'uv_map_chrom_r_rt_auto':False,
           'comparison_targets_abc':['bf / b_with_DTT.raw'],'secret':'never save', 'map_proteins_all_4_e':True}
    blob=save_project([ms,uv],snapshot_state(state)); p.unlink()
    sources,restored,manifest=read_project(blob)
    assert sources==[ms,uv]; assert manifest['sources'][1]['original_path']==r'C:\\data\\uv.txt'
    assert 'secret' not in restored and 'map_proteins_all_4_e' not in restored['widgets']
    assert restored['widgets']['filter_confidence']==90 and restored['widgets']['id_type_overall_selector_4_abc']==['Both']
    assert restored['uv_match_overrides']['trace:a']==('bf','a.raw')
    assert restored['uv_peak_exclusions']['run']=={2:'manual'}
    assert restored['uv_alignment_applied']['key']['confirmed']
    assert restored['excluded_peptide_features']=={'P1'}
    pd.testing.assert_frame_equal(restored['run_labels'],labels)
    pd.testing.assert_frame_equal(restored['uv_alignment_results']['key'].landmarks,state['uv_alignment_results']['key'].landmarks)
    reopened,uv_data=reopen_sources(sources)
    pd.testing.assert_frame_equal(original.data,reopened.data)
    pd.testing.assert_frame_equal(original.source_csv_tables['bf'],reopened.source_csv_tables['bf'])
    assert uv_data['uv_traces'][0].data.signal_mau.tolist()==[-.1,12.34]


def test_results_core_without_raw(tmp_path):
    meta=json.dumps({'FullPathFileNames':[r'D:\\instrument\\a.raw'],'ExperimentName':'ex'}).encode()
    pmf=b'original PMF bytes'
    core=io.BytesIO()
    with zipfile.ZipFile(core,'w') as z:
        z.writestr('ExperimentSummary.json',meta); z.writestr('ex.pmf',pmf)
    p=tmp_path/'original.resultsbpf'
    with zipfile.ZipFile(p,'w') as z:
        z.writestr('Experiment.zip',core.getvalue()); z.writestr('RawFiles.zip',b'RAW PAYLOAD')
    s=compact_ms_source(p,str(p)); assert s.compacted
    assert s.embedded_raw_paths==(r'D:\\instrument\\a.raw',)
    validate_core(s)
    with zipfile.ZipFile(io.BytesIO(s.payload)) as z:
        assert z.namelist()==['Experiment.zip']
        with zipfile.ZipFile(io.BytesIO(z.read('Experiment.zip'))) as inner:
            assert inner.read('ExperimentSummary.json')==meta and inner.read('ex.pmf')==pmf
    assert read_project(save_project([s],snapshot_state({})))[0]==[s]
    with pytest.raises(ValueError): save_project([ProjectSource('ms',p.name,p.read_bytes(),compacted=True)],snapshot_state({}))


def test_corrupt_source_rejected(tmp_path):
    blob=save_project([ProjectSource('ms','x.csv',CSV_BYTES)],snapshot_state({}))
    out=io.BytesIO()
    with zipfile.ZipFile(io.BytesIO(blob)) as src,zipfile.ZipFile(out,'w') as dst:
        for name in src.namelist(): dst.writestr(name,b'wrong' if name.endswith('.csv') else src.read(name))
    with pytest.raises(ValueError,match='checksum'): read_project(out.getvalue())


def test_closed_dialog_widget_memory():
    state={'uv_map_label_mode':'All identified peptides','map_setting_min_area':42,'filter_samples':[],'map_proteins_all_1_e':True}
    remember_settings(state)
    del state['uv_map_label_mode']; del state['map_setting_min_area']
    seed_settings(state)
    assert state['uv_map_label_mode']=='All identified peptides' and state['map_setting_min_area']==42
    assert snapshot_state(state)['widgets']['filter_samples']==[]
    assert 'map_proteins_all_1_e' not in snapshot_state(state)['widgets']
