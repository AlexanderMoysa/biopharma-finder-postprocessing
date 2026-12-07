"""Portable, data-only project archives. No pickle, executable objects or RAW MS payload."""
from __future__ import annotations
from dataclasses import dataclass, fields
from pathlib import Path
import hashlib
import io
import json
import math
import tempfile
import zipfile
import numpy as np
import pandas as pd
from bpf_postprocess.importers.pmf_binary import open_experiment_archive, MAX_PMF_UNCOMPRESSED
from bpf_postprocess.importers.loader import load_files
from bpf_postprocess.importers.uv_chromatogram_importer import read_uv_chromatogram
from bpf_postprocess.importers.uv_integration_importer import read_uv_integration
from bpf_postprocess.processing.rt_alignment import AlignmentResult
from bpf_postprocess import __version__

FORMAT = 'bpf-project'
SCHEMA = 1
MAX_PROJECT = 1024**3
KINDS = {'ms': {'.csv','.resultsbpf','.zip'}, 'uv_integration': {'.xls','.xlsx'}, 'uv_traces': {'.txt'}}

@dataclass(frozen=True)
class ProjectSource:
    kind: str
    name: str
    payload: bytes
    original_path: str | None = None
    embedded_raw_paths: tuple = ()
    compacted: bool = False

    def __post_init__(self):
        if self.kind not in KINDS or Path(self.name).suffix.lower() not in KINDS[self.kind]:
            raise ValueError('Unsupported project source')
        if not self.name or self.name in ('.','..') or any(c in self.name for c in ('/','\\','\x00',':')):
            raise ValueError('Invalid source filename')


def compact_ms_source(path, original_path=None):
    """Keep exact experiment summary and PMF bytes; never copy embedded RAW files."""
    path = Path(path)
    if path.suffix.lower() == '.csv':
        return ProjectSource('ms', path.name, path.read_bytes(), original_path)
    with open_experiment_archive(path) as z:
        names = [n for n in z.namelist() if n.lower().endswith('.pmf')]
        if len(names) != 1 or z.getinfo(names[0]).file_size > MAX_PMF_UNCOMPRESSED:
            raise ValueError('Expected one supported PMF')
        summary = z.read('ExperimentSummary.json')
        info = json.loads(summary)
        pmf = z.read(names[0])
    core = io.BytesIO()
    with zipfile.ZipFile(core,'w',zipfile.ZIP_DEFLATED) as z:
        z.writestr('ExperimentSummary.json',summary)
        z.writestr(names[0],pmf)
    payload = core.getvalue()
    if path.suffix.lower() == '.resultsbpf':
        outer = io.BytesIO()
        with zipfile.ZipFile(outer,'w',zipfile.ZIP_STORED) as z:
            z.writestr('Experiment.zip',payload)
        payload = outer.getvalue()
    return ProjectSource('ms',path.name,payload,original_path,tuple(info.get('FullPathFileNames') or ()),True)



def validate_core(s):
    if s.kind!='ms' or Path(s.name).suffix.lower()=='.csv': return
    if not s.compacted: raise ValueError('Native BF source must be compacted before saving')
    def check(z):
        names=z.namelist()
        pmfs=[n for n in names if n.lower().endswith('.pmf')]
        if len(names)!=2 or len(pmfs)!=1 or 'ExperimentSummary.json' not in names:
            raise ValueError('Project native source is not an analysis-only core')
        if z.getinfo(pmfs[0]).file_size>MAX_PMF_UNCOMPRESSED:
            raise ValueError('PMF exceeds safety limit')
        if z.getinfo('ExperimentSummary.json').file_size>32*1024**2:
            raise ValueError('Experiment summary exceeds safety limit')
    with zipfile.ZipFile(io.BytesIO(s.payload)) as z:
        if Path(s.name).suffix.lower()=='.resultsbpf':
            if z.namelist()!=['Experiment.zip'] or z.getinfo('Experiment.zip').file_size>MAX_PROJECT:
                raise ValueError('Project resultsbpf contains unexpected payloads')
            with zipfile.ZipFile(io.BytesIO(z.read('Experiment.zip'))) as inner: check(inner)
        else: check(z)

def _encode(v):
    if isinstance(v,np.generic): return _encode(v.item())
    if v is None or isinstance(v,(str,bool,int)): return v
    if isinstance(v,float): return v if math.isfinite(v) else {'$':'float','v':str(v)}
    if v is pd.NA: return {'$':'missing'}
    if isinstance(v,pd.DataFrame):
        return {'$':'frame','columns':_encode(list(v.columns)), 'index':_encode(list(v.index)), 'index_name':_encode(v.index.name),
                'rows':_encode(v.to_numpy(dtype=object).tolist()),'dtypes':[str(d) for d in v.dtypes]}
    if isinstance(v,AlignmentResult): return {'$':'alignment','v':_encode({f.name:getattr(v,f.name) for f in fields(v)})}
    if isinstance(v,dict): return {'$':'dict','v':[[_encode(k),_encode(v[k])] for k in sorted(v,key=repr)]}
    if isinstance(v,tuple): return {'$':'tuple','v':[_encode(x) for x in v]}
    if isinstance(v,set): return {'$':'set','v':[_encode(x) for x in sorted(v,key=repr)]}
    if isinstance(v,list): return [_encode(x) for x in v]
    raise TypeError(f'Unsupported project state type: {type(v).__name__}')


def _decode(v):
    if isinstance(v,list): return [_decode(x) for x in v]
    if not isinstance(v,dict): return v
    t=v.get('$')
    if t=='float': return float(v['v'])
    if t=='missing': return pd.NA
    if t=='dict': return {_decode(k):_decode(x) for k,x in v['v']}
    if t=='tuple': return tuple(_decode(v['v']))
    if t=='set': return set(_decode(v['v']))
    if t=='alignment': return AlignmentResult(**_decode(v['v']))
    if t=='frame':
        frame=pd.DataFrame(_decode(v['rows']),columns=_decode(v['columns']),index=pd.Index(_decode(v['index']),name=_decode(v['index_name'])))
        # Only numeric/bool/object/string dtypes used by the app. No arbitrary class construction.
        for c,d in zip(frame.columns,v['dtypes']):
            if d in ('object','str','string','bool','int64','int32','float64','float32','Int64','boolean','uint64'):
                frame[c]=frame[c].astype(d)
        return frame
    raise ValueError('Unknown project state type')


STATE_KEYS = frozenset({'run_labels','excluded_component_keys','excluded_peptide_features','comparison_session_epoch',
    'peptide_select_version','select_version','uv_match_overrides','uv_alignment_scope','uv_alignment_results',
    'uv_alignment_applied','uv_alignment_revision','uv_peak_exclusions','uv_map_revision','uv_mapping_presentation','uv_comparison_manual','ss_expected_structures','ss_workspace_open','ss_analysis_signature'})
WIDGET_KEYS = frozenset({'comparison_reference_run','bf_source_table_choice','group_feature','uv_preview_trace',
    'uv_map_preview','uv_map_group_gap','uv_map_ms_count_level','uv_map_label_mode','uv_map_compare_tol','uv_map_compare_ms_tol','uv_map_compare_ambiguity','uv_cmp_review_width',
    'uv_al_bound','uv_al_tol','uv_al_gap','uv_al_fraction','uv_al_prom','uv_al_conf','uv_al_n','uv_al_batch_value'})
WIDGET_PREFIXES = ('rep_cmp_','uv_mc_visible_','uv_mc_dominance_threshold','uv_mc_extended_section','uv_mc_feature_color','ss_analysis_workers','ss_uv_dominance_threshold','ss_stats_run','ss_connectivity_filter_','ss_reference_source','ss_chains_','ss_seq_','ss_verify_','ss_experiments_','ss_nr_','ss_r_','ss_respect_exclusions','ss_min_confidence','ss_rt_gap','ss_overlay_exp_','ss_overlay_complex_','ss_show_nr','ss_show_r','ss_cys1_','ss_cys2_','ss_note_','filter_','analysis_','comparison_targets_','id_type_selector_','id_type_overall_selector_',
    'table_columns_','mapping_run_','map_seq_','map_confirm_','map_view_','map_protein','map_union_', 'map_setting_',
    'uv_override_','uv_overlay_','uv_map_raw_','uv_map_detail_peak_','uv_map_reference_','uv_map_targets_', 'uv_map_batch_',
    'uv_cmp_statistics_visible_','uv_cmp_review_visible_','uv_cmp_statistics_target_','uv_cmp_review_peak_', 'uv_al_batch_','uv_al_review_','uv_al_original_','uv_al_corrected_','uv_al_refs_')


def widget_key(key):
    if not isinstance(key,str) or key.startswith(('map_proteins_all_','map_proteins_targets_','map_proteins_clear_')): return False
    if key.endswith(('_all','_clear','_apply','_download','_csv','_xlsx','_png','_svg','_reset','_enabled_button')): return False
    return key in WIDGET_KEYS or key.startswith(WIDGET_PREFIXES) or (key.startswith(('uv_trace_plot_','uv_compare_','uv_map_chrom_','uv_al_overlay_','ss_overlay_axes_')) and key.endswith(('_auto','_lo','_hi','_native_plot')))


def snapshot_state(state):
    result={k:v for k,v in state.items() if k in STATE_KEYS}
    result['widgets']={**state.get('_project_widget_memory',{}), **{k:v for k,v in state.items() if widget_key(k)}}
    result['widgets']={k:v for k,v in result['widgets'].items() if widget_key(k)}
    return result


def save_project(sources, state):
    if not sources or not any(s.kind=='ms' for s in sources): raise ValueError('Import MS analysis data before saving a project')
    manifest={'format':FORMAT,'schema':SCHEMA,'app_version':__version__,'sources':[]}
    out=io.BytesIO()
    with zipfile.ZipFile(out,'w',zipfile.ZIP_DEFLATED) as z:
        for i,s in enumerate(sources):
            validate_core(s)
            entry=f'sources/{i:05d}/{s.name}'
            manifest['sources'].append({'kind':s.kind,'name':s.name,'entry':entry,'original_path':s.original_path,
                'embedded_raw_paths':list(s.embedded_raw_paths),'compacted':s.compacted,'size':len(s.payload),'sha256':hashlib.sha256(s.payload).hexdigest()})
            z.writestr(entry,s.payload)
        state_blob=json.dumps(_encode(state),ensure_ascii=False,allow_nan=False).encode('utf-8')
        manifest['state_sha256']=hashlib.sha256(state_blob).hexdigest()
        z.writestr('state.json',state_blob)
        z.writestr('manifest.json',json.dumps(manifest,ensure_ascii=False,indent=2).encode('utf-8'))
    if sum(len(s.payload) for s in sources)+len(state_blob)+len(json.dumps(manifest).encode())>MAX_PROJECT or len(out.getbuffer())>MAX_PROJECT: raise ValueError('Project exceeds the 1 GiB upload limit')
    return out.getvalue()


def read_project(payload):
    """Validate complete archive before changing the current analysis."""
    with zipfile.ZipFile(io.BytesIO(payload)) as z:
        entries=z.infolist()
        if len({x.filename for x in entries})!=len(entries) or sum(x.file_size for x in entries)>MAX_PROJECT:
            raise ValueError('Duplicate entries or project exceeds safety limit')
        manifest=json.loads(z.read('manifest.json'))
        if manifest.get('format')!=FORMAT or manifest.get('schema')!=SCHEMA: raise ValueError('Unsupported project format/version')
        state_blob=z.read('state.json')
        if hashlib.sha256(state_blob).hexdigest()!=manifest['state_sha256']: raise ValueError('Project state checksum mismatch')
        sources=[]; expected={'manifest.json','state.json'}
        for i,item in enumerate(manifest['sources']):
            entry=f"sources/{i:05d}/{item['name']}"
            if entry!=item['entry']: raise ValueError('Invalid project source entry')
            expected.add(entry)
            b=z.read(entry)
            if len(b)!=item['size'] or hashlib.sha256(b).hexdigest()!=item['sha256']: raise ValueError('Source checksum mismatch: '+item['name'])
            s=ProjectSource(item['kind'],item['name'],b,item.get('original_path'),tuple(item.get('embedded_raw_paths',[])),bool(item.get('compacted')))
            validate_core(s)
            sources.append(s)
        if set(z.namelist())!=expected: raise ValueError('Unexpected project archive entries')
    state=_decode(json.loads(state_blob))
    if not isinstance(state,dict) or set(state)-STATE_KEYS-{'widgets'}: raise ValueError('Invalid project settings')
    state['widgets']={k:v for k,v in state.get('widgets',{}).items() if widget_key(k)}
    return sources,state,manifest


def reopen_sources(sources):
    """Re-import solely from embedded files; original paths are never followed."""
    uv={'uv_integration':[],'uv_traces':[]}
    with tempfile.TemporaryDirectory(prefix='bpf_project_') as tmp:
        paths=[]
        for i,s in enumerate(sources):
            if s.kind=='ms':
                p=Path(tmp)/str(i)/s.name; p.parent.mkdir(); p.write_bytes(s.payload); paths.append(p)
            elif s.kind=='uv_integration': uv[s.kind].append(read_uv_integration(s.payload,s.name))
            else: uv[s.kind].append(read_uv_chromatogram(s.payload,s.name))
        dataset=load_files(paths)
    return dataset,uv
