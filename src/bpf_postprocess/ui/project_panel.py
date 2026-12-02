"""Project controls and session persistence for explicitly named analysis widgets."""
from __future__ import annotations
from dataclasses import replace
from functools import wraps
from pathlib import Path
import hashlib
import json
import re
import pandas as pd
from bpf_postprocess.project import (ProjectSource, KINDS, STATE_KEYS, snapshot_state, widget_key,
                                     save_project, read_project, reopen_sources, _encode)

SOURCE_KEY = '_project_sources'
MEMORY_KEY = '_project_widget_memory'


def remember_settings(state):
    memory = dict(state.get(MEMORY_KEY,{}))
    for key in list(state):
        if widget_key(key): memory[key]=state[key]
    state[MEMORY_KEY]=memory


def seed_settings(state):
    for key,value in state.get(MEMORY_KEY,{}).items():
        if widget_key(key) and key not in state:
            state[key]=value


def restore_settings_for_run(state):
    """Keep persisted analysis values independent of Streamlit widget lifetime.

    Streamlit removes widget-owned keys when a conditional page stops rendering
    them. Assigning a value in the new run before registering widgets interrupts
    that cleanup and supplies the value when the widget is registered again.
    Prefer a live value (including an intentional empty selection) over memory;
    use memory only for keys already removed. Never retain button/editor state.
    """
    seed_settings(state)
    for key in list(state):
        if widget_key(key):
            state[key] = state[key]


def reset_component_filters(state):
    """Reset visibility only; keep sources, labels, exclusions and other tools."""
    def is_filter(key):
        return isinstance(key,str) and key.startswith(('filter_', 'id_type_selector_', 'id_type_overall_selector_'))
    for mapping in (state, state.get(MEMORY_KEY,{}), state.get('_project_option_catalog',{})):
        for key in list(mapping):
            if is_filter(key) and widget_key(key):
                del mapping[key]


def remember_on_exit(func):
    """Dialogs rerun independently of the app; retain their filter settings."""
    @wraps(func)
    def wrapped(*args,**kwargs):
        import streamlit as st
        seed_settings(st.session_state)
        try: return func(*args,**kwargs)
        finally: remember_settings(st.session_state)
    return wrapped


def widget_options(state,key,options,*,multiple=False,select_new_if_all=False):
    """Discard stale options if inputs/filters have changed since a project was saved."""
    catalog=state.setdefault("_project_option_catalog",{})
    previous=catalog.get(key)
    catalog[key]=list(options)
    if key not in state: return
    value=state[key]
    if multiple:
        if isinstance(value,(list,tuple)):
            valid=list(options) if select_new_if_all and previous and set(value)==set(previous) else [v for v in value if v in options]
            if valid!=list(value): state[key]=valid
        else: state.pop(key,None)
    elif value not in options: state.pop(key,None)


def local_paths(text,kind):
    result=[]
    for line in text.splitlines():
        if not line.strip(): continue
        p=Path(line.strip().strip('"')).expanduser()
        if p.suffix.lower() not in KINDS[kind]: raise ValueError(f'Unsupported file: {p.name}')
        if not p.is_file(): raise ValueError(f'File not found: {p}')
        result.append(p.resolve())
    return result


def replace_sources(state,kind,sources):
    old=list(state.get(SOURCE_KEY,[]))
    # Maintain source import order within each kind (important for RAW table order).
    state[SOURCE_KEY]=[s for s in old if s.kind!=kind]+list(sources)
    state.pop('_project_prepared',None)


def _fingerprint(state):
    # Payloads are immutable; object identity detects replacement without hashing
    # potentially very large original files on every rerun.
    snap=snapshot_state(state)
    encoded=json.dumps(_encode(snap),ensure_ascii=False,sort_keys=True,allow_nan=False)
    return hashlib.sha256((encoded+repr([id(s) for s in state.get(SOURCE_KEY,[])])).encode()).hexdigest()


def project_panel():
    import streamlit as st
    state=st.session_state
    remember_settings(state)
    with st.expander('Project · Save / Open',expanded='dataset' not in state):
        st.caption('Portable .bpfproject archive: all imported BF and UV analysis inputs, original path information and applied analysis settings. Embedded MS RAW files are never retained. Files remain local.')
        uploaded=st.file_uploader('Open saved project',type=['bpfproject'],key='_project_ui_upload')
        if st.button('Open Project',disabled=uploaded is None,key='_project_ui_open',type='primary'):
            try:
                with st.spinner('Checking project and restoring embedded analysis data...'):
                    sources,saved,manifest=read_project(uploaded.getvalue())
                    dataset,uv=reopen_sources(sources)
                    default_labels=dataset.runs[['experiment','raw_file','sample','sample_group','preparation','replicate']].copy().fillna('')
                    labels=saved.get('run_labels',default_labels)
                    if not isinstance(labels,pd.DataFrame) or labels.duplicated(['experiment','raw_file']).any() or set(labels[['experiment','raw_file']].itertuples(index=False,name=None))!=set(default_labels[['experiment','raw_file']].itertuples(index=False,name=None)):
                        raise ValueError('Saved RAW labels do not match embedded sources')
                    # No session replacement until archive and all analytical files pass import.
                    generation=int(state.get('_project_import_generation',0))+1
                    for key in list(state):
                        if key not in ('_project_ui_upload','_project_ui_open'): del state[key]
                    state['_project_import_generation']=generation
                    state['dataset']=dataset
                    state.update(uv)
                    state[SOURCE_KEY]=sources
                    for key in STATE_KEYS:
                        if key in saved: state[key]=saved[key]
                    state['run_labels']=labels
                    state[MEMORY_KEY]=saved.get('widgets',{})
                    seed_settings(state)
                    state['_project_notice']=f"Opened project: {uploaded.name} ({manifest['app_version']})"
                    from bpf_postprocess import __version__
                    if manifest['app_version']!=__version__:
                        state['_project_notice']+=' — created in a different app version; recheck calculated results.'
                st.rerun()
            except Exception as exc: st.error(f'Cannot open project: {exc}')
        if state.get('_project_notice'): st.success(state['_project_notice'])
        sources=state.get(SOURCE_KEY,[])
        if sources:
            with st.popover('Original source paths · provenance'):
                st.caption('Browser uploads provide the filename only. Enter the original full path here, or import using local paths. Paths are audit metadata only; opening a project never reads them.')
                frame=pd.DataFrame([{'kind':s.kind,'filename':s.name,'original_path':s.original_path or '',
                    'stored_MiB':len(s.payload)/1024**2,'Compact BF core':s.compacted,
                    'embedded MS RAW paths':'\n'.join(s.embedded_raw_paths)} for s in sources])
                edited=st.data_editor(frame,hide_index=True,width='stretch',key='_project_ui_paths_'+hashlib.sha1(repr([(s.kind,s.name,id(s)) for s in sources]).encode()).hexdigest()[:12],
                    disabled=[c for c in frame if c!='original_path'])
                if st.button('Apply source paths',key='_project_ui_paths_apply'):
                    state[SOURCE_KEY]=[replace(s,original_path=(None if pd.isna(p) else str(p).strip() or None)) for s,p in zip(sources,edited.original_path)]
                    state.pop('_project_prepared',None); st.rerun()
        if 'dataset' in state and not any(s.kind=='ms' for s in sources):
            st.warning('Original files are not retained from older sessions. Re-import the MS and UV sources once in this version before saving.')
        st.caption('Apply pending component/peptide selections, RAW labels, UV exclusions and RT confirmations before saving. The project saves the applied analysis, not unsaved editor changes.')
        name=st.text_input('Project filename',value='peptide_mapping',key='_project_ui_name')
        can_save='dataset' in state and any(s.kind=='ms' for s in sources)
        if st.button('Prepare project archive',disabled=not can_save,key='_project_ui_prepare'):
            try:
                # Refuse partial projects if some loaded UV sources predate the source capture code.
                for kind in ('uv_integration','uv_traces'):
                    if len(state.get(kind,[]))!=sum(s.kind==kind for s in sources):
                        raise ValueError('Re-import all '+kind+' inputs to include their original files')
                with st.spinner('Packing source data and settings...'):
                    blob=save_project(sources,snapshot_state(state))
                    state['_project_prepared']=(_fingerprint(state),blob)
            except Exception as exc: st.error(f'Cannot save project: {exc}')
        prepared=state.get('_project_prepared')
        if prepared:
            try: fresh=prepared[0]==_fingerprint(state)
            except (TypeError,ValueError): fresh=False
            if fresh:
                filename=re.sub(r'[^\w. -]+','_',name).strip(' .') or 'peptide_mapping'
                if not filename.lower().endswith('.bpfproject'): filename+='.bpfproject'
                st.download_button('Save Project',prepared[1],filename,'application/zip',key='_project_ui_download',on_click='ignore')
                st.caption(f'{len(prepared[1])/1024**2:.2f} MiB')
            else:
                state.pop('_project_prepared',None)
                st.caption('Analysis settings changed. Prepare the archive again before saving.')
    seed_settings(state)
