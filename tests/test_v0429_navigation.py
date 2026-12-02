"""Regression for returning from isolated workspaces without re-importing data."""
from pathlib import Path
import ast
from types import SimpleNamespace
import pandas as pd
import pytest
from pandas.testing import assert_frame_equal
from bpf_postprocess.ui.project_panel import (remember_settings, restore_settings_for_run,
    reset_component_filters, MEMORY_KEY)
from bpf_postprocess.processing.filters import filter_components
from bpf_postprocess.processing.selection import selected_rows, component_keys
from bpf_postprocess.project import snapshot_state

APP = Path(__file__).parents[1] / 'src/bpf_postprocess/ui/app.py'


class WidgetLifecycle(dict):
    """Model conditional widget cleanup: explicitly assigned keys survive."""
    def __init__(self, values, owned):
        super().__init__(values)
        self.owned=set(owned)
        self.assigned=set()
    def __setitem__(self, key, value):
        super().__setitem__(key,value)
        self.assigned.add(key)
    def cleanup(self, rendered):
        for key in self.owned-set(rendered)-self.assigned:
            self.pop(key,None)
        self.assigned.clear()


def source_data():
    rows=[]
    for i, (sample,raw,prep) in enumerate([('DS','a.raw','Non-reduced'),('DP','b.raw','Reduced')]):
        for j, (ident,typ,overall) in enumerate([('P1','Full','Both'),('P2','MS2','MS2'),('P3','Full','Full'),('P4','Full','Both')]):
            rows.append(dict(experiment='E',sample=sample,raw_file=raw,preparation=prep,
                component_no=i*4+j+1,identified=True,identification=ident,peptide_sequence='PEPTIDE',
                modification='None',confidence_pct=99.,ms_area=100.,id_type=typ,id_type_overall=overall))
    return pd.DataFrame(rows)


def filters(state):
    d=state['dataset'].data
    d=d[(d.experiment+' / '+d.raw_file).isin(state['filter_raw_runs'])]
    return filter_components(d,samples=state['filter_samples'],preparations=state['filter_preparation'],
        id_types=state['id_type_selector_3_test'],id_types_overall=state['id_type_overall_selector_3_test'],
        identified=state['filter_identification'],min_confidence_pct=state['filter_confidence'])


@pytest.mark.parametrize('workspace',['ss_workspace_open','uv_mapping_presentation'])
def test_workspace_round_trip_retains_filters_and_data(workspace):
    d=source_data()
    dataset=SimpleNamespace(data=d)
    settings={'filter_samples':['DS'],'filter_raw_runs':['E / a.raw'],'filter_preparation':['Non-reduced'],
        'id_type_selector_3_test':['Full'],'id_type_overall_selector_3_test':['Both'],
        'filter_confidence':90.,'filter_identification':'Identified','table_columns_component_explorer_test':['Selected','identification'],
        'analysis_active_module':'Peptide comparison'}
    state=WidgetLifecycle({**settings,'dataset':dataset,'uv_traces':['original UV'],
        'excluded_component_keys':{component_keys(d).iloc[0]},'excluded_peptide_features':{'P2'},
        'run_labels':d[['experiment','raw_file','sample','preparation']].drop_duplicates(),
        'uv_alignment_applied':{'a':{'confirmed':True}}, 'run_editor':{'edited_rows':{0:{'sample':'draft'}}}},
        set(settings)|{'run_editor'})
    before=filters(state)
    selected=selected_rows(before,state['excluded_component_keys'])
    assert len(before)==2 and len(selected)==1
    remember_settings(state)
    state[workspace]=True if workspace=='ss_workspace_open' else 'page'
    # Transition, multiple reruns in isolated workspace, and back. Main widgets
    # are not rendered, but their values are detached before every dispatch.
    for _ in range(3):
        restore_settings_for_run(state)
        state.cleanup(rendered=set())
    assert 'run_editor' not in state
    state[workspace]=False if workspace=='ss_workspace_open' else 'main'
    restore_settings_for_run(state)
    assert state['dataset'] is dataset and state['uv_traces']==['original UV']
    assert state['uv_alignment_applied']['a']['confirmed']
    assert state['excluded_peptide_features']=={'P2'}
    assert all(state[k]==v for k,v in settings.items())
    assert_frame_equal(filters(state),before)
    assert_frame_equal(selected_rows(filters(state),state['excluded_component_keys']),selected)
    assert snapshot_state(state)['widgets']['table_columns_component_explorer_test']==['Selected','identification']


def test_restore_missing_but_never_override_live_empty_selection():
    state={'filter_samples':['DS'],'filter_raw_runs':['E / a.raw'],'id_type_selector_3_test':['Full']}
    remember_settings(state)
    del state['filter_raw_runs']
    state['filter_samples']=[]
    restore_settings_for_run(state)
    assert state['filter_samples']==[]
    assert state['filter_raw_runs']==['E / a.raw']
    remember_settings(state)
    assert state[MEMORY_KEY]['filter_samples']==[]


def test_reset_only_clears_filters_not_dataset_exclusions_or_columns():
    d=source_data(); state={'dataset':d,'filter_samples':[],'id_type_selector_3_test':[],
        'id_type_overall_selector_3_test':['Both'],'table_columns_test':['identification'],
        'excluded_component_keys':{'x'},'excluded_peptide_features':{'P2'},
        '_project_option_catalog':{'filter_samples':['DS'],'ss_connectivity_filter_x':['Unique']}}
    remember_settings(state)
    reset_component_filters(state)
    restore_settings_for_run(state)
    assert state['dataset'] is d and state['excluded_component_keys']=={'x'}
    assert state['excluded_peptide_features']=={'P2'} and state['table_columns_test']==['identification']
    assert not any(k.startswith(('filter_','id_type_selector_','id_type_overall_selector_')) for k in state)
    assert state['_project_option_catalog']=={'ss_connectivity_filter_x':['Unique']}


def test_application_restores_before_dispatch_and_uses_applied_labels():
    src=APP.read_text(encoding='utf-8'); tree=ast.parse(src)
    assert src.index('restore_settings_for_run(st.session_state)')<src.index('project_panel()')<src.index('if ss_open:')
    # Execute the actual RAW scope assignment with a transient label editor draft.
    node=next(n for n in ast.walk(tree) if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='raw' for t in n.targets) and 'dataset.data.drop' in ast.unparse(n.value))
    d=source_data().assign(sample_group='',replicate='')
    labels=d[['experiment','raw_file','sample','sample_group','preparation','replicate']].drop_duplicates()
    draft=labels.assign(sample='UNAPPLIED')
    env={'dataset':SimpleNamespace(data=d),'edited_labels':draft,'st':SimpleNamespace(session_state={'run_labels':labels})}
    exec(compile(ast.Module(body=[node],type_ignores=[]),'<applied scope>','exec'),env)
    assert env['raw']['sample'].tolist()==d['sample'].tolist()
    assert 'Reset component filters' in src
