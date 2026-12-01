"""Navigation contract tests without a live Streamlit server."""
import ast
from contextlib import contextmanager
from pathlib import Path
from types import SimpleNamespace
import pytest

UI = Path(__file__).parents[1] / 'src/bpf_postprocess/ui'


class Rerun(Exception):
    pass


def navigation(click=None):
    calls=[]
    state={'excluded_peptide_features': {'P1'}, 'uv_peak_exclusions': {'run': {1: 'manual'}}}
    def button(label, **kwargs):
        calls.append(('button', label))
        return label == click
    def rerun(**kwargs):
        calls.append(('rerun', kwargs))
        raise Rerun
    @contextmanager
    def container(**kwargs):
        calls.append(('container', kwargs))
        yield
    fake=SimpleNamespace(session_state=state, button=button,
                         columns=lambda n: [SimpleNamespace(button=button)]*n,
                         dialog=lambda *a, **k: lambda f:f,
                         header=lambda text:calls.append(('header',text)),
                         caption=lambda *a, **k:None, container=container, rerun=rerun)
    tree=ast.parse((UI/'uv_mapping_dialog.py').read_text(encoding='utf-8'))
    names={'set_mapping_view','_switch_view','open_uv_mapping_dialog','open_uv_mapping_page'}
    nodes=[n for n in tree.body if (isinstance(n,ast.FunctionDef) and n.name in names)
           or (isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id in {'MAPPING_TITLE','MAPPING_VIEW_KEY'} for t in n.targets))]
    env={'st':fake, 'render_uv_mapping':lambda *args, **kwargs:calls.append(('render',args,kwargs))}
    exec(compile(ast.Module(body=nodes,type_ignores=[]),'<navigation>','exec'),env)
    return env, state, calls


def test_page_and_dialog_share_same_content():
    env,state,calls=navigation()
    args=(object(),object(),object())
    env['open_uv_mapping_page'](*args)
    assert ('render',args,{'rerun_scope':'app'}) in calls
    env['open_uv_mapping_dialog'](*args)
    assert ('container',{'height':480,'border':False}) in calls
    assert ('render',args,{'rerun_scope':'fragment'}) in calls


@pytest.mark.parametrize('function,button,view',[
    ('open_uv_mapping_page','Compact window','dialog'),
    ('open_uv_mapping_page','Back to analysis','main'),
    ('open_uv_mapping_dialog','Open full page','page'),
    ('open_uv_mapping_dialog','Close mapping','main'),
])
def test_navigation_preserves_applied_selections(function,button,view):
    env,state,calls=navigation(button)
    with pytest.raises(Rerun):
        env[function](None,None,None)
    assert state[env['MAPPING_VIEW_KEY']]==view
    assert state['excluded_peptide_features']=={'P1'}
    assert state['uv_peak_exclusions']=={'run':{1:'manual'}}
    assert ('rerun',{}) in calls
    assert not any(c[0]=='render' for c in calls)


def test_native_scroll_and_both_entry_points():
    dialog=(UI/'uv_mapping_dialog.py').read_text(encoding='utf-8')
    assert 'max-height:' not in dialog and 'uv-map-dialog-scope' not in dialog
    app=(UI/'app.py').read_text(encoding='utf-8')
    assert app.count('on_click=set_mapping_view, args=("page",)')==2
    assert 'with st.container(key="bpf_main_analysis"):' in app
    assert 'with uv_mapping_page_slot:' in app
    assert "set_mapping_view('main')\n    open_uv_mapping_dialog" in app
