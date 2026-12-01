"""Exercise the actual dropdown logic without a Streamlit installation."""
import ast
from pathlib import Path
from bpf_postprocess.ui.project_panel import widget_options

UI=Path(__file__).parents[1]/'src/bpf_postprocess/ui/disulfide_page.py'

def selector():
    tree=ast.parse(UI.read_text())
    node=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=='_choose_cysteines')
    env={'widget_options':widget_options}
    exec(compile(ast.Module(body=[node],type_ignores=[]),str(UI),'exec'),env)
    return env['_choose_cysteines']

class Column:
    def __init__(self,state):self.state=state;self.options=[]
    def selectbox(self,label,options,*,format_func,key):
        self.options=list(options)
        assert self.options
        value=self.state.setdefault(key,self.options[0])
        assert value in self.options
        return value

SITES=[(1,6),(1,7),(1,11),(1,20),(2,7),(2,19)]

def run(state,free):
    a,b=Column(state),Column(state)
    first,second=selector()(a,b,state,free,'x',str)
    assert a.options==free and b.options==[s for s in free if s!=first]
    assert first!=second
    return first,second,b.options

def test_first_site_excluded_and_same_position_other_chain_allowed():
    state={'ss_cys1_x':(1,7),'ss_cys2_x':(1,7)}
    first,second,opts=run(state,SITES)
    assert (1,7) not in opts and (2,7) in opts
    assert second==(1,6)

def test_change_first_preserves_valid_second_or_resets_conflict():
    state={'ss_cys1_x':(1,6),'ss_cys2_x':(2,19)}
    assert run(state,SITES)[1]==(2,19)
    state['ss_cys1_x']=(1,11)
    assert run(state,SITES)[1]==(2,19)
    state['ss_cys1_x']=(2,19)
    assert run(state,SITES)[1]!=(2,19)

def test_add_remove_and_last_two_sites():
    state={'ss_cys1_x':(1,6),'ss_cys2_x':(1,11)}
    first,second,_=run(state,SITES)
    free=[s for s in SITES if s not in (first,second)]
    a,b,opts=run(state,free)
    assert first not in opts and second not in opts
    last=[(1,20),(2,19)]
    assert run(state,last)[:2]==tuple(last)
    assert set(run(state,SITES)[2])==set(SITES)-{state['ss_cys1_x']}
