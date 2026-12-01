"""Performance regressions: no eager export, no hidden analysis, exact cache scope."""
from contextlib import nullcontext
from pathlib import Path
import ast
import sys
from types import SimpleNamespace
import pandas as pd
from pandas.testing import assert_frame_equal
from bpf_postprocess.ui.performance import ResultCache, lazy_download
from bpf_postprocess.project import snapshot_state
from bpf_postprocess.processing.disulfide import analyze_pair
from test_v0423_disulfide import inputs, CHAINS, BONDS

UI=Path(__file__).parents[1]/'src/bpf_postprocess/ui'


def test_cache_full_arguments_and_isolation():
    n=[]
    def calc(frame, scale=1):
        n.append(1)
        return frame*scale
    cache=ResultCache()
    df=pd.DataFrame({'a':[1.,2.]})
    a,hit=cache.call(calc,df,scale=2)
    assert not hit
    a.iloc[0,0]=999
    b,hit=cache.call(calc,df,scale=2)
    assert hit and b.iloc[0,0]==2 and len(n)==1
    df.iloc[0,0]=4
    c,hit=cache.call(calc,df,scale=2)
    assert not hit and c.iloc[0,0]==8 and len(n)==2
    c,hit=cache.call(calc,df,scale=3)
    assert not hit and c.iloc[0,0]==12 and len(n)==3


def test_cache_bounded_eviction():
    cache=ResultCache(budget=1024, max_entries=2)
    for i in range(5): cache.call(abs,-i)
    assert len(cache.entries)==2 and cache.size<=1024
    cache.call(bytes,2000)
    assert cache.size<=1024
    assert cache.call(abs,-4)[1]
    assert not cache.call(abs,0)[1]


def test_download_generator_never_runs_before_request(monkeypatch):
    calls=[]; state={}
    mock=SimpleNamespace(session_state=state,spinner=lambda *a,**k:nullcontext())
    monkeypatch.setitem(sys.modules,'streamlit',mock)
    class Container:
        ready=False
        def button(self,*args,**kwargs):return self.ready
        def download_button(self,*args,**kwargs):calls.append(kwargs['data']);assert kwargs['on_click']=='ignore'
    c=Container()
    def generate(): calls.append('generated');return b'data'
    lazy_download(c,'Excel',generate,'a.xlsx','application/zip')
    assert not calls
    c.ready=True
    lazy_download(c,'Excel',generate,'a.xlsx','application/zip')
    assert calls==['generated',b'data']
    c.ready=False
    lazy_download(c,'Excel',generate,'a.xlsx','application/zip')
    assert len(calls)==2


def test_ss_two_process_results_and_cache_match_sequential():
    nr,red=inputs()
    # Two distinct independent datasets; changing area must invalidate cache.
    nr2=nr.copy();nr2['ms_area']*=2
    tasks=[((nr,red,CHAINS,BONDS),{}),((nr2,red,CHAINS,BONDS),{})]
    serial,_=ResultCache().batch(analyze_pair,tasks,1)
    cache=ResultCache()
    parallel,mode=cache.batch(analyze_pair,tasks,2)
    assert mode=='2 processes'
    for (a,e,_),(b,e2,hit) in zip(serial,parallel):
        assert e is None and e2 is None and not hit
        for attr in ('complexes','constituents','coverage','statistics','residual'):
            assert_frame_equal(getattr(a,attr),getattr(b,attr))
    again,mode=cache.batch(analyze_pair,tasks,2)
    assert mode=='cached' and all(h for _,_,h in again)
    one,mode=cache.batch(analyze_pair,[tasks[0],((nr,red,CHAINS,BONDS),{'rt_gap':.1})],2)
    assert mode=='serial' and one[0][2] and not one[1][2]


def test_workers_failure_does_not_discard_successful_pairs():
    cache=ResultCache()
    out,mode=cache.batch(int,[(('1',),{}),(('not an int',),{}),(('3',),{})],1)
    assert mode=='serial' and out[0][0]==1 and isinstance(out[1][1],ValueError) and out[2][0]==3


def test_workspaces_and_ss_confirmation_gates():
    tree=ast.parse((UI/'app.py').read_text())
    def name(node):return ast.unparse(node.test) if isinstance(node,ast.If) else ''
    ss=next(n for n in tree.body if name(n)=='ss_open')
    assert any(isinstance(n,ast.Call) and ast.unparse(n.func)=='st.stop' for n in ast.walk(ss))
    app=(UI/'app.py').read_text()
    assert app.index('if ss_open:')<app.index('with st.container(key="bpf_main_analysis")')
    assert 'st.tabs(' not in app and 'analysis_active_module' in app
    ss=(UI/'disulfide_page.py').read_text()
    assert ss.index("if not confirmed:")<ss.index("'Run Disulfide Mapping'")<ss.index('calculated,mode=cached_batch')
    assert 'ss_analysis_signature' in ss
    snap=snapshot_state({'ss_analysis_workers':2,'analysis_active_module':'Modifications','_perf_cache':ResultCache(),'table_columns_x':['a']})
    assert snap['widgets']['ss_analysis_workers']==2 and snap['widgets']['table_columns_x']==['a']
    assert '_perf_cache' not in snap
