import numpy as np
import pandas as pd
import pytest
from test_uv_ms_mapping import example
from bpf_postprocess.processing.ms_association import ms_association, INCLUDED, EXCLUDED, MISSING, MIXED
from bpf_postprocess.processing.uv_ms_mapping import map_uv_ms
from bpf_postprocess.reports.uv_ms_figures import chromatogram_plot, statistics_bytes
from bpf_postprocess.importers.uv_chromatogram_importer import UVData


def test_counts_area_and_exclusions():
    ms,_,m=example(exclusions={2:'exclude'})
    original=m.components.copy(deep=True)
    d,g,c,s=ms_association(m)
    assert len(d)==7 and d.component_no.is_unique
    assert c.ms_area.sum()==210
    assert c.set_index('category').loc[INCLUDED,'ms_area']==180
    assert c.set_index('category').loc[EXCLUDED,'ms_area']==25
    assert c.set_index('category').loc[MISSING,'ms_area']==1
    assert c.ms_area_pct.sum()==pytest.approx(100)
    assert g.component_count.sum()==6 and g.ms_area.sum()==209
    assert s.group_count.sum()==len(g)
    pd.testing.assert_frame_equal(original,m.components)
    assert statistics_bytes(s[['category','group_count']].merge(c[['category','ms_area_pct']],on='category'),fields=('group_count','ms_area_pct')).startswith(b'\x89PNG')


def test_mixed_group_preserves_component_assignments():
    _,_,m=example(exclusions={2:'exclude'})
    d,g,c,s=ms_association(m,gap=1)
    assert MIXED in g.category.tolist()
    assert g.included_associated_ms_area.sum()==180
    assert c.set_index('category').loc[INCLUDED,'ms_area']==180
    assert len(d)==7


def test_empty_and_duplicate():
    ms,i,m=example()
    empty=map_uv_ms(ms.iloc[:0],i,.125,experiment='e',raw_file='sample_1.raw')
    d,g,c,s=ms_association(empty)
    assert d.empty and g.empty and c.ms_area_pct.isna().all() and s.count_pct.isna().all()
    m.components=pd.concat([m.components,m.components.iloc[:1]])
    with pytest.raises(ValueError): ms_association(m)


def test_vertical_peptide_and_rt_without_duplicate_key():
    _,_,m=example(); trace=UVData('trace:a','x.txt','sample','UV_VIS_1',214,{},pd.DataFrame({'time_min':[0,5,6,7,10],'signal_mau':[0,100,200,50,-1]}))
    fig=chromatogram_plot(trace,m.peaks,'All identified peptides')
    assert all(t.type!='table' for t in fig.data)
    assert any('1:G1-E4' in a.text for a in fig.layout.annotations)
    assert all(not a.showarrow and a.yanchor=='bottom' and a.textangle==-90 for a in fig.layout.annotations)
    assert all(a.y>=base for a,base in zip(fig.layout.annotations,[110,210,60]))
    assert fig.layout.annotations[1].x==6 and fig.layout.annotations[1].y==210
    assert list(fig.data[0].y)==trace.data.signal_mau.tolist()
