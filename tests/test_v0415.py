from pathlib import Path
import pandas as pd
import pytest
from plotly.subplots import make_subplots


def test_original_corrected_markers_keep_colors_and_ms_axis():
    from bpf_postprocess.reports.chromatogram_layout import add_ms_group_markers
    groups = pd.DataFrame({'ms_rt_min':[10.,11.], 'ms_group_area':[1e6,2e6], 'identification':['A','B']})
    fig=add_ms_group_markers(make_subplots(specs=[[{'secondary_y':True}]]), groups, .1)
    original, corrected=fig.data
    assert original.marker.color=='#1764c0' and corrected.marker.color=='#d62728'
    assert original.marker.symbol=='x' and corrected.marker.symbol=='circle'
    assert original.yaxis==corrected.yaxis=='y2'
    assert list(original.x)==[10.,11.]
    assert list(corrected.x)==pytest.approx([9.9,10.9])
    assert list(original.y)==list(corrected.y)==[1e6,2e6]
    assert len(add_ms_group_markers(make_subplots(specs=[[{'secondary_y':True}]]),groups,None).data)==1


def test_custom_expansion_removed_from_ui():
    root=Path(__file__).parents[1]/'src/bpf_postprocess/ui'
    for name in ['table_columns.py','chromatogram_view.py']:
        text=(root/name).read_text()
        assert 'expanded_view' not in text
        assert 'full window' not in text
    assert 'position: fixed' not in (root/'expanded_view.py').read_text()
    assert 'st.plotly_chart' in (root/'chromatogram_view.py').read_text()
    assert 'st.data_editor' in (root/'table_columns.py').read_text()


def test_alignment_auto_axes_match_original_mode_and_manual_limits():
    import plotly.graph_objects as go
    from bpf_postprocess.reports.chromatogram_layout import add_peak_labels
    fig=make_subplots(specs=[[{'secondary_y':True}]])
    fig.add_trace(go.Scatter(x=[0,1,2],y=[0,10,0]),secondary_y=False)
    fig.add_trace(go.Scatter(x=[1.1],y=[2e7]),secondary_y=True)
    labels=[dict(rt=1,y=10,rt_only=True)]
    out=add_peak_labels(fig,labels,(0,2),native_auto_x=True,native_auto_y=True)
    assert out.layout.xaxis.range is None and out.layout.xaxis.autorange
    lo,hi=out.layout.yaxis.range
    ml,mh=out.layout.yaxis2.range
    assert -lo/(hi-lo)==pytest.approx(-ml/(mh-ml))
    assert mh>2e7
    assert list(out.data[1].x)==[1.1] and list(out.data[1].y)==[2e7]
    assert out.layout.annotations[0].y==10
    manual=add_peak_labels(fig,labels,(0.5,1.5),(0,20))
    assert list(manual.layout.xaxis.range)==[0.5,1.5]
    assert list(manual.layout.yaxis.range)==[0,20]
