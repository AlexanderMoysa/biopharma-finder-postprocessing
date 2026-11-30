import pandas as pd
import pytest
import plotly.graph_objects as go
from view_helpers import filter_id_types, id_values, axis_range, label_lanes, annotate_chromatogram, UNAVAILABLE


def test_independent_filters():
    df = pd.DataFrame({'id_type':['Full','MS2','Full','NoID',None], 'id_type_overall':['Both','Both','Full','NoID',None]})
    assert list(filter_id_types(df,['Full'],['Both']).index) == [0]
    assert list(filter_id_types(df,None,['Both']).index) == [0,1]
    assert filter_id_types(df,[],None).empty
    assert list(filter_id_types(df,[UNAVAILABLE],[UNAVAILABLE]).index) == [4]
    assert len(filter_id_types(df)) == 5
    assert id_values(pd.DataFrame(index=[1]), 'missing').iloc[0] == UNAVAILABLE


@pytest.mark.parametrize('bad', [(1,1),(3,2),(0,float('inf'))])
def test_bad_limits(bad):
    with pytest.raises(ValueError):
        axis_range(*bad)


def test_dense_labels():
    peaks = [{'rt':10+i*.001,'intensity':5,'label':'B22-B32 (GasPhase-y9)'} for i in range(10)]
    labels = label_lanes(peaks, (9,12))
    assert len(labels) == 10
    assert len({p['lane'] for p in labels}) == 10
    assert labels[0]['lines'][0] == '10.000 min'
    assert not label_lanes(peaks,(11,12))


def test_figure_does_not_change_source():
    fig=go.Figure(go.Scatter(x=[0,1,2],y=[0,10,0]))
    out=annotate_chromatogram(fig,[{'rt':1,'intensity':10,'label':'B22-B32'}],(0,2),(0,12))
    assert len(out.layout.annotations)==1
    assert list(out.layout.xaxis.range)==[0,2]
    assert list(out.layout.yaxis.range)==[0,12]
    assert not fig.layout.annotations
    assert list(out.data[0].y)==[0,10,0]
