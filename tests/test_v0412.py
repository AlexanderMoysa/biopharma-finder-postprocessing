import math
import pandas as pd
import pytest
import plotly.graph_objects as go
from bpf_postprocess.processing.filters import filter_components
from bpf_postprocess.processing.id_types import UNAVAILABLE_ID_TYPE
from bpf_postprocess.ui.id_filters import id_options
from bpf_postprocess.reports.chromatogram_layout import axis_range,data_range,visible_peaks,add_peak_labels
from bpf_postprocess.reports.uv_ms_figures import chromatogram_plot,chromatogram_bytes
from bpf_postprocess.importers.uv_chromatogram_importer import UVData
from test_uv_ms_mapping import example


def test_independent_id_filters():
    df=pd.DataFrame({'id_type':['Full','MS2','Full','NoID',None], 'id_type_overall':['Both','Both','Full','NoID',None]})
    assert list(filter_components(df,id_types=['Full'],id_types_overall=['Both']).index)==[0]
    assert list(filter_components(df,id_types_overall=['Both']).index)==[0,1]
    assert filter_components(df,id_types_overall=[]).empty
    assert list(filter_components(df,id_types_overall=[UNAVAILABLE_ID_TYPE]).index)==[4]
    assert id_options(df,'id_type',['Full','MS2','NoID'])==['Full','MS2','NoID',UNAVAILABLE_ID_TYPE]
    assert id_options(df,'id_type_overall',['Full','MS2','Both','NoID'])==['Full','MS2','Both','NoID',UNAVAILABLE_ID_TYPE]
    assert len(filter_components(df,id_types=id_options(df,'id_type',['Full','MS2','NoID']),id_types_overall=id_options(df,'id_type_overall',['Full','MS2','Both','NoID'])))==len(df)


def test_missing_overall_not_noid():
    df=pd.DataFrame({'id_type':['Full']})
    assert filter_components(df,id_types_overall=['NoID']).empty
    assert len(filter_components(df,id_types_overall=[UNAVAILABLE_ID_TYPE]))==1


@pytest.mark.parametrize('bad',[(1,1),(3,2),(0,float('inf')),(float('nan'),1)])
def test_axis_validation(bad):
    with pytest.raises(ValueError): axis_range(*bad)


def test_signed_and_constant_ranges():
    assert data_range([-3.,2.,float('nan')])==(-3.,2.)
    lo,hi=data_range([5,5]); assert lo<5<hi
    assert data_range([])==(0.,1.)


def test_coincident_rt_full_labels_preserved():
    peptide='1:Q5-E17/2:F1-E13[2ss] (Oxidation); 2:R22-R31[nonspecific]'
    peaks=[{'rt':10,'label':peptide,'y':1} for i in range(25)]
    fig=go.Figure(go.Scatter(x=[9,10,11],y=[0,1,0]))
    out=add_peak_labels(fig,peaks,(9,11))
    assert len(out.layout.annotations)==1  # coincident apexes share a single RT label
    assert all(a.x==10 and a.y==11 and a.yref=='y' and a.yanchor=='bottom' and not a.showarrow for a in out.layout.annotations)
    assert all(a.text=='10.000' for a in out.layout.annotations)
    assert out.layout.height==560
    assert not list(visible_peaks(peaks,(11,12)))


def test_range_display_only_and_export():
    _,_,m=example()
    trace=UVData('trace:a','x.txt','sample','UV_VIS_1',214,{},pd.DataFrame({'time_min':[0,5,6,7,10],'signal_mau':[0,100,200,50,-1]}))
    before=m.peaks.copy(deep=True)
    fig=chromatogram_plot(trace,m.peaks,'All identified peptides',x_range=(4.5,6.2),y_range=(-10,400))
    assert list(fig.layout.xaxis.range)==[4.5,6.2]
    assert list(fig.layout.yaxis.range)==[-10,400]
    assert len(fig.layout.annotations)==2
    assert '5.000' in fig.layout.annotations[0].text
    assert '6.000' in fig.layout.annotations[1].text
    assert all(a.yref=='y' and a.yanchor=='bottom' and not a.showarrow for a in fig.layout.annotations)
    assert all(a.y>=base for a,base in zip(fig.layout.annotations,[110,210]))
    assert chromatogram_bytes(trace,m.peaks,x_range=(4.5,6.2),y_range=(-10,400)).startswith(b'\x89PNG')
    assert b'<svg' in chromatogram_bytes(trace,m.peaks,ext='svg',x_range=(4.5,6.2),y_range=(-10,400))
    pd.testing.assert_frame_equal(before,m.peaks)
    assert list(fig.data[0].y)==trace.data.signal_mau.tolist()
    assert not chromatogram_plot(trace,m.peaks,'No labels').layout.annotations


def test_overlay_keeps_original_axes_and_data():
    fig=go.Figure(go.Scatter(x=[1,2],y=[-1,4]))
    out=add_peak_labels(fig,[{'rt':1.5,'label':'Peak 1','y':2}],(1,2),(-2,30))
    assert len(out.layout.annotations)==1 and not fig.layout.annotations
    assert out.layout.plot_bgcolor=='white' and out.layout.paper_bgcolor=='white'
    assert out.layout.annotations[0].y==12
    assert out.layout.annotations[0].yref=='y'
    assert list(out.data[0].y)==[-1,4]


def test_manual_viewport_preserves_limits_and_reports_insufficient_headroom():
    fig=go.Figure(go.Scatter(x=[1,2,3],y=[1,100,2]))
    out=add_peak_labels(fig,[dict(rt=1,y=1,label='Peak 1'),dict(rt=2,y=100,label='Peak 2'),dict(rt=3,y=2,label='Peak 3')],(1,3),(0,10))
    assert not out.layout.annotations
    assert out.layout.meta['peak_labels']['omitted']==2
    assert list(out.layout.yaxis.range)==[0,10]
    assert list(out.data[0].y)==[1,100,2]


def test_raw_rt_labels_use_peak_coordinates_and_compact_height():
    x=[9,10,10.1,10.2,11]
    y=[0,5,4,3,0]
    fig=go.Figure(go.Scatter(x=x,y=y))
    fig.update_layout(height=400)
    out=add_peak_labels(fig,[dict(rt=r,y=v,label=f'Peak {i}',rt_only=True) for i,(r,v) in enumerate(zip(x[1:4],y[1:4]))],(9,11))
    assert out.layout.height==400
    assert [a.text for a in out.layout.annotations]==['10.000','10.100','10.200']
    assert [a.y for a in out.layout.annotations]==[15,14,13]
    assert all(a.yref=='y' and a.yanchor=='bottom' and not a.showarrow and a.textangle==-90 for a in out.layout.annotations)
    assert all(a.yanchor=='bottom' for a in out.layout.annotations)


def test_dual_axis_not_used_for_uv_scaling():
    from plotly.subplots import make_subplots
    fig=make_subplots(specs=[[{'secondary_y':True}]])
    fig.add_trace(go.Scatter(x=[0,1,2],y=[0,100,0]),secondary_y=False)
    fig.add_trace(go.Scatter(x=[1],y=[1e9]),secondary_y=True)
    out=add_peak_labels(fig,[dict(rt=1,y=100,label='UV peak 1',rt_only=True)],(0,2))
    assert 100<out.layout.yaxis.range[1]<200
    assert out.layout.yaxis2.range[1]>1e9
    assert out.layout.annotations[0].yref=='y'
