import math
import pandas as pd
import pytest
import plotly.graph_objects as go
from bpf_postprocess.processing.filters import filter_components
from bpf_postprocess.processing.id_types import UNAVAILABLE_ID_TYPE
from bpf_postprocess.ui.id_filters import id_options
from bpf_postprocess.reports.chromatogram_layout import axis_range,data_range,label_lanes,add_peak_labels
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
    peaks=[{'rt':10,'label':peptide,'y':1} for i in range(12)]
    lanes,strip=label_lanes(peaks,(9,11))
    assert len(lanes)==12
    assert all(p['lines'][0]=='10.000 min' for p in lanes)
    assert all(''.join(''.join(p['lines'][1:]).split())==''.join(peptide.split()) for p in lanes)
    assert all(a['offset']+a['height']<=b['offset'] for a,b in zip(lanes,lanes[1:]))
    assert strip>=lanes[-1]['offset']+lanes[-1]['height']
    assert not label_lanes(peaks,(11,12))[0]


def test_range_display_only_and_export():
    _,_,m=example()
    trace=UVData('trace:a','x.txt','sample','UV_VIS_1',214,{},pd.DataFrame({'time_min':[0,5,6,7,10],'signal_mau':[0,100,200,50,-1]}))
    before=m.peaks.copy(deep=True)
    fig=chromatogram_plot(trace,m.peaks,'All identified peptides',x_range=(4.5,6.2),y_range=(-10,20))
    assert list(fig.layout.xaxis.range)==[4.5,6.2]
    assert list(fig.layout.yaxis.range)==[-10,20]
    assert len(fig.layout.annotations)==2
    assert '5.000 min' in fig.layout.annotations[0].text
    assert '6.000 min' in fig.layout.annotations[1].text
    assert fig.layout.annotations[0].yshift<fig.layout.annotations[1].yshift
    assert chromatogram_bytes(trace,m.peaks,x_range=(4.5,6.2),y_range=(-10,20)).startswith(b'\x89PNG')
    assert b'<svg' in chromatogram_bytes(trace,m.peaks,ext='svg',x_range=(4.5,6.2),y_range=(-10,20))
    pd.testing.assert_frame_equal(before,m.peaks)
    assert list(fig.data[0].y)==trace.data.signal_mau.tolist()
    assert not chromatogram_plot(trace,m.peaks,'No labels').layout.annotations


def test_overlay_keeps_original_axes_and_data():
    fig=go.Figure(go.Scatter(x=[1,2],y=[-1,4]))
    out=add_peak_labels(fig,[{'rt':1.5,'label':'Peak 1','y':2}],(1,2),(-2,5))
    assert len(out.layout.annotations)==1 and not fig.layout.annotations
    assert out.layout.margin.t>50
    assert list(out.data[0].y)==[-1,4]
