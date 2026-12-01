import pytest
import plotly.graph_objects as go
from bpf_postprocess.reports.chromatogram_layout import add_peak_labels, label_positions, fit_auto_labels, label_extent


def test_exact_x_for_dense_labels_and_upward_only():
    rt=[13.043383,13.26005,13.71505,14.033,14.43505,17.26005,18.15505,18.342,18.62005,19.275,19.342,19.64005,19.815,19.931716,20.4667]
    y=[12,10,14,8,90,380,360,4,8,8,9,10,8,70,12]
    labels=[dict(rt=x,y=v,label='1:N18-G21/2:F1-E13[1ss]',show_peptide=True) for x,v in zip(rt,y)]
    fig=go.Figure(go.Scatter(x=rt,y=y))
    out=add_peak_labels(fig,labels,(10,24))
    assert [a.x for a in out.layout.annotations]==rt
    assert [a.y for a in out.layout.annotations]==[v+10 for v in y]
    assert all(a.xshift==0 and a.yshift>=0 and a.xanchor=='center' and not a.showarrow for a in out.layout.annotations)
    assert any(a.yshift>0 for a in out.layout.annotations)
    assert list(out.data[0].x)==rt and list(out.data[0].y)==y


def test_close_rt_labels_stack_without_horizontal_shift():
    labels=[dict(rt=10+i*.001,y=10,label='P',show_peptide=True) for i in range(3)]
    yr,h,positions=fit_auto_labels([0,10],labels,(9,11),750,420)
    assert [p['rt'] for p,_,_,_ in positions]==[p['rt'] for p in labels]
    assert all(y==20 for _,_,y,_ in positions)
    assert positions[0][3]==0 and positions[1][3]>0 and positions[2][3]>positions[1][3]
    assert label_extent(positions,yr,h)<=h


def test_manual_ranges_and_no_label_displacement_for_isolated_peak():
    fig=go.Figure(go.Scatter(x=[0,5,10],y=[0,100,0]))
    out=add_peak_labels(fig,[dict(rt=5,y=100)],(0,10),(0,200))
    a=out.layout.annotations[0]
    assert (a.x,a.y,a.xshift,a.yshift)==(5,110,0,0)
    assert list(out.layout.xaxis.range)==[0,10]
    assert list(out.layout.yaxis.range)==[0,200]
