"""Regression tests for the revised priority-based peak label layout."""
from itertools import combinations
import pytest
import plotly.graph_objects as go
from bpf_postprocess.reports.chromatogram_layout import (
    add_peak_labels, label_positions, fit_auto_labels, label_extent, segments_intersect,
    _overlap, _segment_box, MAX_X_SHIFT, MAX_Y_SHIFT,
)


def test_highest_peak_wins_and_leaders_are_collision_free():
    rt=[13.043383,13.26005,13.71505,14.033,14.43505,17.26005,18.15505,18.342,18.62005,19.275,19.342,19.64005,19.815,19.931716,20.4667]
    y=[12,10,14,8,90,380,360,4,8,8,9,10,8,70,12]
    labels=[dict(rt=x,y=v,label='1:N18-G21/2:F1-E13[1ss]',show_peptide=True) for x,v in zip(rt,y)]
    yr,h,positions=fit_auto_labels(y,labels,(10,24),750,420)
    highest=next(q for q in positions if q.peak['rt']==17.26005)
    assert (highest.dx,highest.dy,highest.x,highest.y)==(0,0,17.26005,390)
    assert highest.leader is None and not highest.compact
    assert h==420 and yr[1]<=380+.65*(380-4)+1e-8
    assert any(q.leader for q in positions)
    assert all(abs(q.dx)<=MAX_X_SHIFT and 0<=q.dy<=MAX_Y_SHIFT for q in positions)
    assert all(bool(q.leader)==bool(q.dx or q.dy) for q in positions)
    assert label_extent(positions,yr,h)<=h
    for a,b in combinations(positions,2):
        assert not _overlap(a.box,b.box)
        if a.leader: assert not _segment_box(a.leader,b.box)
        if b.leader: assert not _segment_box(b.leader,a.box)
        if a.leader and b.leader: assert not segments_intersect(a.leader,b.leader)
    fig=go.Figure(go.Scatter(x=rt,y=y,mode='markers'))
    out=add_peak_labels(fig,labels,(10,24))
    assert list(out.data[0].x)==rt and list(out.data[0].y)==y
    assert len(out.layout.annotations)+out.layout.meta['peak_labels']['omitted']==len(labels)
    for shape in out.layout.shapes:
        assert shape.x0 in rt and shape.y0==y[rt.index(shape.x0)]
    assert len(out.layout.shapes)==sum(1 for a in out.layout.annotations if any(s.x1==a.x and s.y1==a.y for s in out.layout.shapes))


def test_close_rt_priority_does_not_depend_on_input_order():
    labels=[dict(rt=10+i*.001,y=10+i*3,label='P',show_peptide=True) for i in range(3)]
    yr,h,positions=fit_auto_labels([0,16],labels,(9,11),750,420)
    other=label_positions(list(reversed(labels)),(9,11),yr,750,h)
    assert positions==other
    q=next(q for q in positions if q.peak['rt']==10.002)
    assert q.x==10.002 and q.y==26 and q.leader is None
    assert all(q.box[3]<=h for q in positions)


def test_manual_ranges_and_no_label_displacement_for_isolated_peak():
    fig=go.Figure(go.Scatter(x=[0,5,10],y=[0,100,0]))
    out=add_peak_labels(fig,[dict(rt=5,y=100)],(0,10),(0,200))
    a=out.layout.annotations[0]
    assert (a.x,a.y,a.xshift,a.yshift)==(5,110,0,0)
    assert not out.layout.shapes
    assert list(out.layout.xaxis.range)==[0,10]
    assert list(out.layout.yaxis.range)==[0,200]


def test_segment_crossing_and_collinear_touch():
    assert segments_intersect(((0,0),(2,2)),((0,2),(2,0)))
    assert segments_intersect(((0,0),(2,0)),((1,0),(3,0)))
    assert not segments_intersect(((0,0),(2,0)),((0,1),(2,1)))


def test_compact_fallback_and_no_unbounded_axis_expansion():
    labels=[dict(rt=10,y=100,label='Very long peptide annotation '*20,show_peptide=True)]
    out=add_peak_labels(go.Figure(go.Scatter(x=[9,10,11],y=[0,100,0])),labels,(9,11),(0,140))
    assert out.layout.annotations[0].text=='10.000'
    assert out.layout.meta['peak_labels']=={'visible':1,'compact':1,'omitted':0}
    assert 'Very long peptide' in out.layout.annotations[0].hovertext
    assert list(out.layout.yaxis.range)==[0,140]
