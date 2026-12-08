import numpy as np
import pandas as pd
from bpf_postprocess.processing.replicate_comparison import uv_observations, summarize_replicates, reference_matrix
from bpf_postprocess.reports.replicate_labels import UV_METRIC, order_features, uv_id_review, differing_uv_features, label_lines, group_id_text
from bpf_postprocess.ui.replicate_panel import replicate_figure
from bpf_postprocess.reports.replicate_figures import replicate_figure_bytes
from bpf_postprocess.project import snapshot_state, widget_key


def data():
    # Deliberately use nonconsecutive peak numbers and put the largest peak last.
    ref=[(1,5.123,5.,'1:N18-G21'),(2,9.737,25.,'2:R22-R32'),
         (3,10.523,8.,'1:G1-E4'),(4,13.597,10.,'2:F1-E13'),
         (5,19.523,9.,'2:A14-E21'),(6,22.163,12.,'1:Q5-E17'),
         (7,22.470,4.,'1:Q5-E17/2:A14-E21[2ss]'),(8,26.790,27.,'1:Q5-E17(Q5+Gln->Pyro-Glu)'),
         (10,30.000,0.,'')]
    catalog=pd.DataFrame([dict(run=r,sample=r,sample_group='A' if r.startswith('a') else 'B',preparation='Reduced') for r in ('a1','a2','a3','b1','b2','b3')])
    rows=[]
    for run in catalog.run[1:]:
        for no,rt,value,ident in ref:
            status='Matched' if not(run=='b2' and no==1) else 'Reference only'
            label='2:F1-E21' if no==7 and run in ('a2','a3') else ident
            rows.append(dict(target_run=run,reference_uv_peak_no=no,reference_uv_rt_min=rt,reference_main_ms_label=ident,
                reference_included=True,reference_recalculated_uv_area_pct=value,target_recalculated_uv_area_pct=value+.1,
                target_main_ms_label=label,status=status))
    long=pd.DataFrame(rows)
    obs=uv_observations(long,'a1')
    return obs,summarize_replicates(obs,catalog,'Group means')


def test_rt_order_full_labels_and_reference_identity():
    obs,result=data()
    fs=order_features(result.statistics,UV_METRIC,'Retention time')
    assert [int(f.split()[2]) for f in fs]==[1,2,3,4,5,6,7,8,10]
    assert order_features(result.statistics,UV_METRIC,'Mean area')[0]==fs[7]
    assert differing_uv_features(result)=={fs[6]}
    audit=uv_id_review(result)
    assert len(audit)==len(obs)==53
    assert audit.id_differs_from_reference.sum()==2
    assert '2:F1-E21 (2 RAW)' in group_id_text(audit,'A',fs[6])
    assert 'No reference MS ID' in label_lines(fs[-1],UV_METRIC)
    assert ''.join(label_lines(fs[7],UV_METRIC)[1:])=='1:Q5-E17(Q5+Gln->Pyro-Glu)'
    assert label_lines(fs[6],UV_METRIC,True)[0].endswith('*')
    w=reference_matrix(result,'A').set_index('feature')
    assert w.loc[fs[0],'n | B']==2 and w.loc[fs[0],'n_expected | B']==3
    assert w.loc[fs[6],'mean | A [REFERENCE]']==np.mean([4.,4.1,4.1])


def test_all_tick_labels_match_bars_and_export_modes():
    _,result=data();fs=order_features(result.statistics,UV_METRIC,'Retention time')
    for angle in (0,45,90):
        fig=replicate_figure(result,fs,UV_METRIC,angle)
        assert len(fig.layout.xaxis.ticktext)==len(fs)
        assert fig.layout.xaxis.ticktext[0].startswith('Peak 1 · 5.123 min')
        assert 'Peak 10' in fig.layout.xaxis.ticktext[-1]
        assert 'No reference MS ID' in fig.layout.xaxis.ticktext[-1]
        assert '*' in fig.layout.xaxis.ticktext[6]
        assert fig.layout.xaxis.ticklabeloverflow=='allow' and fig.layout.xaxis.automargin
        assert fig.layout.xaxis.tickangle==-angle and fig.layout.title.text.endswith('Reduced')
        assert 'reference' in fig.layout.xaxis.title.text.lower()
        assert fig.data[2].text[0]=='n=2/3'
        assert fig.data[0].customdata[6][3]==fs[6]
        assert '2:F1-E21' in fig.data[0].customdata[6][4]
        assert np.allclose(fig.data[0].y,result.statistics[result.statistics.entity.eq('A')].set_index('feature').reindex(fs)['mean'])
    for angle in (0,90):
        assert replicate_figure_bytes(result,fs,UV_METRIC,'png',angle).startswith(b'\x89PNG')
        svg=replicate_figure_bytes(result,fs,UV_METRIC,'svg',angle)
        assert b'<svg' in svg and b'Peak 1' in svg and b'Peak 10' in svg and b'Reduced' in svg


def test_plot_options_persist_not_buttons():
    state={'rep_cmp_order_uv_test':'Retention time','rep_cmp_angle_uv_test':'90°','rep_cmp_uv_test_Group means_all':True,'rep_cmp_uv_test_Group means_clear':True}
    assert snapshot_state(state)['widgets']=={'rep_cmp_order_uv_test':'Retention time','rep_cmp_angle_uv_test':'90°'}
