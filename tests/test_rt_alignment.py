import os
from pathlib import Path
import numpy as np
import pandas as pd
import pytest
from bpf_postprocess.processing.rt_alignment import AlignmentSettings, estimate_delay, review_landmarks, corrected_ms
from bpf_postprocess.processing.sample_matching import match_uv
from bpf_postprocess.importers.uv_chromatogram_importer import UVData, read_uv_chromatogram


def synthetic(offset=.12):
    t=np.arange(0,20,.002); peaks=[3.,6.2,11.1,15.7]; y=sum(30*np.exp(-((t-p)/.04)**2) for p in peaks)+.01*t
    trace=UVData('trace:a','x.txt','sample','UV_VIS_1',214,{'injection information':{'Number':'49'}},pd.DataFrame({'time_min':t,'signal_mau':y}))
    ms=pd.DataFrame([{'rt_min':p+offset+e,'ms_area':a,'identified':True,'confidence_pct':99,'component_no':i*2+j,'identification':str(i),'rt_start_min':p+offset-.05,'rt_stop_min':p+offset+.05} for i,p in enumerate(peaks) for j,(e,a) in enumerate([(0,1000),(.002,400)])])
    return ms,trace

@pytest.mark.parametrize('offset',[.12,-.18,0.])
def test_constant_offset_and_preserve_original(offset):
    ms,t=synthetic(offset); r=estimate_delay(ms,t)
    assert r.delay_min==pytest.approx(offset,abs=.002) and len(r.landmarks)==4
    assert r.status=='Needs verification'
    assert r.landmarks.component_count.tolist()==[2]*4
    before=ms.copy(deep=True); out=corrected_ms(ms,r.delay_min)
    pd.testing.assert_frame_equal(ms,before)
    assert np.allclose(out.corrected_rt_start_min,ms.rt_start_min-r.delay_min)
    assert review_landmarks(r,r.delay_min).in_tolerance_one_to_one.all()


def test_outlier_and_insufficient():
    ms,t=synthetic(); ms.loc[ms.component_no>=6,'rt_min']+=.2
    r=estimate_delay(ms,t); assert r.delay_min==pytest.approx(.12,abs=.002) and len(r.landmarks)==3
    assert review_landmarks(r,r.delay_min).in_tolerance_one_to_one.sum()==3
    assert estimate_delay(ms.iloc[:2],t).delay_min is None
    assert estimate_delay(ms).delay_min is None


def test_integration_only_and_competing_offset():
    ms,t=synthetic(); integ=UVData('integration:a','x.xls','sample','UV_VIS_1',214,{},pd.DataFrame({'rt_min':[3,6.2,11.1,15.7],'peak_no':[1,2,3,4]}))
    r=estimate_delay(ms,integration=integ); assert r.delay_min==pytest.approx(.12); assert 'Integration RT only' in r.warnings[0]


def test_number_match_and_mismatch():
    _,t=synthetic(); runs=[('e','sample_48.raw'),('e','sample_49.raw')]
    m=match_uv(runs,[],[t]); assert m.loc[m.raw_file=='sample_49.raw','trace_id'].iloc[0]==t.source_id
    assert m.loc[m.raw_file=='sample_48.raw','trace_id'].iloc[0]==''
    m=match_uv(runs[:1],[],[t]); assert 'Injection number mismatch' in m.ms_status.tolist()
    m=match_uv(runs[:1],[],[t],{t.source_id:runs[0]}); assert m.iloc[0].trace_status=='Manual match'


def test_actual_native_alignment():
    path=os.getenv('BPF_TEST_UV_DIR')
    if not path: pytest.skip('Set BPF_TEST_UV_DIR for original experimental inputs')
    from bpf_postprocess.importers.loader import load_files
    p=Path(path); ds=load_files([p/'4197_6h_reduced_non_reduced_peptide.resultsbpf'])
    for fname,raw,delay,n,max_res in [('6.txt','4197p26_6h_digest_47.raw',7.165661,7,.28),('8.txt','4197p26_with_DTT_6h_digest_49.raw',7.200094,6,.48)]:
        trace=read_uv_chromatogram((p/fname).read_bytes(),fname); ms=ds.data[ds.data.raw_file==raw]
        res=estimate_delay(ms,trace); assert res.delay_min*60==pytest.approx(delay,abs=.001)
        assert len(res.landmarks)==n and res.landmarks.residual_sec.abs().max()<=max_res
        assert review_landmarks(res,res.delay_min).in_tolerance_one_to_one.sum()==n
