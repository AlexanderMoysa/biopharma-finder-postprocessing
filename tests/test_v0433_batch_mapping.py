import io
import zipfile
import pytest
from matplotlib import pyplot as plt
from bpf_postprocess.processing.coverage import calculate_coverage
from bpf_postprocess.reports import coverage_map as cm
from test_bf_quantitation import REF, RUN, synthetic_rows


def test_batch_progress_and_png_only_preserves_tables():
    report=calculate_coverage(synthetic_rows(),RUN,REF)
    progress=[]
    with zipfile.ZipFile(io.BytesIO(cm.mapping_package([report,report],formats=('png',),progress=lambda *x:progress.append(x)))) as z:
        names=z.namelist()
        assert z.testzip() is None
        assert sum(n.endswith('.png') for n in names)==4
        assert sum(n.endswith('.xlsx') for n in names)==2
        assert sum(n.endswith('MappedSegments.csv') for n in names)==2
        assert not any(n.endswith(('.svg','.pdf')) for n in names)
    assert progress[0][0:2]==(0,6)
    assert progress[-1]==(6,6,'ZIP archive complete')
    assert [x[0] for x in progress]==sorted(x[0] for x in progress)
    assert any('RAW 2/2' in x[2] for x in progress)


def test_full_batch_builds_each_view_once_and_tables_once(monkeypatch):
    report=calculate_coverage(synthetic_rows(),RUN,REF)
    figures=[]; tables=[]
    original=cm.build_coverage_figure; original_tables=cm.report_tables
    def build(*args,**kwargs):
        figures.append(kwargs['view_mode']);return original(*args,**kwargs)
    def table(r):
        tables.append(r.run);return original_tables(r)
    monkeypatch.setattr(cm,'build_coverage_figure',build)
    monkeypatch.setattr(cm,'report_tables',table)
    with zipfile.ZipFile(io.BytesIO(cm.mapping_package([report]))) as z:
        for ext in ('png','svg','pdf'):
            assert sum(n.endswith('.'+ext) for n in z.namelist())==2
    assert figures==['compact','detailed']
    assert tables==[report.run]


def test_export_error_is_contextual_and_closes_figure(monkeypatch):
    report=calculate_coverage(synthetic_rows(),RUN,REF)
    before=set(plt.get_fignums())
    from matplotlib.figure import Figure
    def fail(*args,**kwargs):raise OSError('synthetic image failure')
    monkeypatch.setattr(Figure,'savefig',fail)
    with pytest.raises(RuntimeError,match=r'compact PNG: synthetic image failure') as e:
        cm.mapping_package([report])
    assert report.run in str(e.value)
    assert set(plt.get_fignums())==before
    with pytest.raises(ValueError,match='No valid RAW'):cm.mapping_package([])
    with pytest.raises(ValueError,match='supported mapping formats'):cm.mapping_package([report],formats=('jpg',))
