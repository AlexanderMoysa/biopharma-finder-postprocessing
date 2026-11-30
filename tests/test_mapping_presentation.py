"""The v0.4.6 presentation changes do not alter calculated data."""
from io import BytesIO
from pathlib import Path
from urllib.parse import unquote
from xml.etree import ElementTree as ET
import ast
import zipfile

import matplotlib.colors as colors
from matplotlib import pyplot as plt
import pandas as pd
import pytest

from bpf_postprocess.processing.coverage import calculate_coverage
from bpf_postprocess.reports.coverage_map import (
    RECOVERY_BINS, build_coverage_figure, coverage_figure_bytes, mapping_package,
)
from bpf_postprocess.ui.mapping_button import (
    MAPPING_BUTTON_LABEL, MAPPING_BUTTON_KEYS, PROTEIN_RIBBON_SVG, mapping_button_css,
)
from test_bf_quantitation import REF, RUN, synthetic_rows


@pytest.mark.parametrize('preparation,mode,expected_recovery', [
    ('Reduced', 'compact', True), ('Non-reduced', 'compact', True),
    ('Unspecified', 'compact', False), ('Reduced', 'detailed', False),
    ('Non-reduced', 'detailed', False),
])
def test_figure_presentation(preparation, mode, expected_recovery):
    report = calculate_coverage(synthetic_rows().assign(preparation=preparation), RUN, REF)
    if expected_recovery:
        assert report.quantitation.available
    original_summary = report.summary.copy(deep=True)
    fig = build_coverage_figure(report, residues_per_row=25, view_mode=mode)
    try:
        ax = fig.axes[0]
        labels = [t.get_text() for t in ax.texts]
        assert not any('BF-style compact  |' in t or 'Detailed  |' in t or
                       'Recovery and Abundance (experimental)' in t or
                       'Counts/areas include' in t or 'self-weighted mean' in t for t in labels)
        assert 'Sequence Coverage Map' in labels
        groups = {p.get_gid(): p for p in ax.patches if (p.get_gid() or '').startswith('legend-group-')}
        swatches = [p for p in ax.patches if (p.get_gid() or '').startswith('legend-swatch-')]
        assert len(swatches) == 10
        if expected_recovery:
            assert 'Color code for peptide recovery' in labels
            assert all(f'>{threshold:.1f}%' in labels for threshold, _ in RECOVERY_BINS)
            assert [colors.to_hex(p.get_facecolor()) for p in swatches] == [c for _, c in RECOVERY_BINS]
            assert set(groups) == {'legend-group-good','legend-group-fair','legend-group-poor'}
            for name, first, last in [('good',0,2),('fair',3,5),('poor',6,9)]:
                group = groups[f'legend-group-{name}']
                assert name in labels
                assert group.get_x() == pytest.approx(swatches[first].get_x())
                assert group.get_x()+group.get_width() == pytest.approx(swatches[last].get_x()+swatches[last].get_width())
        else:
            assert 'Color code for relative peptide MS area' in labels
            assert 'Color code for peptide recovery' not in labels
            assert not groups
    finally:
        plt.close(fig)
    pd.testing.assert_frame_equal(report.summary, original_summary)


def test_shared_renderer_exports_and_batch_svg_labels():
    report = calculate_coverage(synthetic_rows(), RUN, REF)
    for mode, heading in [('compact','Color code for peptide recovery'),('detailed','Color code for relative peptide MS area')]:
        assert coverage_figure_bytes(report,'png',view_mode=mode).startswith(b'\x89PNG')
        assert coverage_figure_bytes(report,'pdf',view_mode=mode).startswith(b'%PDF')
        svg = coverage_figure_bytes(report,'svg',view_mode=mode).decode('utf-8')
        assert heading in svg
        assert 'Recovery and Abundance (experimental)' not in svg
        assert 'Selected eligible regions' not in svg
    with zipfile.ZipFile(BytesIO(mapping_package([report]))) as archive:
        compact = next(n for n in archive.namelist() if n.endswith('sequence_coverage_compact.svg'))
        assert b'Color code for peptide recovery' in archive.read(compact)
        assert b'legend-group-good' in archive.read(compact)


def test_local_protein_ribbon_is_used_by_both_buttons():
    root = ET.fromstring(PROTEIN_RIBBON_SVG)
    assert root.tag.endswith('svg')
    assert len(root) >= 3
    css = mapping_button_css()
    assert PROTEIN_RIBBON_SVG in unquote(css)
    assert 'https://' not in css
    app = Path(__file__).parents[1] / 'src/bpf_postprocess/ui/app.py'
    tree = ast.parse(app.read_text(encoding='utf-8'))
    calls = [n for n in ast.walk(tree) if isinstance(n,ast.Call) and
             isinstance(n.func,ast.Attribute) and n.func.attr=='button' and
             n.args and isinstance(n.args[0],ast.Name) and n.args[0].id=='MAPPING_BUTTON_LABEL']
    keys = {k.value.value for call in calls for k in call.keywords if k.arg=='key'}
    assert keys == set(MAPPING_BUTTON_KEYS)
    assert all(f'.st-key-{key} button::before' in css for key in keys)
    assert '🧬' not in MAPPING_BUTTON_LABEL
