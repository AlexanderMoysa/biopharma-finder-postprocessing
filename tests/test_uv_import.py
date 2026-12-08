import os
from pathlib import Path
import pytest
from bpf_postprocess.importers.uv_chromatogram_importer import read_uv_chromatogram, chrom_number
from bpf_postprocess.importers.uv_integration_importer import parse_integration_rows, read_uv_integration
from bpf_postprocess.processing.sample_matching import match_uv


def trace(name='4197p26_6h_digest',filename='1.txt'):
    data=f'URL\tchrom://example\nChannel\tUV_VIS_1\n\nInjection Information:\nName\t{name}\nNumber\t42\n\nChromatogram Data Information:\nData Points\t2\nSignal Max.\t2\u00a0023,918416\nSignal Min.\t-0,001015\n\nSignal Parameter Information:\nSignal Info\tWVL:214 nm\n\nChromatogram Data:\nTime (min)\tStep (s)\tValue (mAU)\n0,001717\tn.a.\t-0,001015\n0,003383\t0,1\t2\u00a0023,918416\n'
    return read_uv_chromatogram(data.encode('utf-8-sig'),filename)


def integration(name='4197p26_6h_digest'):
    return parse_integration_rows([
        ['Injection Details'],['Injection Name:', '', name,'','','Channel:','UV_VIS_1'],['Wavelength:',214],
        ['Integration Results'],['No.','Peak Name','Retention Time','Area','Height','Relative Area','Peak Start','Peak Stop'],
        ['', '', 'min','mAU*min','mAU','%','min','min'],['UV_VIS_1']*8,
        [1,'',9.9584,30.232300730638464,420.1902014342389,100,9.786733333333334,10.1984],
        ['Total:','','',30.232300730638464]],'arbitrary.xls')


def test_locale_and_header_name():
    t=trace(); assert t.sample_name=='4197p26_6h_digest' and t.source_file=='1.txt'
    assert t.wavelength_nm==214 and not t.warnings
    assert t.data.signal_mau.tolist()==[-.001015,2023.918416]
    assert t.data.step_s.isna().tolist()==[True,False]
    assert chrom_number('2\u202f023,918416')==2023.918416
    assert chrom_number('2.023,91') == 2023.91
    with pytest.raises(ValueError): chrom_number('2.02,391')


def test_integration_full_precision():
    a=integration(); assert a.sample_name=='4197p26_6h_digest'
    assert a.channel=='UV_VIS_1' and a.wavelength_nm==214
    assert a.data.area_mau_min.iloc[0]==30.232300730638464
    assert a.data.peak_width_min.iloc[0]==pytest.approx(.4116666667)


def test_separate_raw_and_no_cross_prep_or_time():
    runs=[('combined','4197p26_6h_digest_47.raw'),('combined','4197p26_with_DTT_6h_digest_49.raw')]
    m=match_uv(runs,[integration()],[trace('4197p26_24h_dig_DTT')]); assert len(m)==3
    assert m.iloc[0].integration_status=='Automatic name match'
    assert m.iloc[1].integration_status=='Missing'
    assert m.iloc[2].ms_status=='Missing MS'


def test_ambiguity_and_conflict():
    runs=[('combined','4197p26_6h_digest_47.raw'),('combined','4197p26_6h_digest_48.raw')]
    a=integration(); t=trace(); m=match_uv(runs,[a],[t]); assert set(m.ms_status)=={'Available','Ambiguous MS RAW','Injection number mismatch'}
    m=match_uv(runs,[a],[t],{a.source_id:runs[0],t.source_id:runs[0]}); assert m.iloc[0].alignment_status=='Not calculated'
    b=integration('other'); m=match_uv(runs,[a,b],[],{a.source_id:runs[0],b.source_id:runs[0]}); assert m.iloc[0].integration_status.startswith('Conflict')
    assert not m.iloc[0].integration_id


def test_optional_actual_uv_files():
    folder=os.getenv('BPF_TEST_UV_DIR')
    if not folder: pytest.skip('Set BPF_TEST_UV_DIR for local Chromeleon reference exports')
    for fname,name,lo,hi in [('1.txt','4197p26_24h_dig_DTT',-337.012532,2023.918416),('2.txt','4197p26_24h_dig',-329.673980,2043.360683)]:
        t=read_uv_chromatogram((Path(folder)/fname).read_bytes(),fname)
        assert len(t.data)==22800 and t.sample_name==name and not t.warnings
        assert t.data.signal_mau.min()==lo and t.data.signal_mau.max()==hi


def test_optional_actual_xls():
    folder=os.getenv('BPF_TEST_UV_DIR')
    if not folder: pytest.skip('Set BPF_TEST_UV_DIR')
    pytest.importorskip('xlrd')
    for fname,n,total in [('4197p26_6h_digest.xls',13,102.05129043700585),('4204p26_with_DTT_6h_digest.xls',12,323.784482)]:
        a=read_uv_integration((Path(folder)/fname).read_bytes(),fname)
        assert len(a.data)==n and a.data.area_mau_min.sum()==pytest.approx(total,abs=1e-5)


@pytest.mark.parametrize('raw, expected', [
    ('1,074.691765', 1074.691765),
    ('1,099.115449', 1099.115449),
    ('1,030.986791', 1030.986791),
    ('1,065.199640', 1065.199640),
    ('1,054.562080', 1054.562080),
    ('1,086.323343', 1086.323343),
    ('1,079.672656', 1079.672656),
    ('1,098.769057', 1098.769057),
    ('1,042.068430', 1042.068430),
    ('1,051.359862', 1051.359862),
    ('−1,074.691765', -1074.691765),
    ('1.074,691765', 1074.691765),
    ('1,234,567.125', 1234567.125),
    ('1.234.567,125', 1234567.125),
    ('1,234.5e-2', 12.345),
    ('0,001717', 0.001717),
    ('0.001717', 0.001717),
])
def test_chrom_number_regional_formats(raw, expected):
    assert chrom_number(raw) == pytest.approx(expected, rel=1e-14)


@pytest.mark.parametrize('raw', ['1,07.4691765', '12,34.56', '1.23,456', '1,234.56.7', '1,234.5,6', 'NaN', 'inf'])
def test_chrom_number_rejects_bad_formats(raw):
    with pytest.raises(ValueError):
        chrom_number(raw)


@pytest.mark.parametrize('decimal, thousands', [('.', ','), (',', '.'), (',', '\u00a0')])
def test_trace_regional_export(decimal, thousands):
    def fmt(x):
        return f'{x:,.6f}'.replace(',', '\x01').replace('.', decimal).replace('\x01', thousands)
    values = [-1.25] + [1074.691765] * 999
    rows = [f'{fmt(i/60)}\t' + ('n.a.' if i == 0 else fmt(1)) + f'\t{fmt(v)}' for i,v in enumerate(values)]
    content = ('Channel\tUV_VIS_1\nInjection Information:\nName\t5349p26_3\n'
               f'Chromatogram Data Information:\nData Points\t1{thousands}000\n'
               f'Signal Min.\t{fmt(min(values))}\nSignal Max.\t{fmt(max(values))}\n'
               'Signal Parameter Information:\nSignal Info\tWVL:214 nm\n'
               'Chromatogram Data:\nTime (min)\tStep (s)\tValue (mAU)\n' + '\n'.join(rows))
    t = read_uv_chromatogram(content.encode('utf-8-sig'), '5349p26_3.txt')
    assert not t.warnings
    assert t.sample_name == '5349p26_3'
    assert t.data.signal_mau.tolist() == values
    assert len(t.data) == 1000


def test_regional_integration_text_cells():
    a = parse_integration_rows([
        ['Injection Details'], ['Injection Name:', '', 'test', '', '', 'Channel:', 'UV_VIS_1'], ['Wavelength:',214],
        ['Integration Results'], ['No.','Peak Name','Retention Time','Area','Height','Relative Area','Peak Start','Peak Stop'],
        ['', '', 'min','mAU*min','mAU','%','min','min'], ['UV_VIS_1']*8,
        [1,'', '9.9584','1,074.691765','1,099.115449',100,'9.786733333333334','10.1984'],
        ['Total:','','','1,074.691765']], 'regional.xlsx')
    assert a.data.area_mau_min.iloc[0] == 1074.691765
    assert a.data.height_mau.iloc[0] == 1099.115449
