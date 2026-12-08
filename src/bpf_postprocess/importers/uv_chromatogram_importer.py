"""Chromeleon text export: keep original UV time grid and signed signal."""
from __future__ import annotations
from dataclasses import dataclass
import hashlib
import math
import re
import pandas as pd


def chrom_number(value, *, optional=False):
    if value is None or str(value).strip().lower() in {'', 'n.a.', 'n/a', 'na'}:
        if optional:
            return None
        raise ValueError('Missing numeric value')
    s = ''.join(str(value).split()).replace('\u2212', '-')
    # Chromeleon export formatting depends on the workstation locale.
    # Accept mixed punctuation only when the integer groups and decimal
    # separator form an unambiguous conventional thousands/decimal pattern.
    # A single comma still means a decimal separator (legacy export behavior).
    if ',' in s and '.' in s:
        if re.fullmatch(r'[+-]?[0-9]{1,3}(?:,[0-9]{3})+\.[0-9]+(?:[eE][+-]?[0-9]+)?', s):
            s = s.replace(',', '')  # en-US: 1,074.691765
        elif re.fullmatch(r'[+-]?[0-9]{1,3}(?:\.[0-9]{3})+,[0-9]+(?:[eE][+-]?[0-9]+)?', s):
            s = s.replace('.', '')  # e.g. de-DE: 1.074,691765
        else:
            raise ValueError(f'Ambiguous numeric format: {value!r}')
    result = float(s.replace(',', '.'))
    if not math.isfinite(result):
        raise ValueError(f'Non-finite number: {value!r}')
    return result


@dataclass
class UVData:
    source_id: str
    source_file: str
    sample_name: str
    channel: str
    wavelength_nm: float | None
    metadata: dict
    data: pd.DataFrame
    warnings: tuple[str, ...] = ()


def source_id(kind, filename, content):
    return kind + ':' + hashlib.sha256(content).hexdigest()


def read_uv_chromatogram(content: bytes, filename: str) -> UVData:
    if content.startswith((b'\xff\xfe', b'\xfe\xff')):
        text = content.decode('utf-16')
    else:
        try:
            text = content.decode('utf-8-sig')
        except UnicodeDecodeError:
            text = content.decode('cp1250')
    sections = {}; section = 'header'; points = []; start = False; header = False
    for n,line in enumerate(text.splitlines(),1):
        if not line.strip():
            continue
        cells = [x.strip() for x in line.split('\t')]
        if not start:
            if len(cells)==1 and cells[0].endswith(':'):
                section = cells[0][:-1].casefold()
                start = section == 'chromatogram data'
            elif len(cells)>=2:
                sections.setdefault(section,{})[cells[0]] = cells[1]
            continue
        if not header:
            if [x.casefold() for x in cells] != ['time (min)','step (s)','value (mau)']:
                raise ValueError(f'Line {n}: unsupported chromatogram columns/units')
            header = True
            continue
        if len(cells)!=3:
            raise ValueError(f'Line {n}: expected three tab-separated values')
        try:
            points.append((chrom_number(cells[0]),chrom_number(cells[1],optional=True),chrom_number(cells[2])))
        except ValueError as exc:
            raise ValueError(f'Line {n}: {exc}') from exc
    injection = sections.get('injection information',{})
    info = sections.get('chromatogram data information',{})
    sample = injection.get('Name','').strip()
    if not sample or not points:
        raise ValueError('Missing Injection Information / Name or chromatogram data')
    df = pd.DataFrame(points,columns=['time_min','step_s','signal_mau'])
    if not df.time_min.diff().iloc[1:].gt(0).all():
        raise ValueError('UV time values must be strictly increasing')
    if df.step_s.iloc[1:].isna().any() or df.step_s.dropna().le(0).any():
        raise ValueError('Invalid or missing sampling step after first point')
    warnings = []
    checks = {'Data Points':len(df),'Time Min. (min)':df.time_min.iloc[0],
              'Time Max. (min)':df.time_min.iloc[-1],'Signal Min.':df.signal_mau.min(),
              'Signal Max.':df.signal_mau.max()}
    for key,actual in checks.items():
        if key in info:
            value = info[key]
            if key == 'Data Points':
                compact = ''.join(str(value).split())
                if re.fullmatch(r'[0-9]{1,3}(?:,[0-9]{3})+|[0-9]{1,3}(?:\.[0-9]{3})+', compact):
                    value = compact.replace(',', '').replace('.', '')
            if not math.isclose(chrom_number(value),actual,rel_tol=0,abs_tol=1e-6):
                warnings.append(f'{key}: header {info[key]} differs from actual {actual}')
    if ((df.time_min.diff()*60-df.step_s).iloc[1:].abs()>0.00012).any():
        warnings.append('Reported sampling steps differ from time grid')
    signal = sections.get('signal parameter information',{}).get('Signal Info','')
    m = re.search(r'WVL\s*:\s*(\d+(?:[.,]\d+)?)\s*nm',signal,re.I)
    channel = sections.get('header',{}).get('Channel') or info.get('Channel','')
    return UVData(source_id('trace',filename,content),filename,sample,channel,
                  chrom_number(m.group(1)) if m else None,sections,df,tuple(warnings))
