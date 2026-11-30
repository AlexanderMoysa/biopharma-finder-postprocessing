"""Chromeleon Integration worksheet; locate headers by labels, not row numbers."""
from __future__ import annotations
from io import BytesIO
from pathlib import Path
import pandas as pd
from .uv_chromatogram_importer import UVData, chrom_number, source_id

HEADERS = {'no.':'peak_no','peak name':'peak_name','retention time':'rt_min',
           'area':'area_mau_min','height':'height_mau','relative area':'relative_area_pct',
           'peak start':'rt_start_min','peak stop':'rt_stop_min'}
META = {'injection name','vial number','channel','wavelength','bandwidth','run time (min)',
        'injection volume','instrument method','processing method','dilution factor','injection type'}

def clean(x):
    return ' '.join(str(x if x is not None else '').split()).strip()


def parse_integration_rows(rows, filename, content=b''):
    meta={}; indices=None; begin=None
    rows=list(rows)
    for i,row in enumerate(rows):
        labels=[clean(v).casefold() for v in row]
        if set(HEADERS).issubset(labels):
            indices={name:labels.index(key) for key,name in HEADERS.items()}; begin=i+1; break
        for j,label in enumerate(labels):
            key=label.rstrip(':')
            if key in META and label.endswith(':'):
                for v in row[j+1:]:
                    if clean(v):
                        if not clean(v).endswith(':'):
                            meta[key]=v
                        break
    sample=clean(meta.get('injection name',''))
    if not sample or indices is None:
        raise ValueError('Missing Injection Name or Integration Results columns')
    records=[]; warnings=[]; total=None; started=False
    for row in rows[begin:]:
        def cell(k):
            j=indices[k]; return row[j] if j<len(row) else None
        no=clean(cell('peak_no'))
        if no.casefold().rstrip(':')=='total':
            total=chrom_number(cell('area_mau_min'),optional=True); break
        if not no:
            if started: continue
            continue
        try:
            peak=chrom_number(no)
        except ValueError:
            if started: raise ValueError(f'Unexpected integration row: {no}')
            continue  # units and channel header
        if peak<1 or int(peak)!=peak:
            raise ValueError(f'Invalid peak number {peak}')
        d={'peak_no':int(peak),'peak_name':clean(cell('peak_name'))}
        d.update({k:chrom_number(cell(k)) for k in indices if k not in d})
        if not d['rt_start_min']<=d['rt_min']<=d['rt_stop_min']:
            warnings.append(f'Peak {int(peak)}: RT outside integration window')
        d['peak_width_min']=d['rt_stop_min']-d['rt_start_min']; records.append(d); started=True
    if not records:
        raise ValueError('No integrated peaks found')
    df=pd.DataFrame(records)
    if df.peak_no.duplicated().any():
        raise ValueError('Duplicate peak numbers; multiple integration blocks/channels are not supported')
    if total is not None and abs(total-df.area_mau_min.sum())>max(.005,abs(total)*1e-5):
        warnings.append('Reported total area differs from sum of peak areas')
    meta['reported_total_area_mau_min']=total
    return UVData(source_id('integration',filename,content or repr(rows).encode()),filename,sample,
                  clean(meta.get('channel','')),chrom_number(meta.get('wavelength'),optional=True),meta,df,tuple(warnings))


def read_uv_integration(content: bytes, filename: str):
    engine='xlrd' if Path(filename).suffix.lower()=='.xls' else 'openpyxl'
    with pd.ExcelFile(BytesIO(content),engine=engine) as book:
        sheet=next((x for x in book.sheet_names if x.strip().casefold()=='integration'),None)
        if sheet is None: raise ValueError('Integration sheet not found')
        rows=book.parse(sheet,header=None,keep_default_na=False).values.tolist()
    return parse_integration_rows(rows,filename,content)
