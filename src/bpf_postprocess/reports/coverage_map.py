"""Static editable-free sequence-coverage figure and reproducible report exports.

Compact view uses reconstructed BF quantitation for supported reduced and experimental non-reduced samples.
Other samples and detailed view retain explicitly labeled area proxies.
"""
from __future__ import annotations

import io
import math
import re
import zipfile

import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle

from bpf_postprocess.processing.coverage import CoverageResult
from bpf_postprocess.processing.coverage_display import display_regions
from bpf_postprocess.reports.exports import csv_bytes, excel_bytes

# The requested BF-like red/yellow/green/blue intensity steps.
BINS = [
    (50, '#ff7d80'), (20, '#ffbb65'), (10, '#ffe77a'),
    (5, '#bcdd8a'), (2, '#7bdddd'), (1, '#a3ccff'),
    (0.5, '#c4b4ff'), (0.2, '#d5d5d5'), (0.1, '#efefef'), (0, '#ffffff'),
]


RECOVERY_BINS = [
    (50, '#ff8080'), (20, '#ffc080'), (10, '#ffff80'),
    (5, '#80ff80'), (2, '#80ffff'), (1, '#809fff'),
    (0.5, '#a0a0a0'), (0.2, '#c0c0c0'), (0.1, '#e0e0e0'), (0, '#ffffff'),
]


def recovery_color(percent: float) -> str:
    # The BF legend explicitly uses strict > cutoffs.
    return next((color for threshold, color in RECOVERY_BINS if percent > threshold), '#ffffff')


def signal_color(percent: float) -> str:
    for threshold, color in BINS:
        if percent >= threshold:
            return color
    return BINS[-1][1]


def _lanes(overlaps: list[dict]) -> list[tuple[dict,int]]:
    """Greedy interval packing: avoid bars covering each other."""
    occupied: list[int] = []
    result=[]
    for record in sorted(overlaps,key=lambda x:(x['start'], x['end'], -x['ms_area'])):
        start,end=int(record['start']),int(record['end'])
        index=next((i for i,last in enumerate(occupied) if last < start),len(occupied))
        if index == len(occupied): occupied.append(end)
        else: occupied[index]=end
        result.append((record,index))
    return result



def _compact_lanes(bars: list[dict], *, left_first: bool=False) -> list[tuple[dict,int]]:
    """Pack disjoint intervals; reconstructed view prioritizes leftmost, longest-at-start."""
    occupied: list[list[tuple[int,int]]] = []
    result=[]
    order = (lambda r: (int(r['start']), -int(r['end']), -float(r['regional_ms_area']))) if left_first else (lambda r: (
        -(int(r['end'])-int(r['start'])+1), -float(r['regional_ms_area']),
        int(r['start']), int(r['end'])))
    for item in sorted(bars, key=order):
        begin,end=int(item['start']),int(item['end'])
        lane=next((i for i, spans in enumerate(occupied)
                   if all(end < low or begin > high for low,high in spans)), len(occupied))
        if lane==len(occupied):
            occupied.append([])
        occupied[lane].append((begin,end))
        result.append((item,lane))
    return result


def bf_summary_table(report: CoverageResult):
    """BF-format view; raw numerical audit remains in ProteinCoverage."""
    import pandas as pd
    columns = ['Proteins','Number of MS Peaks','MS Peak Area','Sequence Coverage','Abundance (mol)']
    total = float(report.summary['allocated_ms_area'].sum()) + report.unidentified_area if not report.summary.empty else report.unidentified_area
    records=[]
    for row in report.summary.to_dict('records'):
        abundance=float(row['abundance_mol_pct'])
        abundance_text=f'{abundance:#.4g}%' if math.isfinite(abundance) else 'N/A'
        records.append([f"{row['chain_number']}:{row['protein']}",int(row['number_of_ms_peaks']),
                        f"{100*row['allocated_ms_area']/total if total else 0:.1f}%",
                        f"{'~' if not row['coverage_verified'] else ''}{row['sequence_coverage_pct']:.1f}%",abundance_text])
    records.append(['Unidentified', report.unidentified_count,
                    f'{100*report.unidentified_area/total if total else 0:.1f}%', '', ''])
    return pd.DataFrame(records,columns=columns)


def build_coverage_figure(report: CoverageResult, *, residues_per_row: int=50,
                          view_mode: str='compact'):
    """BF-style region-compact or fully detailed selected-only coverage figure.

    Compact uses reconstructed recovery if supported, otherwise the legacy proxy.
    """
    if view_mode not in ('compact','detailed'):
        raise ValueError('view_mode must be compact or detailed')

    """Return a Matplotlib figure with summary, sequence letters, RT-labeled bars."""
    if not (10 <= residues_per_row <= 200):
        raise ValueError('Residues per row must be in [10, 200]')
    recovered = bool(view_mode == 'compact' and report.quantitation is not None and report.quantitation.available)
    bins = RECOVERY_BINS if recovered else BINS
    visual_segments=(display_regions(report) if view_mode=='compact' else report.segments)
    chunks=[]
    for chain in report.chains:
        for left in range(1,len(chain.sequence)+1,residues_per_row):
            right=min(len(chain.sequence),left+residues_per_row-1)
            sub=[]
            for entry in visual_segments.loc[visual_segments['chain_number']==chain.number].to_dict('records'):
                if int(entry['start'])<=right and int(entry['end'])>=left:
                    sub.append({**entry,'start':max(left,int(entry['start']))-left+1,
                                'end':min(right,int(entry['end']))-left+1})
            bands=(_compact_lanes(sub,left_first=recovered) if view_mode=='compact' else _lanes(sub))
            count=max((i+1 for _,i in bands),default=0)
            chunks.append((chain,left,right,bands,count))
    height=sum(2.05+max(1,n)*0.38 for _,_,_,_,n in chunks)+3.7+0.38*len(report.chains)
    width=max(11, min(25,residues_per_row*0.29))
    fig,ax=plt.subplots(figsize=(width,height),facecolor='white')
    ax.set_xlim(-2.7,residues_per_row+1.2)
    ax.set_ylim(0,height)
    ax.axis('off')
    y=height-0.6
    ax.text(-2.4,y,'Sequence Coverage Map',fontsize=17,fontweight='bold',ha='left')
    y-=0.55
    ax.text(-2.4,y,f'{report.raw_file}  |  {report.experiment}  |  {report.preparation}',
            fontsize=10,ha='left')
    y-=0.43
    if not report.summary.empty:
        summary=bf_summary_table(report)
        headers=list(summary.columns)
        cells=summary.values.tolist()
        table_h=0.32*(len(cells)+1)
        table=ax.table(cellText=cells,colLabels=headers,cellLoc='center',colLoc='center',
                       colWidths=[0.15,0.23,0.19,0.21,0.22],
                       bbox=[0.005,max(.0,(y-table_h)/height),0.98,table_h/height])
        table.auto_set_font_size(False)
        table.set_fontsize(8.3)
        for (row,col),cell in table.get_celld().items():
            cell.set_linewidth(0.6)
            cell.set_edgecolor('#888888')
            cell.set_facecolor('white')
            cell.get_text().set_weight('normal')
        y-=table_h+0.20
    # The scientific metric remains explicit even when the technical subtitle is removed.
    # Only reconstructed Recovery has the BF good/fair/poor interpretation.
    y-=0.18
    ax.text(-2.4,y,('Color code for peptide recovery' if recovered else
                    'Color code for relative peptide MS area'),fontsize=9.5,ha='left',va='center')
    y-=0.28
    span=residues_per_row/len(bins)
    legend_left=-1.8
    swatch_width=span*0.96
    for i,(threshold,color) in enumerate(bins):
        x=legend_left+i*span
        patch=Rectangle((x,y-0.12),swatch_width,0.28,
                        linewidth=.6,edgecolor='#404040',facecolor=color)
        patch.set_gid(f'legend-swatch-{i}')
        ax.add_patch(patch)
        label=f'>{threshold:.1f}%' if recovered else f'>={threshold:g}%'
        ax.text(x+swatch_width/2,y+0.02,label,ha='center',va='center',fontsize=7.5,color='#282828')
    if recovered:
        # BF: good = first three bins, fair = next three, poor = last four.
        group_y=y-0.43
        for start,count,label in ((0,3,'good'),(3,3,'fair'),(6,4,'poor')):
            x=legend_left+start*span
            w=(count-1)*span+swatch_width
            patch=Rectangle((x,group_y),w,0.25,linewidth=.6,
                            edgecolor='#404040',facecolor='white')
            patch.set_gid(f'legend-group-{label}')
            ax.add_patch(patch)
            ax.text(x+w/2,group_y+0.125,label,ha='center',va='center',fontsize=8,color='#282828')
        y-=0.98
    else:
        y-=0.72
    for chain,left,right,bands,count in chunks:
        ax.text(-2.4,y,f'Chain {chain.number}: {chain.name}  ({left}-{right})',fontsize=10,fontweight='bold',ha='left')
        y-=0.38
        for i in range(left,right+1):
            x=i-left+1
            ax.text(x,y,str(i),ha='center',fontsize=5.7,fontfamily='DejaVu Sans Mono',color='#626262')
        y-=0.25
        for i in range(left,right+1):
            x=i-left+1
            aa=chain.sequence[i-1]
            ax.text(x,y,aa,ha='center',fontsize=11.5,fontweight='bold',fontfamily='DejaVu Sans Mono')
        y-=0.47
        for entry,lane in bands:
            seg_y=y-lane*0.37
            bar_left=entry['start']-.46
            bar_w=entry['end']-entry['start']+.92
            ax.add_patch(Rectangle((bar_left,seg_y-.18),bar_w,.31,linewidth=.7,
                                   edgecolor='#282828',facecolor=(recovery_color(float(entry['recovery_pct'])) if recovered else signal_color(float(entry['relative_signal_pct'])))))
            rt=entry['rt_min']
            if rt is not None and math.isfinite(float(rt)) and bar_w >= 2.0:
                ax.text((entry['start']+entry['end'])/2,seg_y-.01,f'{float(rt):.1f}',
                        ha='center',va='center',fontsize=8,color='#262626')
        y-=max(1,count)*.38+0.48
    fig.tight_layout(pad=1.0)
    return fig


def coverage_figure_bytes(report: CoverageResult, ext: str='png', residues_per_row: int=50,
                          view_mode: str='compact') -> bytes:
    if ext not in ('png','svg','pdf'):
        raise ValueError('Supported exports: png, svg, pdf')
    fig=build_coverage_figure(report,residues_per_row=residues_per_row,view_mode=view_mode)
    stream=io.BytesIO()
    try:
        fig.savefig(stream,format=ext,dpi=190,facecolor='white',bbox_inches='tight')
        return stream.getvalue()
    finally:
        plt.close(fig)


def report_tables(report: CoverageResult) -> dict[str,object]:
    import pandas as pd
    q = report.quantitation
    reconstructed = q is not None and q.available
    params = {'raw_run': report.run, **report.parameters, 'coverage_rule':'Only already-selected peptide components in this RAW',
             'area_sharing_rule':'Whole feature area and count assigned once to the first chain in original BF ID; unselected owners excluded; percentage normalized across selected owners',
             'detailed_signal_color_rule':'Feature MS Area / strongest selected feature in this RAW',
             'compact_signal_color_rule': 'Eligible regional area / chain self-weighted mean × 100' if reconstructed else 'Regional MS Area / strongest interval in same chain × 100 (proxy)',
             'mol_abundance': 'Reconstructed top-K eligible regional mean, normalized across chains' if reconstructed and q.abundance else 'N/A',
             'quantitation_status': q.status if q is not None else 'Not calculated',
             'selected_unidentified_count': report.unidentified_count, 'selected_unidentified_area': report.unidentified_area,
             'BFStyleSummary_area_basis':'Selected mapped protein owners plus selected positive-area unidentified components; ProteinCoverage retains protein-only area percentages',
             'linked_quantitation_rule': 'Full complex area per interval occurrence; experimental reconstruction' if reconstructed else 'Not applied',
             'abundance_primary_max_mass_da': 4000 if reconstructed else None,
             'abundance_mass_rule': 'Representative theoretical mass; ID mass fallback; primary <4000 Da' if reconstructed else 'Not applied'}
    return {'BFStyleSummary':bf_summary_table(report),'ProteinCoverage':report.summary,'MappedPeptides':report.peptides,
            'MappedSegments':report.segments,
            'BFStyleRegions':display_regions(report),
            'BFQuantitationAudit':q.audit if q is not None else pd.DataFrame(),
            'Residues':report.residue_table,
            'Parameters':pd.DataFrame([params]), 'Warnings':pd.DataFrame({'warning':report.warnings})}


def mapping_package(reports: list[CoverageResult], *, residues_per_row: int=50,
                    formats=('png','svg','pdf'), progress=None) -> bytes:
    """Export both views and complete tables. Optional synchronous progress callback.

    Callback receives (completed work units, total work units, description).
    Build each view once, reuse it for the requested image formats. An error
    aborts the archive rather than presenting an incomplete ZIP as complete.
    """
    formats=tuple(dict.fromkeys(formats))
    if not formats or any(ext not in ('png','svg','pdf') for ext in formats):
        raise ValueError('Select supported mapping formats: png, svg, pdf')
    if not reports:
        raise ValueError('No valid RAW reports to export')
    out=io.BytesIO()
    total=len(reports)*(2*len(formats)+1)
    completed=0
    def notify(label):
        if progress is not None: progress(completed,total,label)
    with zipfile.ZipFile(out,'w',zipfile.ZIP_DEFLATED) as bundle:
        for i,report in enumerate(reports,1):
            directory=re.sub(r'[^A-Za-z0-9_.-]+', '_', f'raw_{i:02d}_{report.experiment}_{report.raw_file}')
            prefix=f'RAW {i}/{len(reports)} · {report.run}'
            step=''
            try:
                for mode in ('compact','detailed'):
                    step=f'Build {mode} map'
                    notify(f'{prefix} · {step}')
                    fig=build_coverage_figure(report,residues_per_row=residues_per_row,view_mode=mode)
                    try:
                        for ext in formats:
                            step=f'{mode} {ext.upper()}'
                            notify(f'{prefix} · {step}')
                            stream=io.BytesIO()
                            fig.savefig(stream,format=ext,dpi=190,facecolor='white',bbox_inches='tight')
                            bundle.writestr(f'{directory}/sequence_coverage_{mode}.{ext}',stream.getvalue())
                            completed+=1
                    finally:
                        plt.close(fig)
                step='CSV and Excel tables'
                notify(f'{prefix} · {step}')
                tables=report_tables(report)
                for name,table in tables.items():
                    bundle.writestr(f'{directory}/{name}.csv',csv_bytes(table))
                bundle.writestr(f'{directory}/coverage_results.xlsx',excel_bytes(tables))
                completed+=1
            except Exception as exc:
                raise RuntimeError(f'{report.run} · {step}: {exc}') from exc
    notify('ZIP archive complete')
    return out.getvalue()
