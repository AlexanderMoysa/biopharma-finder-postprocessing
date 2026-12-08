"""Static plot of the same independent units as the interactive graph."""
import io
import numpy as np
import pandas as pd
from .replicate_labels import UV_METRIC, label_lines, differing_uv_features, preparation_title
from matplotlib import pyplot as plt


def replicate_figure_bytes(result,features,metric,ext='png',angle=0):
    if ext not in ('png','svg') or not features:raise ValueError('Select features and PNG/SVG format')
    entities=list(result.catalog.entity.unique());width=.8/max(1,len(entities))
    palette=['#269678','#5598d3','#e69f00','#a78bfa','#cc6677','#66c2a5','#aa4499','#999933']
    differing=differing_uv_features(result) if metric==UV_METRIC else set()
    lines=[label_lines(f,metric,f in differing,width=18 if (metric==UV_METRIC and len(features)>5) or len(features)>10 else 24) for f in features]
    labels=['\n'.join(x) for x in lines]
    height=max(6,4.7+max(map(len,lines))*.18+int(angle)/90*1.6)
    fig,ax=plt.subplots(figsize=(max(8,min(40,len(features)*1.6)),height),facecolor='white')
    try:
        for i,entity in enumerate(entities):
            offset=(i-(len(entities)-1)/2)*width;color=palette[i%len(palette)]
            s=result.statistics.loc[result.statistics.entity.eq(entity)].set_index('feature').reindex(features)
            x=np.arange(len(features))+offset; valid=s['mean'].notna().to_numpy()
            ax.bar(x[valid],s['mean'].to_numpy()[valid],width*.84,label=entity,color=color,alpha=.7)
            sd=s.sd.notna().to_numpy()&valid
            if sd.any():ax.errorbar(x[sd],s['mean'].to_numpy()[sd],yerr=s.sd.to_numpy()[sd],fmt='none',ecolor='#222222',capsize=3,elinewidth=1.4)
            for xpos,(_,row) in zip(x,s.iterrows()):
                if pd.notna(row['mean']) and row.n<row.n_expected:
                    ax.annotate(f'n={int(row.n)}/{int(row.n_expected)}',(xpos,row['mean']+(row.sd if pd.notna(row.sd) else 0)),xytext=(0,5),textcoords='offset points',ha='center',fontsize=8)
            u=result.units.loc[result.units.entity.eq(entity)]
            for j,f in enumerate(features):
                p=u.loc[u.feature.eq(f)].sort_values('unit')
                jitter=np.linspace(-width*.22,width*.22,len(p)) if len(p)>1 else np.zeros(len(p))
                ax.scatter(j+offset+jitter,p.value,color=color,edgecolor='white',linewidth=.8,zorder=4)
        ax.set_xticks(range(len(features)),labels,rotation=int(angle),ha='right' if angle else 'center',fontsize=8)
        ax.set_xlim(-.65,len(features)-.35)
        ax.set(title=preparation_title(result,metric),ylabel=metric)
        if metric==UV_METRIC:
            fig.text(.01,.01,'UV labels: reference RAW main MS ID. * Different or missing main MS ID in at least one matched RAW.',fontsize=8)
        ax.legend();ax.grid(axis='y',alpha=.15);ax.set_axisbelow(True);fig.tight_layout(rect=(0,.035,1,1) if metric==UV_METRIC else None)
        out=io.BytesIO();fig.savefig(out,format=ext,dpi=200,bbox_inches='tight');return out.getvalue()
    finally:plt.close(fig)
