"""Static plot of the same independent units as the interactive graph."""
import io
import numpy as np
from . import exports
from matplotlib import pyplot as plt


def replicate_figure_bytes(result,features,metric,ext='png'):
    if ext not in ('png','svg') or not features:raise ValueError('Select features and PNG/SVG format')
    entities=list(result.catalog.entity.unique());width=.8/max(1,len(entities))
    palette=['#269678','#5598d3','#e69f00','#a78bfa','#cc6677','#66c2a5','#aa4499','#999933']
    fig,ax=plt.subplots(figsize=(max(8,min(24,len(features)*2)),6),facecolor='white')
    try:
        for i,entity in enumerate(entities):
            offset=(i-(len(entities)-1)/2)*width;color=palette[i%len(palette)]
            s=result.statistics.loc[result.statistics.entity.eq(entity)].set_index('feature').reindex(features)
            x=np.arange(len(features))+offset; valid=s['mean'].notna().to_numpy()
            ax.bar(x[valid],s['mean'].to_numpy()[valid],width*.84,label=entity,color=color,alpha=.7)
            sd=s.sd.notna().to_numpy()&valid
            if sd.any():ax.errorbar(x[sd],s['mean'].to_numpy()[sd],yerr=s.sd.to_numpy()[sd],fmt='none',ecolor='#222222',capsize=3)
            u=result.units.loc[result.units.entity.eq(entity)]
            for j,f in enumerate(features):
                p=u.loc[u.feature.eq(f)].sort_values('unit')
                jitter=np.linspace(-width*.22,width*.22,len(p)) if len(p)>1 else np.zeros(len(p))
                ax.scatter(j+offset+jitter,p.value,color=color,edgecolor='white',linewidth=.8,zorder=4)
        ax.set_xticks(range(len(features)),features,rotation=35,ha='right',fontsize=8)
        ax.set(title=metric+' · Mean ± SD',ylabel=metric)
        ax.legend();ax.grid(axis='y',alpha=.15);ax.set_axisbelow(True);fig.tight_layout()
        out=io.BytesIO();fig.savefig(out,format=ext,dpi=200,bbox_inches='tight');return out.getvalue()
    finally:plt.close(fig)
