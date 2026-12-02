"""Self-contained Plotly HTML for actual browser-space peak label placement.

No network requests, no additional dependency, and no scientific data changes.
The static Plotly figure remains available as a fallback and for Python users.
"""
from pathlib import Path
import plotly.graph_objects as go


def adaptive_chromatogram_html(fig):
    """Render responsive interactive HTML, including offline Plotly and layout JS."""
    out=go.Figure(fig)
    meta=out.layout.meta if isinstance(out.layout.meta,dict) else {}
    if not meta.get('adaptive_peak_labels',{}).get('peaks') and not meta.get('peptide_tooltips'):
        return out.to_html(include_plotlyjs=True,config={'scrollZoom':True,'displaylogo':False,'responsive':True})
    # SVG traces avoid WebGL failures in sandboxed browser frames. Preserve
    # every UV point and all secondary-axis data; native view still uses WebGL.
    data=[]
    for t in out.data:
        if t.type=='scattergl':
            spec=t.to_plotly_json(); spec.pop('type',None)
            data.append(go.Scatter(**spec))
        else:
            data.append(t)
        if meta.get("peptide_tooltips") and t.name and t.name.startswith("Peak ") and t.customdata is not None:
            data[-1].update(hoverinfo="skip",hovertemplate=None)
    out=go.Figure(data=data,layout=out.layout,frames=out.frames)
    # The iframe (or standalone browser window) supplies the actual size.
    out.update_layout(width=None,height=None,autosize=True)
    script=Path(__file__).with_name('adaptive_peak_labels.js').read_text(encoding='utf-8')
    plot=out.to_html(full_html=False,include_plotlyjs=True,default_width='100%',default_height='100%',
                     config={'scrollZoom':True,'displaylogo':False,'responsive':True},post_script=script)
    return '''<!doctype html><html lang="en"><head><meta charset="utf-8">
<style>html,body{margin:0;width:100%;height:100%;background:white;color:#222;font:12px Arial,sans-serif;overflow:hidden}
#bpf-root{height:100%;display:grid;grid-template-rows:32px minmax(0,1fr)}
#bpf-tools{display:flex;align-items:center;gap:12px;padding:0 12px;min-width:0}
#bpf-status{overflow:hidden;text-overflow:ellipsis;white-space:nowrap;flex:1}
#bpf-tools button{cursor:pointer;border:1px solid #bbb;background:white;color:#222;border-radius:4px;padding:3px 8px}
#bpf-plot{height:100%;min-height:0;min-width:0}#bpf-plot>div{height:100%;width:100%}
#bpf-peptide-tooltip{position:fixed;z-index:10000;pointer-events:none;display:none;background:#fff;color:#202020;border:1px solid #aaa;border-radius:6px;box-shadow:0 3px 12px #0003;padding:8px;max-width:min(500px,calc(100vw - 24px));max-height:calc(100vh - 24px);overflow:hidden;font:12px Arial,sans-serif;overflow-wrap:anywhere}
#bpf-peptide-tooltip[data-pinned="true"]{border-color:#7c3aed}#bpf-peptide-tooltip svg{display:block;max-width:100%;height:auto}.bpf-peptide-title{font-size:11px;font-weight:600;margin-bottom:3px}.bpf-peptide-note{font-size:11px;margin-top:3px}.bpf-peptide-seq{font:600 13px monospace;overflow-wrap:anywhere}
</style></head><body><main id="bpf-root"><div id="bpf-tools"><span id="bpf-status" role="status">Measuring peak labels…</span><button id="bpf-fullscreen" type="button">Fullscreen</button></div><div id="bpf-peptide-tooltip" role="tooltip"></div><div id="bpf-plot">'''+plot+'''</div></main></body></html>'''
