"""Reusable independent RT/intensity range controls and native Plotly controls."""
from __future__ import annotations
from bpf_postprocess.ui.methodology import help_for
from bpf_postprocess.ui.performance import cached
from bpf_postprocess.reports.chromatogram_layout import axis_range, data_range


def _axis(label, key, defaults):
    import streamlit as st
    auto=st.checkbox('Auto '+label, value=True,key=key+'_auto')
    a,b=st.columns(2)
    lo=a.number_input(label+' min',value=float(defaults[0]),format='%.6f',key=key+'_lo',disabled=auto)
    hi=b.number_input(label+' max',value=float(defaults[1]),format='%.6f',key=key+'_hi',disabled=auto)
    if auto: return None
    try: return axis_range(lo,hi)
    except ValueError as exc:
        st.warning(f'{label}: {exc} Showing automatic range until corrected.')
        return None


def chromatogram_view(key, x_defaults, y_defaults, build, *, secondary_defaults=None):
    """build receives (RT range, UV intensity range); optional secondary axis separate.

    Returns displayed figure and selected limits for consistent figure export.
    """
    import streamlit as st
    def reset():
        for name, defaults in [('rt',x_defaults),('uv',y_defaults),('ms',secondary_defaults)]:
            if defaults is None: continue
            k=key+'_'+name
            st.session_state[k+'_auto']=True
            st.session_state[k+'_lo']=float(defaults[0])
            st.session_state[k+'_hi']=float(defaults[1])
    with st.expander('Chromatogram axes · RT and intensity',expanded=True):
        st.button('Reset axes',key=key+'_reset',on_click=reset)
        a,b=st.columns(2)
        with a: xr=_axis('RT (min)',key+'_rt',x_defaults)
        with b: yr=_axis('Intensity (mAU)',key+'_uv',y_defaults)
        sr=_axis('MS group area',key+'_ms',secondary_defaults) if secondary_defaults else None
        st.caption('Display only — does not change integrated peaks or mapping. Highest UV peaks are labelled first. Only displaced labels get a leader line. Use manual RT limits or Auto Intensity to inspect crowded regions.')
    method=next((m for prefix,m in [("uv_map_","uv_mapping"),("uv_al_","uv_alignment"),("ss_","ss_overlay"),("uv_compare_","uv_overlay")] if key.startswith(prefix)),"uv_trace")
    help_for(st,method,parameters=f"RT range: {xr or 'Auto'}; intensity range: {yr or 'Auto'}")
    fig=build(xr,yr)
    if sr is not None: fig.update_layout(yaxis2=dict(range=list(sr),autorange=False,tickmode="auto",tickvals=None))
    from bpf_postprocess.reports.adaptive_chromatogram import adaptive_chromatogram_html
    meta=fig.layout.meta if isinstance(fig.layout.meta,dict) else {}
    adaptive=bool(meta.get('adaptive_peak_labels',{}).get('peaks') or meta.get('peptide_tooltips'))
    native=st.checkbox('Native Plotly view (fallback)',key=key+'_native_plot',value=False,
                       help='Fixed-size label layout; use the adaptive view for accurate placement after zoom.') if adaptive else True
    if not native:
        from streamlit.components.v1 import html
        html(cached(adaptive_chromatogram_html, fig),height=int(fig.layout.height or 560)+32,scrolling=False)
    else:
        st.plotly_chart(fig,width='stretch',theme=None,key=key+'_figure',config={'scrollZoom':True,'displaylogo':False})
    counts=fig.layout.meta.get('peak_labels',{}) if isinstance(fig.layout.meta,dict) else {}
    if native and (counts.get('compact') or counts.get('omitted')):
        st.caption(f"Crowded labels: {counts.get('compact',0)} RT-only, {counts.get('omitted',0)} omitted. Narrow the RT range or increase the intensity limit; all peak data remain in the tables.")
    return fig,xr,yr
