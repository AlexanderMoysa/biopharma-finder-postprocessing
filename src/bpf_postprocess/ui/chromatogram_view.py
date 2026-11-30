"""Reusable independent RT/intensity range controls and expanded plot panel."""
from __future__ import annotations
from bpf_postprocess.reports.chromatogram_layout import axis_range, data_range
from bpf_postprocess.ui.expanded_view import expanded_view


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
    with expanded_view(key,'chromatogram') as expanded:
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
            st.caption('Display only — does not change integrated peaks or mapping. Labels follow the UV apex; use manual RT limits to inspect crowded regions.')
        fig=build(xr,yr)
        if sr is not None: fig.update_layout(yaxis2=dict(range=list(sr),autorange=False))
        if expanded: fig.update_layout(height=max(720,fig.layout.height or 0))
        st.plotly_chart(fig,width='stretch',theme=None,key=key+'_figure',config={'scrollZoom':True,'displaylogo':False})
        return fig,xr,yr
