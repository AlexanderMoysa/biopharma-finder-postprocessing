"""Stable keyed section containers, no modal sizing or global widget overrides."""
COLORS={'project':'#818cf8','import':'#38bdf8','runs':'#60a5fa','components':'#2dd4bf','comparison':'#fb923c','mapping':'#a78bfa','alignment':'#eab308','ss':'#ec4899'}


def section_css():
    keys={'section_project':'project','section_import':'import','section_runs':'runs','section_components':'components','section_compare':'comparison','peptide_comparison_panel':'mapping','multiplesample_comparison_panel':'comparison','section_uv_mapping':'mapping','section_uv_comparison':'comparison','section_alignment':'alignment','section_ss':'ss'}
    rules=[]
    for key,kind in keys.items():
        s=f'.st-key-{key}'; color=COLORS[kind]
        rules.append(f'{s} {{border:2px solid {color}!important;border-radius:12px!important;padding:12px!important;}}')
        # Scoped to this functional section; nested sections override their own
        # colours. Streamlit versions differ in the expander wrapper DOM.
        rules.append(f'{s} [data-testid="stExpander"] > details > summary, {s} [data-testid="stExpander"] > details > summary p {{color:{color}!important;}}')
        rules.append(f'{s} [data-testid="stHeading"] h2, {s} [data-testid="stHeading"] h3 {{color:{color}!important;}}')
    return '<style>'+''.join(rules)+'</style>'


def section_title(title,kind):
    import streamlit as st
    from html import escape
    st.markdown(f'<h3 style="color:{COLORS[kind]};font-size:1.13rem;margin:0;padding:0.1rem 0">{escape(title)}</h3>',unsafe_allow_html=True)
