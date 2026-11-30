"""Expandable viewport panels; retain the original table/editor/plot widget."""
from __future__ import annotations
import hashlib
from contextlib import contextmanager


@contextmanager
def expanded_view(key, kind):
    import streamlit as st
    token = 'expand_view_' + hashlib.sha1(key.encode()).hexdigest()[:16]
    with st.container(key=token):
        expanded = st.checkbox(f'Expand {kind} to full window', key=token+'_toggle')
        if expanded:
            # Keep the widget mounted in the same container (including edit state).
            # The modal itself needs to span the viewport on Streamlit's dialog surface.
            st.markdown(f'''<style>
            [data-testid="stDialog"] [role="dialog"]:has(.st-key-{token}) {{
                width: 98vw !important; max-width: 98vw !important;
                height: 96vh !important; max-height: 96vh !important;
            }}
            .st-key-{token} {{position: fixed !important; inset: 1vh 1vw !important;
                width: 98vw !important; max-width: 98vw !important;
                height: 98vh !important; max-height: 98vh !important;
                padding: 1rem !important; overflow: auto !important;
                z-index: 9999 !important; background: var(--background-color, white) !important;
                border: 1px solid var(--border-color, #aaa) !important; border-radius: 8px;
                box-shadow: 0 0 0 100vmax rgba(0,0,0,.25);
            }}
            </style>''', unsafe_allow_html=True)
        yield expanded
