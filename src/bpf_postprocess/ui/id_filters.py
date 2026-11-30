"""Independent, source-faithful ID Type controls."""
from __future__ import annotations
import hashlib
import pandas as pd
from bpf_postprocess.processing.id_types import displayed_id_types


def id_options(frame, column, standard):
    actual = displayed_id_types(frame.get(column, pd.Series('', index=frame.index, dtype=object)))
    return list(dict.fromkeys([*standard, *sorted(actual.unique())]))


def id_type_selector(frame, column, label, standard):
    import streamlit as st
    options = id_options(frame, column, standard)
    sig = hashlib.sha1(repr(options).encode()).hexdigest()[:10]
    key = f'{column}_selector_{st.session_state.get("comparison_session_epoch",0)}_{sig}'
    def select_all():
        st.session_state[key] = options.copy()
    def clear():
        st.session_state[key] = []
    with st.sidebar:
        a, b = st.columns(2)
        a.button('Select all', key=key+'_all', on_click=select_all)
        b.button('Clear', key=key+'_clear', on_click=clear)
        if key not in st.session_state:
            st.session_state[key] = options.copy()
        return st.multiselect(label, options, key=key,
            help='Independent filter; both ID Type filters must match. Select all restores every category.')
