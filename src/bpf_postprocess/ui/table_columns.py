"""Per-table display controls; complete source and export data remain intact."""
from __future__ import annotations
import hashlib


def column_order(columns, chosen, required=()):
    allowed=set(chosen)|set(required)
    return [c for c in columns if c in allowed]


def _choose(frame, table_id, required=()):
    import streamlit as st
    cols=list(frame.columns)
    required=tuple(c for c in required if c in cols)
    options=[c for c in cols if c not in required]
    sig=hashlib.sha1(repr(cols).encode()).hexdigest()[:12]
    with st.popover('Displayed columns'):
        selected=st.multiselect('Select columns to display', options, default=options, key=f'table_columns_{table_id}_{sig}')
        if required:
            st.caption('Always visible: '+', '.join(required))
        st.caption('Display only; calculations and downloads retain every column.')
    return column_order(cols,selected,required)


def show_table(frame, *, table_id, **kwargs):
    import streamlit as st
    from contextlib import nullcontext
    from bpf_postprocess.ui.expanded_view import expanded_view
    scope=expanded_view(table_id,'table') if table_id.startswith('uv_') else nullcontext(False)
    with scope as expanded:
        order=_choose(frame,table_id)
        if not order:
            st.info('No columns selected. Re-enable columns above to display the table.')
            return None
        if expanded: kwargs['height'] = 720
        if table_id.startswith('uv_'): kwargs.setdefault('key', 'table_grid_'+table_id)
        return st.dataframe(frame,column_order=order,**kwargs)


def edit_table(frame, *, table_id, required=(), **kwargs):
    import streamlit as st
    from contextlib import nullcontext
    from bpf_postprocess.ui.expanded_view import expanded_view
    scope=expanded_view(table_id,'table') if table_id.startswith('uv_') else nullcontext(False)
    with scope as expanded:
        order=_choose(frame,table_id,required)
        if not order:
            st.info('No columns selected. Re-enable columns above to edit the table.')
            return frame.copy()
        if expanded: kwargs['height'] = 720
        if table_id.startswith('uv_'): kwargs.setdefault('key', 'table_editor_'+table_id)
        return st.data_editor(frame,column_order=order,**kwargs)
