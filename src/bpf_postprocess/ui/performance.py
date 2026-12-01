"""Session-local bounded memoization, on-demand exports and timings.

Cache keys cover complete call arguments (including values, not just row counts).
Serialized results isolate cached values from subsequent dataframe mutations.
No external files are unpickled; these bytes are produced only inside this session.
"""
from collections import OrderedDict
from hashlib import sha256
from time import perf_counter
import pickle
from concurrent.futures import ProcessPoolExecutor
from concurrent.futures.process import BrokenProcessPool
from multiprocessing import get_context

CACHE_BYTES = 128 * 1024**2
CACHE_ENTRIES = 48


class ResultCache:
    def __init__(self, budget=CACHE_BYTES, max_entries=CACHE_ENTRIES):
        self.budget = budget
        self.max_entries = max_entries
        self.entries = OrderedDict()
        self.size = 0

    def _key(self, func, args, kwargs):
        try:
            digest = sha256(pickle.dumps((args, sorted(kwargs.items())), protocol=5)).digest()
            return (func.__module__, func.__qualname__, digest)
        except (TypeError, pickle.PicklingError, AttributeError):
            return None

    def _read(self, key):
        if key is not None and key in self.entries:
            self.entries.move_to_end(key)
            return pickle.loads(self.entries[key]), True
        return None, False

    def _store(self, key, result):
        if key is None: return
        try:
            blob = pickle.dumps(result, protocol=5)
        except (TypeError, pickle.PicklingError, AttributeError):
            return
        if len(blob) > self.budget: return
        if key in self.entries: self.size -= len(self.entries.pop(key))
        while self.entries and (self.size + len(blob) > self.budget or len(self.entries) >= self.max_entries):
            _, old = self.entries.popitem(last=False)
            self.size -= len(old)
        self.entries[key] = blob
        self.size += len(blob)

    def call(self, func, *args, **kwargs):
        key = self._key(func, args, kwargs)
        result, hit = self._read(key)
        if not hit:
            result = func(*args, **kwargs)
            self._store(key, result)
        return result, hit

    def batch(self, func, calls, workers=1):
        """Independent pure tasks, ordered results and isolated per-task errors.

        Only uncached tasks are submitted. Spawn works on Windows; Streamlit
        widgets and session state stay in the parent. Pool lifetime is one batch.
        Returns (value, error, hit) per task and an execution-mode string.
        """
        if workers not in (1, 2): raise ValueError('Workers must be 1 or 2')
        calls = list(calls)
        output = [None] * len(calls)
        pending = []
        for i, (args, kwargs) in enumerate(calls):
            key = self._key(func, args, kwargs)
            value, hit = self._read(key)
            if hit: output[i] = (value, None, True)
            else: pending.append((i, key, args, kwargs))
        def serial(task):
            i, key, args, kwargs = task
            try:
                value, hit = self.call(func, *args, **kwargs)
                output[i] = (value, None, hit)
            except Exception as exc:
                output[i] = (None, exc, False)
        mode = 'cached' if not pending else 'serial'
        if workers == 2 and len(pending) >= 2:
            try:
                with ProcessPoolExecutor(max_workers=2, mp_context=get_context('spawn')) as pool:
                    jobs = [(task, pool.submit(func, *task[2], **task[3])) for task in pending]
                    mode = '2 processes'
                    for (i,key,_,_), future in jobs:
                        try:
                            value = future.result()
                        except BrokenProcessPool:
                            raise
                        except Exception as exc:
                            output[i] = (None, exc, False)
                        else:
                            self._store(key, value)
                            output[i] = (value, None, False)
            except (OSError, RuntimeError, BrokenProcessPool):
                # Local policies, spawn restrictions or unavailable processes.
                # Retry unfinished pure tasks only, preserving completed values.
                mode = 'serial fallback'
        for task in pending:
            if output[task[0]] is None: serial(task)
        return output, mode


def begin():
    import streamlit as st
    st.session_state['_perf_start'] = perf_counter()
    st.session_state['_perf_events'] = []
    if st.sidebar.checkbox('Performance monitor', key='analysis_performance_monitor'):
        if st.sidebar.button('Clear calculation cache', key='_perf_clear'):
            st.session_state.pop('_perf_cache', None)


def record(name, elapsed, hit=False):
    import streamlit as st
    events = st.session_state.setdefault('_perf_events', [])
    events.append((name, elapsed, hit))
    if len(events)>300: del events[:-300]


def _session_cache():
    import streamlit as st
    cache = st.session_state.get('_perf_cache')
    if cache is None:
        cache = ResultCache()
        st.session_state['_perf_cache'] = cache
    return cache


def cached(func, *args, **kwargs):
    start = perf_counter()
    result, hit = _session_cache().call(func, *args, **kwargs)
    record(func.__name__, perf_counter()-start, hit)
    return result


def cached_batch(func, calls, workers=1):
    start = perf_counter()
    results, mode = _session_cache().batch(func, calls, workers)
    record(f'{func.__name__} · {mode}', perf_counter()-start, mode=='cached')
    return results, mode


def lazy_download(container, label, data, file_name, mime, *, key=None, **kwargs):
    """Explicit preparation; no eager serialization and no stale download.

    Prepared bytes are offered only in this run. A subsequent change of any
    analysis input requires a new preparation. Download itself does not rerun.
    """
    import streamlit as st
    token = str(key if key is not None else file_name)
    if container.button('Prepare · '+label, key='_perf_prepare_'+token):
        start = perf_counter()
        try:
            with st.spinner('Preparing '+str(file_name)+'…'):
                payload = data()
        except Exception as exc:
            container.error(f'Cannot prepare export: {exc}')
            return
        record('Export '+str(file_name), perf_counter()-start)
        container.download_button(label, data=payload, file_name=file_name, mime=mime,
                                  key='_perf_download_'+token, on_click='ignore', **kwargs)


def show_monitor():
    import streamlit as st
    if not st.session_state.get('analysis_performance_monitor', False): return
    events = st.session_state.get('_perf_events', [])
    cache = st.session_state.get('_perf_cache')
    with st.sidebar.expander('Server processing timings', expanded=True):
        st.caption(f"Elapsed: {perf_counter()-st.session_state.get('_perf_start',perf_counter()):.3f} s (server only)")
        if cache is not None:
            st.caption(f'Cache: {len(cache.entries)} entries · {cache.size/1024**2:.1f} MiB')
        if events:
            import pandas as pd
            d=pd.DataFrame(events,columns=['Operation','Seconds','Cache hit'])
            st.dataframe(d.round({'Seconds':3}),hide_index=True,width='stretch')
        st.caption('Browser rendering and network transfer are not included. Fragment-only updates may include earlier events.')


def plotly_html_bytes(fig):
    return fig.to_html(include_plotlyjs=True).encode('utf-8')
