"""Separate routine importer provenance from actionable data-quality warnings.

Do not mutate ImportResult.warnings: project and audit data retain all notes.
Unrecognized messages are visible by default.
"""
_ROUTINE_PREFIXES = (
    'EXPERIMENTAL PMF READER: independently cross-check against Thermo CSV',
    'PMF Sequence and Mod are derived from ID text and protein reference;',
    'PMF native run ASR, ID Type and average mass decoded for validated record layout.',
    'PMF + BF CSV verified and enriched:',
)


def split_import_notes(messages):
    routine, issues = [], []
    for message in messages:
        text = str(message)
        # Loader prefixes messages with the filename or experiment and ': '.
        if any(text.startswith(p) or ': '+p in text for p in _ROUTINE_PREFIXES):
            routine.append(text)
        else:
            issues.append(text)
    return routine, issues


def render_import_notes(st, messages):
    routine, issues = split_import_notes(messages)
    for message in issues:
        st.warning(message)
    if routine:
        with st.expander('Import notes and data provenance', expanded=False):
            for message in routine:
                st.write(message)
