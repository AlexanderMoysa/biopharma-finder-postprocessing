"""Shared, local protein-ribbon icon for both Mapping launch buttons."""
from urllib.parse import quote

MAPPING_BUTTON_LABEL = "Mapping · selected peptides"
MAPPING_BUTTON_KEYS = ("mapping_open_peptide_comparison", "mapping_open_multi_sample")

# Original small ribbon illustration: a helix, a beta strand and a connecting loop.
# No remote asset or icon library required.
PROTEIN_RIBBON_SVG = """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 32 32">
<path d="M5 23 C1 18 4 11 9 11 C14 11 15 19 20 18 C25 17 28 12 26 7" fill="none" stroke="#cb8a31" stroke-width="2.6" stroke-linecap="round"/>
<path d="M7 7 C3 4 1 8 5 11 L12 17 C16 20 19 16 15 13 L8 7" fill="none" stroke="#246d9a" stroke-width="5" stroke-linecap="round" stroke-linejoin="round"/>
<path d="M7 7 C3 4 1 8 5 11 L12 17 C16 20 19 16 15 13 L8 7" fill="none" stroke="#61c7de" stroke-width="2.9" stroke-linecap="round" stroke-linejoin="round"/>
<path d="M9 23 L21 9 L18 7 L29 5 L28 16 L25 13 L13 27 Z" fill="#a189df" stroke="#674ea6" stroke-width="0.9" stroke-linejoin="round"/>
<path d="M13 27 C16 31 23 29 25 24 C27 21 24 18 21 20" fill="none" stroke="#cb8a31" stroke-width="2.6" stroke-linecap="round"/>
</svg>"""


def mapping_button_css() -> str:
    """Scope the decorative SVG to these two stable Streamlit widget keys."""
    selectors = ", ".join(f".st-key-{key} button::before" for key in MAPPING_BUTTON_KEYS)
    uri = "data:image/svg+xml," + quote(PROTEIN_RIBBON_SVG, safe="")
    return f"""<style>
{selectors} {{
    content: "";
    display: inline-block;
    width: 1.2em;
    height: 1.2em;
    flex: 0 0 1.2em;
    margin-inline-end: 0.15em;
    background: url('{uri}') center / contain no-repeat;
}}
</style>"""
