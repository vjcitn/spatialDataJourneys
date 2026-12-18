#!/bin/sh
## Whole-section viewer: RCTD calls over the H&E, transcripts once zoomed in.
## See make-section-view.md. Extra arguments go to section_view.py,
## e.g. --center 9800 4400 (microns).
: "${XENPANC_PY:?set XENPANC_PY to a Python with requirements.txt installed}"
: "${XENPANC_CALLS_STORE:?set XENPANC_CALLS_STORE to the store written by write_calls.R}"
: "${XENPANC_SECTION_TX:?set XENPANC_SECTION_TX to the directory written by section_tx.R}"
[ -n "$XENPANC_HE" ] && [ -n "$XENPANC_HE_ALIGNMENT" ] ||
    echo "XENPANC_HE / XENPANC_HE_ALIGNMENT unset: no H&E underlay" >&2
exec "$XENPANC_PY" "$(dirname "$0")/section_view.py" \
    "$XENPANC_CALLS_STORE" "$XENPANC_SECTION_TX" "$@"
