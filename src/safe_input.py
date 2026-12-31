"""Checks for text that ends up in a URL, a file path or a ChimeraX command. Pure Python (no ChimeraX needed)."""
import re as _re

_UNIPROT_RE = _re.compile(r"[A-Za-z][A-Za-z0-9]{5,9}(-[0-9]{1,3})?")


def is_uniprot_accession(text):
    """True for a plausible UniProt accession (optionally with isoform suffix): no path or URL characters."""
    return bool(_UNIPROT_RE.fullmatch(text or ""))


def unsafe_for_command(path):
    """True if a file name would break or extend a ChimeraX command: ChimeraX splits commands at ';'."""
    s = str(path)
    return any(c in s for c in ';"') or any(ord(c) < 32 for c in s)
