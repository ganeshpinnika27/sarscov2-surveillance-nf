#!/usr/bin/env python3
"""Pango lineage name handling.

Pango names are aliased: AY.4 is a short name for B.1.617.2.4. Comparing
lineage calls as plain strings therefore counts a correct call as wrong
whenever the naming has moved on, which it has for every truth label in the
CDC datasets, assigned in 2021. Expanding the alias first makes a call
comparable to a label written years earlier.
"""
import json
from pathlib import Path

# Recombinants (X*) have several parents, so they have no single lineage path.
RECOMBINANT_PREFIX = "X"
UNASSIGNED = {"", "-", "None", "Unassigned", "unassigned", "nan"}


def find_alias_key():
    """Locate alias_key.json inside the installed pangolin-data package."""
    try:
        import pangolin_data

        path = Path(pangolin_data.__file__).parent / "data" / "alias_key.json"
        if path.exists():
            return path
    except ImportError:
        pass
    return None


def load_aliases(path=None):
    path = Path(path) if path else find_alias_key()
    if not path or not path.exists():
        return {}
    with open(path) as fh:
        raw = json.load(fh)
    # Values are either a parent lineage string or, for recombinants, a list.
    return {k: v for k, v in raw.items() if isinstance(v, str) and v}


def expand(lineage, aliases, _depth=0):
    """Expand an aliased Pango name to its full path from A or B.

    AY.4 -> B.1.617.2.4. Names that are already unaliased come back unchanged.
    """
    if not lineage or lineage in UNASSIGNED:
        return ""
    if _depth > 10:  # guard against a malformed alias cycle
        return lineage
    head, _, tail = lineage.partition(".")
    if head in ("A", "B"):
        return lineage
    parent = aliases.get(head)
    if not parent:
        return lineage
    expanded = expand(parent, aliases, _depth + 1)
    return f"{expanded}.{tail}" if tail else expanded


def relationship(called, truth, aliases):
    """How a called lineage relates to the expected one.

    Returns one of:
      exact      same lineage after expanding aliases
      descendant the call is a sublineage of the expected lineage
      ancestor   the call is a parent of the expected lineage, i.e. less precise
      mismatch   neither contains the other
      unassigned no call was made
    """
    if called in UNASSIGNED or truth in UNASSIGNED:
        return "unassigned"
    a, b = expand(called, aliases), expand(truth, aliases)
    if a == b:
        return "exact"
    # A recombinant call cannot be placed on a single lineage path.
    if a.startswith(RECOMBINANT_PREFIX) or b.startswith(RECOMBINANT_PREFIX):
        return "mismatch"
    if a.startswith(b + "."):
        return "descendant"
    if b.startswith(a + "."):
        return "ancestor"
    return "mismatch"


def is_correct(relation):
    """Treat a call as correct if it names the expected lineage or a child.

    A descendant call is the right answer under a newer naming scheme: calling
    a 2021 B.1.617.2 sample AY.4 is more precise, not wrong. An ancestor call
    is scored as incorrect because it loses the distinction the label makes.
    """
    return relation in ("exact", "descendant")
