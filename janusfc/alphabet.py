"""SELFIES alphabet construction.

JANUS mutates SELFIES strings; whatever tokens are in its alphabet can end up in
a child molecule.  The library default is `selfies.get_semantic_robust_alphabet()`
(~70 tokens, including charged `expl` states and bare S/P) — this is the single
largest source of chemically absurd offspring (O-Cl hypochlorites, P=C
phosphaalkenes, ...).  Narrowing the alphabet is the cheapest chemical-stability
lever available without touching the source of JANUS.

Two curated sets are provided:

* ``fc``  — the ~30-token set used in the fixed-core rounds (no ring-closure
  tokens, so fused-ring cores cannot be written; good for a *closed* carbazole
  search space).
* ``open`` — the fc set plus the ring-closure / oxygen tokens needed to spell
  fused cores (benzofurocarbazole, dibenzocarbazole).  This is what
  ``run_janus_fc_v3.py`` used for the core-family round.
"""
from __future__ import annotations

# Tokens dropped in *both* sets: every charged "expl" state (the documented
# root cause of O-Cl / abnormal-valence offspring), bare sulfur, and iodine
# (iodinated SAMs have historically been rejected at the DFT stage).
_DROP_EXPL = ("+1expl", "-1expl")
_DROP_ALWAYS = {
    "[S]", "[=S]", "[#S]", "[#S+1expl]", "[S+1expl]", "[S-1expl]",
    "[=S+1expl]", "[=S-1expl]", "[I]",
}


def build_alphabet(mode: str = "open") -> list[str]:
    """Return the curated SELFIES alphabet as a sorted list.

    mode="open"  -> fc tokens + ring-closure tokens (fused cores possible)
    mode="fc"    -> ring-closure tokens and [O] removed (closed carbazole space)
    """
    import selfies as sf

    full = sorted(sf.get_semantic_robust_alphabet())
    drop = {t for t in full if any(x in t for x in _DROP_EXPL)}
    drop |= {t for t in _DROP_ALWAYS if t in full}
    drop |= {t for t in full if t.startswith("Branch3")}  # triple branching -> junk
    if mode == "fc":
        drop |= {t for t in full if "Ring" in t}
        drop |= {"[O]"} & set(full)
    keep = [t for t in full if t not in drop]
    return keep


def describe(mode: str = "open") -> str:
    import selfies as sf
    full = set(sf.get_semantic_robust_alphabet())
    k = build_alphabet(mode)
    return f"alphabet[{mode}]: {len(k)} tokens (default {len(full)})"
