"""Alphabet tests: the mutation alphabet is the main source of chemical garbage."""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from janusfc.alphabet import build_alphabet  # noqa: E402


def test_no_charged_or_exotic_tokens():
    for mode in ("open", "fc"):
        a = build_alphabet(mode)
        assert not [t for t in a if "+1expl" in t or "-1expl" in t],             f"{mode}: charged tokens survived"
        assert not {"[I]", "[S]", "[=S]", "[#S]"} & set(a), f"{mode}: bare S/I survived"
        assert not [t for t in a if t.startswith("Branch3")], f"{mode}: Branch3 survived"


def test_open_alphabet_has_ring_tokens():
    """Fused cores (benzofurocarbazole) cannot be spelled without ring tokens."""
    a = set(build_alphabet("open"))
    assert any("Ring" in t for t in a)


def test_fc_alphabet_is_closed():
    a = set(build_alphabet("fc"))
    assert not [t for t in a if "Ring" in t]


def test_alphabet_is_a_strict_subset_of_default():
    import selfies as sf
    full = set(sf.get_semantic_robust_alphabet())
    for mode in ("open", "fc"):
        assert set(build_alphabet(mode)) <= full


if __name__ == "__main__":
    fns = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    for fn in fns:
        fn()
        print(f"ok  {fn.__name__}")
    print(f"\n{len(fns)} passed")
