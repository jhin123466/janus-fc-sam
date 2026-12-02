"""Alphabet tests: the mutation alphabet is the main source of chemical garbage."""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from janusfc.alphabet import build_alphabet, describe  # noqa: E402


def test_no_charged_or_exotic_tokens():
    a = build_alphabet()
    assert not [t for t in a if "+1expl" in t or "-1expl" in t]
    assert "[I]" not in a
    assert not [t for t in a if t.startswith("Branch3")]


def test_sulfur_is_kept():
    """Regression: [S] is the sulfur atom, not a junk token.  Dropping it made
    thiophene unspellable while the seed set contained thiophene."""
    import selfies as sf
    from rdkit import Chem

    assert "[S]" in build_alphabet()
    e = sf.encoder("c1ccsc1")
    assert "[S]" in sf.split_selfies(e)
    assert Chem.MolFromSmiles(sf.decoder(e)) is not None


def test_ring_tokens_are_kept():
    """Fused cores (benzofurocarbazole) cannot be spelled without ring closures."""
    assert any("Ring" in t for t in build_alphabet())


def test_is_a_strict_subset_of_the_library_default():
    import selfies as sf
    full = set(sf.get_semantic_robust_alphabet())
    a = set(build_alphabet())
    assert a < full
    assert len(a) >= 25


def test_describe_runs():
    assert "tokens" in describe()


if __name__ == "__main__":
    fns = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    for fn in fns:
        fn()
        print(f"ok  {fn.__name__}")
    print(f"\n{len(fns)} passed")
