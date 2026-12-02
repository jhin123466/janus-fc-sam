"""L1 constraint layer tests — the rules that decide whether a molecule is chemistry.

Fully self-contained: this file carries its own reference molecules, writes them to
a temporary whitelist-learning file, and asserts on the filter's behaviour.  No data
files, no models, no network.

Run with pytest (`pytest tests/`) or standalone (`python tests/test_filter.py`).
"""
from __future__ import annotations

import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from janusfc.filter import CORE_REGISTRY, make_core_family_filter  # noqa: E402

# Reference SAMs used both as the whitelist learning source and as the "must pass"
# set.  Chains: ethyl / propyl / butyl.  Substituents: OMe, F, Cl, Ph, thiophene.
REFERENCE = {
    "2PACz": "O=P(O)(O)CCn1c2ccccc2c2ccccc21",
    "3PACz": "O=P(O)(O)CCCn1c2ccccc2c2ccccc21",
    "4PACz": "O=P(O)(O)CCCCn1c2ccccc2c2ccccc21",
    "MeO-2PACz": "COc1ccc2c3ccc(OC)cc3n(CCP(=O)(O)O)c2c1",
    "MeO-4PACz": "COc1ccc2c3ccc(OC)cc3n(CCCCP(=O)(O)O)c2c1",
    "3,6-diF-4PACz": "O=P(O)(O)CCCCn1c2ccc(F)cc2c2cc(F)ccc21",
    "3,6-diCl-4PACz": "O=P(O)(O)CCCCn1c2ccc(Cl)cc2c2cc(Cl)ccc21",
    "3,6-diOMe-4PACz": "O=P(O)(O)CCCCn1c2ccc(OC)cc2c2cc(OC)ccc21",
    "Ph-4PACz": "O=P(O)(O)CCCCn1c2ccc(-c3ccccc3)cc2c2cc(-c3ccccc3)ccc21",
    "Th-4PACz": "O=P(O)(O)CCCCn1c2ccc(-c3cccs3)cc2c2cc(-c3cccs3)ccc21",
}

# Chemically or grammatically invalid children — the classes that actually appeared
# in past rounds and voided them.
GARBAGE = {
    "no_anchor": "OCCn1c2ccccc2c2ccccc21",
    "two_phosphonates": "O=P(O)(O)CCn1c2ccc(P(=O)(O)O)cc2c2ccccc21",
    "bare_phosphine": "O=P(O)CCn1c2ccccc2c2ccccc21",
    "hypochlorite_O-Cl": "O=P(O)(O)CCCn1c2ccc(OCl)cc2c2ccccc21",
    "enamine": "O=P(O)(O)CCCn1c2ccc(C=CN)cc2c2ccccc21",
    "banned_site_1/8": "O=P(O)(O)CCCn1c2ccccc2c2ccccc21F",
    "wrong_core": "O=P(O)(O)CCCn(c1ccccc1)c1ccccc1",
    "unknown_substituent": "C[Si](C)(C)c1ccc2c3ccc([Si](C)(C)C)cc3n(CCCP(=O)(O)O)c2c1",
}


def _filter(extra=None):
    """Filter whose whitelist was learned from REFERENCE (+ optional extra)."""
    lines = list(REFERENCE.values()) + list(extra or [])
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False, encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
        path = fh.name
    return make_core_family_filter(path, verbose=False)


# --------------------------------------------------------------- acceptance
def test_reference_molecules_pass():
    filt, _, _ = _filter()
    rejected = [n for n, smi in REFERENCE.items() if not filt(smi)]
    assert not rejected, f"false kills: {rejected}"


def test_whitelist_generalises_to_new_combinations():
    """A chain and a substituent that were never together in one reference molecule
    still combine legally — the whitelist is learned per-fragment, not per-molecule."""
    filt, SUBS, CHAINS = _filter()
    assert filt("COc1ccc2c3ccc(OC)cc3n(CCCP(=O)(O)O)c2c1")   # OMe + propyl
    assert len(SUBS) >= 5 and len(CHAINS) >= 3


# --------------------------------------------------------------- rejection
def test_garbage_rejected():
    filt, _, _ = _filter()
    accepted = [n for n, smi in GARBAGE.items() if filt(smi)]
    assert not accepted, f"false accepts: {accepted}"


def test_reject_substituent_outside_learned_whitelist():
    """Valid chemistry, but never seen in the learning source -> out of scope."""
    filt, _, _ = _filter()
    assert not filt(GARBAGE["unknown_substituent"])


def test_single_anchor_is_enforced_in_both_directions():
    filt, _, _ = _filter()
    assert filt(REFERENCE["2PACz"])
    assert not filt(GARBAGE["two_phosphonates"])
    assert not filt(GARBAGE["no_anchor"])


# --------------------------------------------------------------- registry
def test_core_registry():
    assert set(CORE_REGISTRY) == {"carbazole", "benzofurocarbazole"}
    # most-specific-first matching: a 5-ring core must not be read as a carbazole
    assert CORE_REGISTRY["benzofurocarbazole"]["n_rings"] > CORE_REGISTRY["carbazole"]["n_rings"]


if __name__ == "__main__":
    fns = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    for fn in fns:
        fn()
        print(f"ok  {fn.__name__}")
    print(f"\n{len(fns)} passed")
