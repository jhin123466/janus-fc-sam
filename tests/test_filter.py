"""L1 constraint layer tests — the rules that decide whether a molecule is chemistry.

Runs with pytest (`pytest tests/`) or standalone (`python tests/test_filter.py`).
No surrogate model, no network, no downloads: pure RDKit.
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from janusfc.filter import make_core_family_filter  # noqa: E402
from janusfc.seeds import read_smiles  # noqa: E402

LEARN = ROOT / "seeds" / "learn_source_v4.txt"
ROUND = ROOT / "seeds" / "seeds_v4_round.txt"


def _filter():
    return make_core_family_filter(str(LEARN), verbose=False)


# --------------------------------------------------------------- acceptance
def test_whitelist_learned():
    """The learning source must teach the filter 55 substituents / 22 chains."""
    filt, SUBS, CHAINS = _filter()
    assert len(SUBS) == 55, f"substituents {len(SUBS)}"
    assert len(CHAINS) == 22, f"chains {len(CHAINS)}"


def test_all_designed_seeds_pass():
    """All 90 v4 seeds pass their own learned filter; this is the release gate."""
    filt, _, _ = _filter()
    seeds = read_smiles(ROUND)
    bad = [s for s in seeds if not filt(s)]
    assert len(seeds) == 90
    assert not bad, f"{len(bad)} seeds rejected: {bad[:3]}"


def test_truth_molecules_pass():
    """Known literature SAMs must survive the filter (no false kills)."""
    filt, _, _ = _filter()
    truths = {
        "2PACz": "O=P(O)(O)CCn1c2ccccc2c2ccccc21",
        "MeO-2PACz": "COc1ccc2c3ccc(OC)cc3n(CCP(=O)(O)O)c2c1",
        "4PACz": "O=P(O)(O)CCCCn1c2ccccc2c2ccccc21",
    }
    for name, smi in truths.items():
        assert filt(smi), f"{name} wrongly rejected"


# --------------------------------------------------------------- rejection
def test_reject_anchor_violations():
    """Anchor identity: exactly one phosphonic diacid or one COOH, C-linked only."""
    filt, _, _ = _filter()
    cases = {
        "no_anchor": "OCCn1c2ccccc2c2ccccc21",
        "two_phosphonates": "O=P(O)(O)CCn1c2ccc(P(=O)(O)O)cc2c2ccccc21",
        "bare_phosphine": "O=P(O)CCn1c2ccccc2c2ccccc21",
    }
    for name, smi in cases.items():
        assert not filt(smi), f"{name} should be rejected"


def test_reject_liu4_exploits():
    """The exact garbage classes that voided the liu4 round (2026-09-02)."""
    filt, _, _ = _filter()
    cases = {
        "hypochlorite_O-Cl": "O=P(O)(O)CCCn1c2ccc(OCl)cc2c2ccccc21",
        "enamine": "O=P(O)(O)CCCn1c2ccc(C=CN)cc2c2ccccc21",
    }
    for name, smi in cases.items():
        assert not filt(smi), f"{name} should be rejected"


def test_reject_wrong_site_and_core():
    """Position rules (1/8 banned) and core rules (carbazole family only)."""
    filt, _, _ = _filter()
    cases = {
        "site_1/8": "O=P(O)(O)CCCn1c2ccccc2c2ccccc21F",
        "triphenylamine_core": "O=P(O)(O)CCCn(c1ccccc1)c1ccccc1",
    }
    for name, smi in cases.items():
        assert not filt(smi), f"{name} should be rejected"


def test_reject_substituent_not_in_whitelist():
    """A chemically fine but never-seen substituent is rejected by design."""
    filt, _, _ = _filter()
    # 3,6-di(SiMe3) — valid chemistry, absent from the learning source
    assert not filt("C[Si](C)(C)c1ccc2c3ccc([Si](C)(C)C)cc3n(CCCP(=O)(O)O)c2c1")


def test_core_family_registry():
    """Benzofurocarbazole is a recognised core (the fc_v3 extension)."""
    from janusfc.filter import CORE_REGISTRY
    assert set(CORE_REGISTRY) == {"carbazole", "benzofurocarbazole"}


if __name__ == "__main__":
    fns = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    for fn in fns:
        fn()
        print(f"ok  {fn.__name__}")
    print(f"\n{len(fns)} passed")
