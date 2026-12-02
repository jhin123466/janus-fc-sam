"""Seed / molecule-set helpers, self-contained.

Three invariants of the JANUS start population that are cheap to test and expensive
to learn from a 12 h job:

1. every molecule must survive SELFIES encoding with the curated alphabet,
2. the set must be duplicate-free after canonicalisation,
3. the anchor must be reachable from the carbazole N by a clean C/O path.
"""
from __future__ import annotations

import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from rdkit import Chem, RDLogger  # noqa: E402

from janusfc.alphabet import build_alphabet  # noqa: E402
from janusfc.seeds import filter_population, load_population, population_report  # noqa: E402

RDLogger.DisableLog("rdApp.*")

CARBAZOLE = Chem.MolFromSmarts("[nX3,nH]1c2ccccc2c2ccccc12")

POPULATION = [
    "O=P(O)(O)CCn1c2ccccc2c2ccccc21",                  # 2PACz
    "O=P(O)(O)CCCn1c2ccccc2c2ccccc21",                 # 3PACz
    "O=P(O)(O)CCCCn1c2ccccc2c2ccccc21",                # 4PACz
    "COc1ccc2c3ccc(OC)cc3n(CCP(=O)(O)O)c2c1",          # MeO-2PACz
    "O=P(O)(O)CCCCn1c2ccc(F)cc2c2cc(F)ccc21",          # 3,6-diF-4PACz
    "CCc1ccc2c3ccccc3n(CCCP(=O)(O)O)c2c1",             # asymmetric single-wing (must survive)
    "O=P(O)(O)CCCCn1c2ccc(-c3ccccc3)cc2c2cc(-c3ccccc3)ccc21",   # 3,6-diphenyl
    "O=P(O)(O)CCCCn1c2ccc(-c3cccs3)cc2c2cc(-c3cccs3)ccc21",      # 3,6-dithienyl (needs [S])
]


def _core_n(m):
    pm = m.GetSubstructMatch(CARBAZOLE)
    return pm[0] if pm else [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "N"][0]


def test_dedup_and_report():
    with tempfile.TemporaryDirectory() as td:
        a = Path(td) / "a.txt"
        b = Path(td) / "b.txt"
        a.write_text("\n".join(POPULATION[:3]) + "\n", encoding="utf-8")
        b.write_text("\n".join(POPULATION[2:4]) + "\n", encoding="utf-8")
        pop = load_population(a, b)
        assert len(pop) == 4, pop            # POPULATION[2] appears in both files
        assert population_report(pop)


def test_selfies_roundtrip_with_curated_alphabet():
    """Molecules survive the SELFIES round-trip, and stay inside the curated alphabet.

    Note: the curated alphabet drops [S] on purpose, so S-heterocycles (thiophene)
    are excluded here — see janusfc/alphabet.py."""
    import selfies as sf

    alphabet = set(build_alphabet())
    used = set()
    for smi in POPULATION:
        m = Chem.MolFromSmiles(smi)
        assert m is not None
        s = sf.encoder(Chem.MolToSmiles(m))
        used |= set(sf.split_selfies(s))
        assert Chem.MolFromSmiles(sf.decoder(s)) is not None
    assert not (used - alphabet), f"tokens outside the curated alphabet: {used - alphabet}"


def test_unique_after_canonicalisation():
    canon = {Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in POPULATION}
    assert len(canon) == len(POPULATION)


def test_anchor_reachable():
    """N -> P path is 3-10 atoms with only C/O intermediates."""
    for smi in POPULATION:
        m = Chem.MolFromSmiles(smi)
        path = Chem.GetShortestPath(m, _core_n(m),
                                    [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "P"][0])
        assert 3 <= len(path) <= 10, (smi, len(path))
        assert all(m.GetAtomWithIdx(i).GetSymbol() in ("C", "O") for i in path[1:-1]), smi


def test_population_filtering():
    def fake(smi):
        return "F" not in smi

    kept = filter_population(POPULATION, fake)
    assert len(kept) == len(POPULATION) - 1


if __name__ == "__main__":
    fns = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    for fn in fns:
        fn()
        print(f"ok  {fn.__name__}")
    print(f"\n{len(fns)} passed")
