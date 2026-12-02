"""Seed-set tests: SELFIES round-trip, uniqueness, anchor reachability."""
from __future__ import annotations

import sys
from collections import deque
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from rdkit import Chem, RDLogger  # noqa: E402

from janusfc.seeds import read_smiles  # noqa: E402

RDLogger.DisableLog("rdApp.*")

ROUND = ROOT / "seeds" / "seeds_v4_round.txt"
UNION = ROOT / "seeds" / "seeds_v4_union.txt"


def test_counts():
    assert len(read_smiles(ROUND)) == 90
    assert len(read_smiles(UNION)) == 158


def test_selfies_roundtrip():
    """Every seed survives SMILES -> SELFIES -> SMILES (the GA's own alphabet)."""
    import selfies as sf
    bad = []
    for smi in read_smiles(ROUND):
        m = Chem.MolFromSmiles(smi)
        if m is None:
            bad.append((smi, "parse"))
            continue
        try:
            s = sf.encoder(Chem.MolToSmiles(m))
            back = sf.decoder(s)
        except Exception as e:  # noqa: BLE001
            bad.append((smi, str(e)[:40]))
            continue
        if Chem.MolFromSmiles(back) is None:
            bad.append((smi, "decode"))
    assert not bad, f"{len(bad)} failed round-trip: {bad[:3]}"


def test_unique():
    canon = {Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in read_smiles(ROUND)}
    assert len(canon) == 90


CARBAZOLE = Chem.MolFromSmarts("[nX3,nH]1c2ccccc2c2ccccc12")


def _core_n(m):
    """The carbazole N (not a substituent amine: those may come first by index)."""
    pm = m.GetSubstructMatch(CARBAZOLE)
    if pm:
        return pm[0]
    return [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "N"][0]


def test_anchor_reachable():
    """N -> P shortest path is 3-10 atoms and every intermediate is C or O."""
    bad = []
    for smi in read_smiles(ROUND):
        m = Chem.MolFromSmiles(smi)
        n_idx = _core_n(m)
        p_idx = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "P"][0]
        path = Chem.GetShortestPath(m, n_idx, p_idx)
        intermediates = [m.GetAtomWithIdx(i).GetSymbol() for i in path[1:-1]]
        if not (3 <= len(path) <= 10) or any(x not in ("C", "O") for x in intermediates):
            bad.append((smi, len(path), intermediates))
    assert not bad, f"{len(bad)} anchor paths out of spec: {bad[:3]}"


def test_single_anchor_everywhere():
    for smi in read_smiles(ROUND):
        m = Chem.MolFromSmiles(smi)
        assert sum(1 for a in m.GetAtoms() if a.GetSymbol() == "P") == 1
        assert m.HasSubstructMatch(Chem.MolFromSmarts("[PX4](=O)([OX2H])[OX2H]"))


if __name__ == "__main__":
    fns = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    for fn in fns:
        fn()
        print(f"ok  {fn.__name__}")
    print(f"\n{len(fns)} passed")
