"""Model-free ranking path (no weights, no data files).

This is how a finished round gets re-targeted: same HOMO/dipole numbers, new targets,
instant new ranking.
"""
from __future__ import annotations

import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from janusfc.rank import draw_grid, in_band, rank_rows  # noqa: E402
from janusfc.scorers.base import FitnessParams  # noqa: E402
from janusfc.symmetry import carbazole_36_symmetric  # noqa: E402

MOLS = [
    "O=P(O)(O)CCn1c2ccccc2c2ccccc21",
    "O=P(O)(O)CCCn1c2ccccc2c2ccccc21",
    "O=P(O)(O)CCCCn1c2ccccc2c2ccccc21",
    "COc1ccc2c3ccc(OC)cc3n(CCP(=O)(O)O)c2c1",
    "O=P(O)(O)CCCCn1c2ccc(F)cc2c2cc(F)ccc21",
    "CCc1ccc2c3ccccc3n(CCCP(=O)(O)O)c2c1",
    "O=P(O)(O)CCCCn1c2ccc(Cl)cc2c2cc(Cl)ccc21",
    "O=P(O)(O)CCCCn1c2ccc(-c3ccccc3)cc2c2cc(-c3ccccc3)ccc21",
]


def _table():
    """Pretend an enumeration produced these HOMO/dipole numbers."""
    return [{"smiles": s,
             "HOMO_eV": -5.35 + 0.05 * (i % 4),
             "Dipole_D": 2.6 + 0.2 * (i % 3)} for i, s in enumerate(MOLS)]


def test_ranking_is_sorted_and_complete():
    ranked = rank_rows(_table(), FitnessParams(), ref_smiles=MOLS[:4])
    assert len(ranked) == len(MOLS)
    fits = [r["fitness"] for r in ranked]
    assert fits == sorted(fits, reverse=True)
    assert ranked[0]["rank"] == 1


def test_best_candidate_hits_the_target():
    p = FitnessParams()
    best = rank_rows(_table(), p)[0]
    assert abs(best["HOMO_eV"] - p.homo_target) <= 0.1
    assert p.dipole_lo <= best["Dipole_D"] <= p.dipole_hi
    assert in_band(best, p)


def test_retarget_reorders_the_same_molecules():
    rows = _table()
    a = rank_rows(rows, FitnessParams(homo_target=-5.35, dipole_lo=2.5, dipole_hi=3.5))
    b = rank_rows(rows, FitnessParams(homo_target=-5.60, dipole_lo=3.0, dipole_hi=4.0))
    assert [r["smiles"] for r in a] != [r["smiles"] for r in b]


def test_symmetry_is_soft():
    assert carbazole_36_symmetric("COc1ccc2c3ccc(OC)cc3n(CCP(=O)(O)O)c2c1") is True
    assert carbazole_36_symmetric("O=P(O)(O)CCn1c2ccccc2c2ccccc21") is True    # bare core
    assert carbazole_36_symmetric("CCc1ccc2c3ccccc3n(CCCP(=O)(O)O)c2c1") is False
    assert carbazole_36_symmetric("O=P(O)(O)CCCn(c1ccccc1)c1ccccc1") is None    # no carbazole


def test_grid_png_written():
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "top4.png"
        draw_grid(MOLS[:4], out)
        assert out.exists() and out.stat().st_size > 1000


if __name__ == "__main__":
    fns = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    for fn in fns:
        fn()
        print(f"ok  {fn.__name__}")
    print(f"\n{len(fns)} passed")
