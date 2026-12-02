"""Model-free ranking path: this is how the 4PACz re-target round produced its
179 double hits in minutes — same numbers, new targets."""
from __future__ import annotations

import csv
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from janusfc.rank import draw_grid, in_band, rank_rows  # noqa: E402
from janusfc.scorers.base import FitnessParams  # noqa: E402
from janusfc.seeds import read_smiles  # noqa: E402
from janusfc.symmetry import carbazole_36_symmetric  # noqa: E402

SEEDS = read_smiles(ROOT / "seeds" / "seeds_v4_round.txt")


def _table():
    """Pretend an enumeration produced these HOMO/dipole numbers."""
    rows = []
    for i, smi in enumerate(SEEDS[:12]):
        rows.append({"smiles": smi,
                     "HOMO_eV": -5.35 + 0.05 * (i % 4),
                     "Dipole_D": 2.6 + 0.2 * (i % 3)})
    return rows


def test_ranking_is_sorted_and_complete():
    p = FitnessParams()
    ranked = rank_rows(_table(), p, ref_smiles=SEEDS[:20])
    assert len(ranked) == 12
    fits = [r["fitness"] for r in ranked]
    assert fits == sorted(fits, reverse=True)
    assert ranked[0]["rank"] == 1


def test_best_candidate_hits_the_target():
    p = FitnessParams()
    ranked = rank_rows(_table(), p)
    best = ranked[0]
    assert abs(best["HOMO_eV"] - p.homo_target) <= 0.1
    assert p.dipole_lo <= best["Dipole_D"] <= p.dipole_hi
    assert in_band(best, p)


def test_retarget_changes_the_ranking():
    """Changing only the target must re-order the same molecules (the round trick)."""
    rows = _table()
    a = rank_rows(rows, FitnessParams(homo_target=-5.35, dipole_lo=2.5, dipole_hi=3.5))
    b = rank_rows(rows, FitnessParams(homo_target=-5.60, dipole_lo=3.0, dipole_hi=4.0))
    assert [r["smiles"] for r in a] != [r["smiles"] for r in b]


def test_symmetry_is_soft():
    assert carbazole_36_symmetric("COc1ccc2c3ccc(OC)cc3n(CCP(=O)(O)O)c2c1") is True
    assert carbazole_36_symmetric("O=P(O)(O)CCn1c2ccccc2c2ccccc21") is True  # bare core
    assert carbazole_36_symmetric("CCc1ccc2c3ccccc3n(CCP(=O)(O)O)c2c1") is False


def test_grid_png_written():
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "top4.png"
        draw_grid(SEEDS[:4], out)
        assert out.exists() and out.stat().st_size > 1000


if __name__ == "__main__":
    fns = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    for fn in fns:
        fn()
        print(f"ok  {fn.__name__}")
    print(f"\n{len(fns)} passed")
