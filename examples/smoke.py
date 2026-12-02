"""End-to-end smoke test of the model-free path (no weights, no network).

    python examples/smoke.py

Exercises: filter -> fitness recomputation -> ranking -> PNG grid.
"""
from __future__ import annotations

import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from janusfc.filter import make_core_family_filter          # noqa: E402
from janusfc.rank import draw_grid, in_band, rank_rows      # noqa: E402
from janusfc.scorers.base import FitnessParams              # noqa: E402
from janusfc.seeds import read_smiles                       # noqa: E402

SEEDS = ROOT / "seeds" / "seeds_v4_round.txt"
LEARN = ROOT / "seeds" / "learn_source_v4.txt"

filt, SUBS, CHAINS = make_core_family_filter(str(LEARN), verbose=True)
seeds = read_smiles(SEEDS)
print(f"\nseeds: {len(seeds)}, pass filter: {sum(filt(s) for s in seeds)}")

# pretend an enumeration produced these numbers for the first 8 seeds
rows = [{"smiles": s, "HOMO_eV": -5.35 + 0.04 * (i % 5), "Dipole_D": 2.6 + 0.25 * (i % 3)}
        for i, s in enumerate(seeds[:8])]

params = FitnessParams(homo_target=-5.35, dipole_lo=2.5, dipole_hi=3.5)
ranked = rank_rows(rows, params, ref_smiles=seeds)
print(f"\n{'#':>2}  {'fitness':>7}  {'HOMO':>7}  {'dipole':>6}  {'SA':>5}  in band")
for r in ranked:
    print(f"{r['rank']:>2}  {r['fitness']:>7.3f}  {r['HOMO_eV']:>7.3f}  "
          f"{r['Dipole_D']:>6.2f}  {r['SA']:>5.2f}  {in_band(r, params)}")

with tempfile.TemporaryDirectory() as td:
    png = Path(td) / "top4.png"
    top = ranked[:4]
    draw_grid([r["smiles"] for r in top], png,
              [f"#{r['rank']} fit={r['fitness']:.3f}" for r in top])
    print(f"\ngrid written: {png} ({png.stat().st_size // 1024} kB)")
