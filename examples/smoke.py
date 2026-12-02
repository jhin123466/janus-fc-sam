"""End-to-end smoke test of the model-free path (no weights, no data files).

    python examples/smoke.py

filter -> fitness recomputation -> ranking -> PNG grid, on eight inline molecules.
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

MOLS = [
    "O=P(O)(O)CCn1c2ccccc2c2ccccc21",
    "O=P(O)(O)CCCn1c2ccccc2c2ccccc21",
    "O=P(O)(O)CCCCn1c2ccccc2c2ccccc21",
    "COc1ccc2c3ccc(OC)cc3n(CCP(=O)(O)O)c2c1",
    "O=P(O)(O)CCCCn1c2ccc(F)cc2c2cc(F)ccc21",
    "O=P(O)(O)CCCCn1c2ccc(Cl)cc2c2cc(Cl)ccc21",
    "CCc1ccc2c3ccccc3n(CCCP(=O)(O)O)c2c1",
    "O=P(O)(O)CCCCn1c2ccc(-c3ccccc3)cc2c2cc(-c3ccccc3)ccc21",
]

# --- L1: the filter learns its whitelist from a seed file you supply ---
with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False, encoding="utf-8") as fh:
    fh.write("\n".join(MOLS) + "\n")
    seed_file = fh.name
filt, SUBS, CHAINS = make_core_family_filter(seed_file, verbose=True)
print(f"\nmolecules: {len(MOLS)}, pass filter: {sum(filt(m) for m in MOLS)}")

# --- L2 + ranking: pretend an enumeration produced these properties ---
rows = [{"smiles": s, "HOMO_eV": -5.35 + 0.04 * (i % 5), "Dipole_D": 2.6 + 0.25 * (i % 3)}
        for i, s in enumerate(MOLS)]
params = FitnessParams(homo_target=-5.35, dipole_lo=2.5, dipole_hi=3.5)
ranked = rank_rows(rows, params, ref_smiles=MOLS)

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
