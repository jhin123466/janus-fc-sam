# Seeds

The start population, and — because the filter learns its whitelist from it — the
**definition of the search space**.

| File | Lines | What it is |
|---|---|---|
| `learn_source_v4.txt` | 207 | the learning source: legacy 76 + 90 designed + enumeration-derived. The filter reads *this* to derive the allowed substituents/chains. |
| `seeds_v4_round.txt` | 90 | the round population. `generation_size >= 90`. |
| `seeds_v4_union.txt` | 158 | warm start = 90 designed + 68 legacy (with legacy duplicates removed). |
| `seeds_v4_round.csv` | 90 | same as above with 30 property columns (block/axis/tag, heavy, MW, cLogP, rings, HBD, TPSA, rotB, Fsp3, substituents, chain). |
| `design_v4_all.txt` / `.csv` | 172 | the full design set before selection (8 axes). |
| `legacy/fc_seeds68.txt` | 68 | the older literature/commercial seed set. |
| `legacy/fc_v3_extra_seeds.txt` | 8 | fused-ring extension seeds. |

Regeneration: `cd seed_design && python design_seeds_v4.py && python sanitize_v4.py &&
python fix_final.py && python anchor_check.py` (~10 s, rewrites the files above).

The design rationale for the eight axes (A chain homologues, B 3,6 symmetric, C 2,7 isomers,
D asymmetric push–pull, E heteroaryl extension, F fused cores, G branched chains, H π-spacers),
including the 17 structures rejected for chemical impossibility, is in
[`../docs/seed_population_v4.md`](../docs/seed_population_v4.md).
