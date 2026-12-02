# Seed design (8 orthogonal axes)

Generates the start population. Pure RDKit, ~10 s end to end, deterministic.

```bash
python design_seeds_v4.py    # 8 axes -> 172 unique designs  -> seeds/design_v4_all.{csv,txt}
python sanitize_v4.py        # flags chemically impossible pi-spacers (enamine/ynamine/...)
python fix_final.py          # selects the round set -> seeds/seeds_v4_round.{csv,txt}
                             #                       seeds/seeds_v4_union.txt
python anchor_check.py       # verifies N->P reachability (3-10 atoms, C/O only)
```

Expected output of the final step: `anchor ok: 90 / 90`, blocks
`A 10, B 27, C 11, D 10, E 2, F 14, G 8, H 8`.

| Axis | Meaning | Why it is a separate axis |
|---|---|---|
| A | N-chain homologues, n = 1…6 | controls anchor–core distance; a ±0.1–0.3 eV HOMO knob |
| B | 3,6 symmetric substituents (26) | the primary HOMO knob (donor→acceptor spectrum) |
| C | 2,7 symmetric isomers | different electronic coupling; only 11 literature examples exist |
| D | asymmetric push–pull pairs | the only way to break the dipole symmetry constraint |
| E | heteroaryl extension (EDOT) | conjugation length without changing the core |
| F | fused cores (BFPCz / DBCz / NCz) | expands beyond carbazole |
| G | branched / cyclic chains | anti-aggregation, packing control |
| H | π-spacers (phenylene / styryl / ethynyl) | conjugation vs. insulation at the anchor |

**The one non-obvious rule**: π spacers must attach to the *ring*, never to the carbazole
nitrogen. `N–C=C` and `N–C≡C` are enamines/ynamines (17 initially designed structures were
rejected for exactly this) — they hydrolyse and polymerise, so they can never be a real SAM.

Design rationale, statistics and known limitations: [`../docs/seed_population_v4.md`](../docs/seed_population_v4.md).
