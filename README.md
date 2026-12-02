# Constrained JANUS for SAM molecular design

**A fixed-core, chemistry-constrained genetic algorithm for designing self-assembled-monolayer
(SAM) molecules for perovskite solar cells — and the honest record of what it actually achieves.**

The search engine is [JANUS](https://github.com/aspuru-guzik-group/janus) (parallel-tempered GA
guided by a deep-network classifier, Aspuru-Guzik group). This repository is everything *around*
it that turned it into a usable design tool: a hard chemical filter that defines the legal
molecular space, a whitelist that is **learned from the seed set**, a curated SELFIES alphabet,
a 90-molecule seed population built along 8 orthogonal design axes, and a DFT gate that decides
what is real.

> Everything here was validated against **13 rounds** of GA + enumerative design (2026-08 → 2026-11).
> The numbers below are measured, including the ones that are unflattering.

| | |
|---|---|
| Search space | carbazole / benzofurocarbazole core, 3,6 + 2,7 sites, 55 substituents, 22 N-chains |
| Seed population | **90** designed molecules (8 axes) / 158 with warm-start union / 207 learning source |
| Enumerative rounds | 294 (carbazole) · 582 (dibenzocarbazole) · 858 (anchored re-target) |
| GA rounds | 8 (liu1–4, fc1–fc4b, core-family v3) |
| Best measured double-hit rate | **49 %** (GA, loose dipole band) vs **28 %** (enumeration) vs **16 %** (hard symmetry gate) |
| DFT-verified double hits | **4 / 20** (fc3) and **2 / 15** (fc4b) — the proxies over-predict by ~2× |
| Tests | 22, all RDKit-only, no model weights, no network |

中文说明见下方各节；完整工作流与逐轮台账见 [`docs/workflow.md`](docs/workflow.md)。

---

## 1. Why this is not "just run JANUS"

Four mechanisms discovered the hard way, each of which silently wasted a full 12 h job:

1. **The seed set *is* the search space.** `learn_whitelists()` derives the allowed substituents
   and N-chains from the seed file. A designed substituent that never appears in the learning
   source can never appear in a child. Measured: 172 new designs pass an old filter only
   65 times (`chain-not-in-whitelist`, `sub-not-in-whitelist`); merged into the learning source,
   88/88 pass and the whitelist grows from 33→55 substituents, 14→22 chains.
   → *To widen the space, widen the seeds first, not the fitness.*
2. **The start population is never filtered.** JANUS only sanitises seeds; `custom_filter`
   applies to children. An illegal seed occupies a slot and produces only rejects.
3. **The mutation alphabet is the main source of chemical garbage.** The library default draws
   from ~61 semantic tokens including charged `expl` states and bare S/P. Dropping them is the
   cheapest stability lever that exists (no JANUS source change needed).
4. **A hard symmetry gate is a pure yield tax.** Requiring 3,6-pairwise symmetry cut the
   double-hit rate 28 %→16 %, pushed the mutation pass rate to <0.0002 %, and rejected 25/188
   (13 %) of the literature truths — which are mostly asymmetric single-wing molecules.
   It is now a +2 % soft bonus.

## 2. The four layers

```
L1 constraint   janusfc/filter.py      core registry · site rules · whitelist · hard bans
L2 scoring      janusfc/scorers/       TM HOMO × MACE dipole × SA × novelty  (BYO weights)
                                       or a model-free table re-ranker
L3 search       janusfc/runner.py      GA round;   seed_design/ builds the population
L4 validation   scripts/               ETKDG → GFN2-xTB → Gaussian B3LYP/def2-SVP
```

**The filter decides what is chemistry. The fitness decides what is promising. Only DFT decides
what is true.** Three of the four historical failures were L1 failures, not model-accuracy
failures.

### L1 hard rules (any violation ⇒ molecule rejected)

| Group | Rule |
|---|---|
| Anchor | exactly one phosphonic diacid `P(=O)(OH)₂` **or** one COOH — never mixed, never multi-P, never a bare phosphine |
| Anchor path | skeleton→P must pass through carbon only; intermediates on the N→P path must be C or O |
| Bans | P=C, P#C, P–N, O–O, **O–Cl**, carbonate, phosphonate ester, enamine |
| Core | carbazole (heavy ≤45) or benzofurocarbazole (≤53); sites 3/6, 2/7 only; 1/8 and 4/5 forbidden |
| Whitelist | ring substituents and the N-chain must come from the **learned** set |
| Basic | neutral, ≤10 rings |

### L2 fitness (product form — one zero kills the molecule)

```
fitness = f_homo × f_dip × f_sa × f_sym × f_novelty

f_homo    Gauss(HOMO; target, σ=0.15 eV)      Transformer-M + fine-tuned head
f_dip     1.0 inside [2.5, 3.5] D, else 0.3   MACE dipole, affine-calibrated
f_sa      SA ≤3 → 1, 3–5 linear, ≥5 → 0       RDKit sascorer (RemoveHs!)
f_sym     1.02 if 3,6-symmetric, else 1.0     soft, not a gate
f_novelty Tanimoto >0.85 → linear down to 0.3 Morgan2/2048 vs known set
```

## 3. Quick start

```bash
pip install -r requirements.txt

# 1) constraint layer: no models needed
python tests/test_filter.py
python tests/test_seeds.py
python tests/test_rank.py
python tests/test_alphabet.py

# 2) rebuild the seed population from scratch (~10 s)
cd seed_design
python design_seeds_v4.py && python sanitize_v4.py \
    && python fix_final.py && python anchor_check.py

# 3) re-rank a scored table with new targets (the round that produced 179 hits)
python -m janusfc.rank --input table.csv --homo-target -5.60 --dipole-lo 3.0 \
    --top 16 --png top16.png --ref seeds/learn_source_v4.txt

# 4) run a GA round (needs the surrogate weights, see janusfc/config.py)
python -m janusfc.runner --out-dir out/fc_v4 --generations 15 --generation-size 90
```

`table.csv` needs a `smiles` column plus numeric `HOMO_eV` and `Dipole_D` columns.

## 4. What is measured, honestly

| Round | Route | Space | Double hits |
|---|---|---|---|
| enum r1 | enumeration | 294 | **28 %** |
| fc1 + fc2 | GA, hard symmetry | 68 seeds | 16 % |
| fc3 | GA, symmetry soft | 68 seeds | **40 %** |
| fc4b | GA, loose dipole + chain rule | 50 seeds | **49 %** loose / 37 % strict |
| DCB | enumeration | 582 | **24.4 %** (142) |
| MeOph re-target | enumeration | 858 | **20.9 %** (179) |
| fc3 → DFT | xTB→G16 | 20 | **4** |
| fc4b → DFT | xTB→G16 | 15 | **2** |

Proxy error budget (measured, not assumed):

- HOMO head: MAE **0.048 eV** on 39 literature truths; **bias +0.083 eV (systematically shallow)**
  on the Top-20 candidate batch, degrading to +0.29 eV for single-wing conjugated extensions.
- MACE dipole: MAE **1.1–1.2 D**, outliers ±2–3.8 D ⇒ trustworthy only as "inside/outside the band".
- ⇒ **proxy double-hit ≈ 2× DFT double-hit.** Any claim of "we generated N double hits" must
  state which gate it passed.

## 5. Layout

```
janusfc/
  filter.py            core registry + whitelist + hard bans (the intellectual core)
  alphabet.py          curated SELFIES alphabets (closed `fc` / open `open`)
  symmetry.py          carbazole 3,6-symmetry (soft bonus)
  seeds.py             population loading + the "seeds define the space" invariants
  runner.py            parameterised GA round
  rank.py              ranked CSV + Top-N structure grid
  scorers/
    base.py            fitness mathematics
    rdkit_table.py     model-free re-ranker (SA / symmetry / novelty are always local)
    tm_mace.py         the real stack — requires weights (not distributed)
    tm_engine.py       Transformer-M + MACE plumbing
seed_design/           8-axis seed design: design → sanitize → finalize → anchor check
seeds/                 90 round / 158 union / 207 learning source + legacy 76
scripts/               DFT validation (xTB → Gaussian) pipeline
docs/                  workflow ledger, constraint menu, round report, scheme versions
tests/                 22 RDKit-only assertions
```

## 6. What is **not** here

- **Model weights** (`tm_homo_ft_head.pt`, `samdomain_dipole_ft.model`, `known_mols_fps.joblib`)
  and the Transformer-M checkout — not redistributable. Point `JANUSFC_*` env vars at your own
  (see `janusfc/config.py`); without them only the model-free paths run.
- **The enumeration scripts** (`build_enum_*.py`, `rank_enum_*.py`, `core_lib.py`,
  `fixed_core.py`/`v2`). They were lost when the project scratch tree was cleaned; the logic and
  every number survive in `docs/` (`enum_r1_report`, `dcb_core_extension`, `meoph_anchor_round`).
  Rebuilding them is the first item on the todo list.
- **Result CSVs** of past rounds (same reason). Ranks/topologies are recorded in
  `docs/round_report.md` and `docs/workflow.md` §4.
- Molecule images generated by the rounds, except the five scheme-version figures in `docs/figures/`.

## 7. What the workflow concluded

1. **Enumeration beats GA** for a *closed* space (fixed core + whitelist): cheaper, complete,
   auditable. GA keeps two niche jobs — escaping the grammar (fused-ring extensions were found by
   GA only) and neighbourhood refinement.
2. **Every hard preference is a yield tax**: symmetry 16 %→40 %, strict dipole 37 %→49 %.
3. **Novelty penalties do not prevent chemical absurdity.** The molecules that voided a round
   (O–Cl hypochlorites) had Tanimoto 0.35–0.74 — never triggering the penalty. Only explicit
   hard rules do that job.
4. **The best single knob for HOMO is the 3,6 substituent electronics**; the N-chain type is a
   second, weaker knob (±0.1–0.3 eV); dipole is controlled by symmetry and halogen placement.

## 8. Citation and licence

Code: Apache-2.0 (same as JANUS, from which the runner API is derived). See `LICENSE`.
If you use this, please cite JANUS itself and this repository (`CITATION.cff`).

JANUS: Nigam, Pollice, Tom, Friederich, Willatt, Aspuru-Guzik,
*JANUS: Parallel Tempered Genetic Algorithm Guided by Deep Neural Networks for Inverse Molecular
Design*, Digital Discovery **2**, 1800 (2023).
