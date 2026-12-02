# Constrained JANUS for SAM molecular design

**A fixed-core, chemistry-constrained genetic-algorithm skeleton for designing self-assembled
monolayer (SAM) molecules — code only, bring your own seeds and model weights.**

The search engine is [JANUS](https://github.com/aspuru-guzik-group/janus) (parallel-tempered GA
guided by a deep-network classifier, Aspuru-Guzik group). This repository is everything *around*
it that turned it into a usable design tool: a hard chemical filter that defines the legal
molecular space, a whitelist that is **learned from the seed set you supply**, a curated SELFIES
alphabet, a parameterised round runner, a model-free re-ranker, and the DFT validation gate.

No data is shipped: no seeds, no result tables, no figures, no model weights. Pass files in; the
package has no data directory of its own.

```
L1 constraint   janusfc/filter.py      core registry · site rules · learned whitelist · hard bans
L2 scoring      janusfc/scorers/       TM HOMO × MACE dipole × SA × novelty  (BYO weights)
                                       or a model-free re-ranker of an existing table
L3 search       janusfc/runner.py      GA round
L4 validation   scripts/               ETKDG → GFN2-xTB → Gaussian B3LYP/def2-SVP
```

**The filter decides what is chemistry. The fitness decides what is promising. Only DFT decides
what is true.** Three of the four historical failures were L1 failures, not model-accuracy
failures.

## 1. The four mechanisms that matter

Each of these silently cost a full 12 h job before it was understood.

1. **The seed set *is* the search space.** `learn_whitelists()` derives the allowed substituents
   and N-chains from the seed file it is given. A substituent that never appears in the learning
   source can never appear in a child (measured: 172 new designs passed an old filter only 65
   times, all rejections being `chain-not-in-whitelist` / `sub-not-in-whitelist`).
   → *To widen the space, widen the seeds first, not the fitness.*
2. **The start population is never filtered.** JANUS only sanitises seeds; `custom_filter`
   applies to children. An illegal seed occupies a slot and produces only rejects — filter your
   seeds yourself (`--no-filter-seeds` exists to turn this off deliberately).
3. **The start population is silently truncated** to `generation_size` after a fitness sort
   (`janus.py`). Keep `generation_size >= len(population)`; the runner warns if you don't.
4. **The mutation alphabet is the main source of chemical garbage.** The library default draws
   from ~61 semantic tokens, including charged `expl` states that generated O–Cl hypochlorites
   and P=C phosphaalkenes. Narrowing the alphabet is the only stability lever that needs no
   JANUS source change (`janusfc/alphabet.py`, 33 tokens).

## 2. The constraint layer (L1)

Any violation ⇒ the molecule never enters the population.

| Group | Rule |
|---|---|
| Anchor | exactly one phosphonic diacid `P(=O)(OH)₂` **or** one COOH — never mixed, never multi-P, never a bare phosphine |
| Anchor path | skeleton→P passes through carbon only; intermediates on the N→P path are C or O |
| Bans | P=C, P#C, P–N, O–O, O–Cl, carbonate, phosphonate ester, enamine |
| Core | carbazole (heavy ≤45) or benzofurocarbazole (≤53); sites 3/6 and 2/7 only; 1/8 and 4/5 forbidden |
| Whitelist | ring substituents and the N-chain must come from the **learned** set |
| Basic | neutral, ≤10 rings |

Symmetry is *not* here. Requiring 3,6-pairwise symmetry cut the double-hit rate from 28 % to 16 %
and rejected 25/188 (13 %) of the literature truths (which are mostly asymmetric single-wing
molecules), so it lives in the fitness as a +2 % soft bonus (`janusfc/symmetry.py`).

## 3. The fitness (L2)

Product form — deliberate, because a candidate must be acceptable on every axis, and because a
single broken factor silently zeroes a run (that is exactly what a hydrogen-inclusive SA score
once did):

```
fitness = f_homo × f_dip × f_sa × f_sym × f_novelty

f_homo    Gauss(HOMO; target, σ=0.15 eV)      Transformer-M + fine-tuned head
f_dip     1.0 inside [2.5, 3.5] D, else 0.3   MACE dipole, affine-calibrated
f_sa      SA ≤3 → 1, 3–5 linear, ≥5 → 0       RDKit sascorer (RemoveHs!)
f_sym     1.02 if 3,6-symmetric, else 1.0     soft, not a gate
f_novelty Tanimoto >0.85 → linear down to 0.3 Morgan2/2048 vs a reference set
```

Only `f_homo` and `f_dip` need models. `janusfc/scorers/rdkit_table.py` scores a table that
already carries HOMO/dipole values, which is how a finished round gets re-targeted in minutes.

## 4. Quick start

```bash
pip install -r requirements.txt

# no models, no data needed
python tests/test_filter.py
python tests/test_seeds.py
python tests/test_alphabet.py
python tests/test_rank.py
python examples/smoke.py

# rank a table you already have (needs: smiles, HOMO_eV, Dipole_D columns)
python -m janusfc.rank --input table.csv --homo-target -5.60 --dipole-lo 3.0 \
    --top 16 --png top16.png --ref my_known_molecules.txt

# run a GA round (needs the surrogate weights, see janusfc/config.py)
python -m janusfc.runner --learn-source my_seeds.txt --out-dir out/round1 \
    --generations 15 --generation-size 90
```

`--learn-source` is the file whose substituents and chains become the whitelist; by default it is
also the start population. Add `--extra-learn-source enum.txt` to let an enumeration pool widen the
whitelist without joining the population.

## 5. Layout

```
janusfc/
  filter.py        core registry + learned whitelist + hard bans  (the intellectual core)
  alphabet.py      one curated SELFIES alphabet
  symmetry.py      carbazole 3,6-symmetry (soft bonus)
  seeds.py         population loading + the invariants above
  runner.py        parameterised GA round
  rank.py          ranked CSV + Top-N structure grid
  scorers/
    base.py        fitness mathematics
    rdkit_table.py model-free re-ranker (SA / symmetry / novelty always run locally)
    tm_mace.py     the real stack — requires weights (not distributed)
    tm_engine.py   Transformer-M + MACE plumbing
scripts/           DFT validation gate (xTB → Gaussian) + its README
tests/             21 RDKit-only assertions, self-contained
examples/smoke.py  filter → rank → PNG, inline molecules
docs/workflow.md   the design ledger: 13 rounds, 7 conclusions, 13 pits
```

## 6. What was measured (original project, data not shipped)

| Round | Route | Space | Double hits |
|---|---|---|---|
| enumeration r1 | exhaustive | 294 | **28 %** |
| fc1 + fc2 | GA, hard symmetry | 68 seeds | 16 % |
| fc3 | GA, symmetry soft | 68 seeds | **40 %** |
| fc4b | GA, loose dipole + chain rule | 50 seeds | **49 %** loose / 37 % strict |
| DCB core | exhaustive | 582 | **24.4 %** |
| anchored re-target | exhaustive | 858 | **20.9 %** |
| fc3 → DFT | xTB→G16 | 20 | **4** |
| fc4b → DFT | xTB→G16 | 15 | **2** |

Proxy error budget:

- HOMO head: MAE **0.048 eV** on 39 literature truths; **bias +0.083 eV (systematically shallow)**
  on the candidate batch, degrading to +0.29 eV for single-wing conjugated extensions.
- MACE dipole: MAE **1.1–1.2 D**, outliers ±2–3.8 D ⇒ trustworthy only as "inside/outside the band".
- ⇒ **proxy double-hit ≈ 2× DFT double-hit.** Any claim of "we generated N double hits" must state
  which gate it passed.

Conclusions that survived: enumeration beats GA for a closed space (GA keeps two niche jobs —
escaping the grammar, and neighbourhood refinement); every hard preference is a yield tax;
novelty penalties do not prevent chemical absurdity (the molecules that voided a round had
Tanimoto 0.35–0.74 and never triggered the penalty); the 3,6 substituent electronics is the
primary HOMO knob, the N-chain a ±0.1–0.3 eV secondary knob.

## 7. Citation and licence

Code: Apache-2.0 (same as JANUS, from which the runner API is derived). See `LICENSE`.
If you use this, cite JANUS itself and this repository (`CITATION.cff`).

JANUS: Nigam, Pollice, Tom, Friederich, Willatt, Aspuru-Guzik, *JANUS: Parallel Tempered Genetic
Algorithm Guided by Deep Neural Networks for Inverse Molecular Design*, Digital Discovery **2**,
1800 (2023).
