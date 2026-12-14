# VDP-ZKP-DS — reproducibility kit

Reproduces the computed results of the manuscript. `./run_all.sh` runs everything (~15 min, one core, Python 3.10+,
`pip install -r requirements.txt`). Outputs go to `results/` (CSV/JSON) and `figures/`.

| Script | Reproduces | Status vs. manuscript |
|---|---|---|
| `sampler.py` | bit-exact integer emulation of the in-circuit Laplace sampler (library) | supplied by authors |
| `certify.py` | Tables 7, 8 (exact output law, δ, TV, KS, κ_bulk; k = 24, 25) | **identical** to supplied CSVs (rtol 1e-12) |
| `fidelity_utility.py` | χ² fidelity, black-box audit, utility (Table on MAE) | **identical** to supplied CSVs |
| `attack_suite.py` | Table 5 attack suite (constraint-level emulation) | see note 1 |
| `analysis.py` | Table 6 (Remez), Table 12 (trust recurrence), gas model | **identical** to the manuscript |
| `r1cs.py`, `vdp_circuit.py` | explicit R1CS builder and the query relation | rewritten, see note 2 |
| `test_sampler_gadget.py` | gadget vs. bit-exact emulation | 386/386 identical, extremes included |
| `tamper.py` | tamper tests on the R1CS, 100 instances | all effective attacks rejected, see note 3 |
| `counts.py` | Tables 9, 10, scaling with degree and grid size | see note 2 |
| `make_result_figs.py`, `make_figs.py`, `diagrams.py` | Figs 1, 4, 5, 6, 7, 8, 9, 10 | Figs 2, 3 are not regenerated |

## Notes (differences from the manuscript)

1. **Attack suite randomness.** The supplied `attack_suite.py` drew keys from unseeded `secrets`, so its output changed from
   run to run (a repeat run gave omit-noise 119/119 effective and an observer error of 160.4, against 120/120 and 159.8 in
   the manuscript). It now uses a fixed seed and is deterministic; the seeded run gives omit-noise 119/119 and an observer
   error of 132.6 (expected 150 for b = 100). The manuscript's 120/120 and 159.8 therefore cannot be regenerated exactly;
   one of 120 draws has η = 0, which is why "omit noise" has 119 effective trials.
2. **R1CS builder.** `r1cs.py`, `vdp_circuit.py`, `tamper.py`, `counts.py` were not among the supplied files and were
   re-implemented from the paper's description. They reproduce Table 9 exactly for: Pedersen opening 1,290; Poseidon
   241/262/214; hash decomposition 254; grid value and sign 1; range reduction 71 (= 3k − 1); Horner evaluation 447 (64 per
   degree); the k-scaling (−24, +18); and the per-record baseline costs 255 / 469 / 1,135. **Two places differ:**
   * *Sign clamp and scale:* the paper gives 236; the specification does not say how b = Δf/ε is derived in-circuit or how
     the quotients are range-checked. This reconstruction checks every floor-division remainder and quotient and derives b
     with a remainder check, giving **384**. Total **3,164** instead of 3,016; linear constraints 47 instead of 33.
   * *Poseidon:* a build that folds the constant capacity-lane S-box gives 240/261/213. To match the paper's 241/262/214,
     one explicit output-binding constraint per hash is emitted (`POSEIDON_EXTRA` in `vdp_circuit.py`). The source of the
     paper's extra constraint could not be identified.
   The break-even results do not depend on this: Q* = 4.45–4.47 (hash chain) and 2.42–2.43 (Merkle) with either total, and the
   thresholds N ≥ 6 and N ≥ 3 are unchanged. Poseidon round constants are placeholders, as in the paper.
3. **Tamper counts.** With fixed seeds the effective instances for "omit noise" and "ten-times smaller scale" are 64 each
   (manuscript: 57). They depend on how many random instances have non-zero honest noise; every effective instance is
   rejected, as in the manuscript. Honest witnesses satisfy all constraints in 100/100 instances.
4. The R1CS tools are a counting and testing harness. They produce no Groth16 setup or proof.
