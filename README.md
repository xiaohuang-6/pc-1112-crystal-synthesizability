# PC-1112: Audit, Numerical Repairs, and Analytical Selection Criteria for Crystal Phase Synthesizability

Reproducible artifacts for [PC-001112 · Structure-based criteria for the synthesizability of predicted crystal phases](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1112) (`partial result`, no official checking program).

## Key Findings

1. **`fam32` lineage correction:** In `src/solve_orig.cpp`, `PC-1112` executes `cluster()`'s `else` branch (1D detailed-balance birth–death nucleation chain for 40 competing phases), *not* `packing()` (which belongs to `PC-2637`).
2. **Forensic audit & fixed solver (`src/solve_fixed.cpp`):**
   - Full replay of all 4 shards × 256 replicas × 40 candidates (**40,960 phases**): `0` winner mismatches (`lowest`/`fastest`), `max_rel_J = 4.967e-09` (exact `setprecision(9)` rounding).
   - **459 / 40,960 (1.12%)** candidates have $i^* > 800$ (up to $i^* = 5{,}951.75$; up to `116.56` nats rate error when truncated at `n=800`).
   - **507 / 1,024 (49.51%)** original `fastest` winners are barrierless (`419` $i^* < 1$, `88` negative discriminant), saturating every shard at $J_{\max} \approx 0.0161\text{–}0.0173$ (growth-drift time).
   - Fixed linear-space `exp(±v)` overflow (`solve_orig` gives `NaN` at `n=2000, cost=0.7, dg=0.6`, $v_{\text{end}} = -1088.88$; `solve_fixed` gives finite $\ln\tau = 4.47712$, $\ln J_{\text{SS}} = -1.07374$), `:-inf` check, `emin = -inf`, adaptive cutoff $n_{\text{adapt}} = \lceil i^* + 8 w_Z + 16\rceil$, exact steady-state $J_{\text{SS}}$ (`64/1024` winners change), transition-kernel switches (`bd_i`: `19/1024`, `sym`: `14/1024`, `met`: `10/1024`), and `setprecision(17)`.
3. **Finite-barrier inversion bound & approximation-accuracy tests (`submission/proof.md`):**
   - Known/elementary ingredients: textbook Becker–Döring / Zeldovich prefactor ($A_k = D_k\Delta_k^{1/4}/(3\sqrt{\pi})$ from $\text{rate} = \text{attachment rate} \times \text{Zeldovich factor} \times e^{-W^*}$), standard Tolman-type curvature correction $\kappa_k i^{1/3}$, one-line envelope derivatives (including classical `3:2` elasticity at $\kappa = 0$), the known equal-prefactor / infinite-barrier boundary $\Delta E_k/\Delta\mu_0 < 1 - (\gamma_k/\gamma_0)^{3/2}$ of Zeng et al., *Sci. Adv.* **10**, eadj5431 (2024; [arXiv:2309.05800](https://arxiv.org/abs/2309.05800), Eq. S4, Fig. 1b), earlier prefactor work in polymorph selection (Verma & Hodnett, *CrystEngComm* **24**, 3088–3095, 2022, [doi:10.1039/d2ce00212d](https://doi.org/10.1039/d2ce00212d); Hodnett & Verma, *Processes* **7**, 272, 2019, [doi:10.3390/pr7050272](https://doi.org/10.3390/pr7050272) and its refs. 8–11), and the elementary two-inequality persistence window (Theorem 2).
   - **What is new** is strictly limited to: (i) the explicit finite-barrier inversion bound $\Delta E_k^{\text{inv}}$ at $\kappa_k = \kappa_0 = 0$ with its positivity domain condition $B_k > 0$ (verified against direct $\mathcal{I}_k^{\text{CNT}} < \mathcal{I}_0^{\text{CNT}}$ across the counterexample, $B_k \le 0$ boundary cases, and a 2,000-trial sweep), and (ii) the forensic solver audit and numerical repairs for `PC-1112`.
   - **Approximation-accuracy test (not a blind test of synthesizability):** Across 13 synthetic regimes (up to `512` replicas × `40` phases each; main archive `1,024` replicas), the reference ranking is the exact flux $J_{\text{SS}}$ of the *same* synthetic chain from which $\mathcal{I}^{\text{CNT}}$ is derived, evaluated with the *true* $(\gamma, \kappa, D, \Delta\mu)$. High AUROC and top-1 values therefore test how well the continuum approximation recovers $J_{\text{SS}}$ — they do **not** show that realized and unrealized crystals are separated. Relative to $\mathcal{I}^{\text{TO}}$, $\mathcal{I}^{\text{CNT}}$ trails on overall top-1 in **7/13 regimes**, including `gamma0 = 1.45` (`92.58%` vs `93.36%`) and the main archive `archive_uncorrelated` (`79.59%` vs `89.75%`), while leading on barrier-only top-1 (`i* >= 1`) and Spearman $\rho$ in all 13/13 regimes. Relative to $\Delta E_{\text{hull}}$ within this model, $\mathcal{I}^{\text{CNT}}$ achieves higher top-1, Spearman $\rho$, and AUROC in all 13 regimes (e.g., `barrier_dom_ostwald_g2.0`: `E_hull` top-1 **`0.00%`**, AUROC **`0.3942`** vs $\mathcal{I}^{\text{CNT}}$ top-1 **`99.80%`**, AUROC **`0.9999`**; `mobility_dom_g1.2`: $\mathcal{I}^{\text{TO}}$ `51.95%` vs $\mathcal{I}^{\text{CNT}}$ `78.125%`).

## Repository Layout

- `submission/proof.md` — theorems, derivations, audit table, controlled benchmarks, and honest limitations.
- `submission/summary.json` — full verified quantitative results.
- `submission/raw_metrics.json.gz` — complete 40,960-candidate matrix + archive SHA-256 digests + summary.
- `submission/check_output.txt` — verifier output snapshot.
- `src/solve_orig.cpp` — archived baseline solver (verbatim reference).
- `src/solve_fixed.cpp` — patched C++17 solver (`-Wall -Wextra -Werror -fopenmp`).
- `verify.py`, `verify.sh` — pure Python 3.6+ stdlib verifier (34/34 checks, byte-identical across runs).
- `tests/tamper_test.py` — 8-case negative tamper suite.
- `log.md` — chronological work log.

## Reproduction

```sh
# 1. Pure Python stdlib verification (no compilation or third-party packages required)
sh verify.sh

# 2. Tamper test suite (8/8 caught)
PYTHONDONTWRITEBYTECODE=1 python3 tests/tamper_test.py

# 3. Rebuild and re-run patched C++17 solver
g++ -O3 -std=c++17 -Wall -Wextra -Werror -fopenmp src/solve_fixed.cpp -o /tmp/solve_fixed
OMP_NUM_THREADS=8 /tmp/solve_fixed --suite /tmp/pc1112_out
```

## License

Apache-2.0 for code; CC BY 4.0 for text and data (see `LICENSE`).
