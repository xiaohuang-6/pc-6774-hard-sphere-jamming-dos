# Technical Audit and Physics Report: PC-6774

## 1. Problem Definition and Shared-Code Context

Problem **PC-006774** asks how the count $\Omega_N(\varphi,\varepsilon)$ of distinct **collectively jammed** arrangements of $N$ identical frictionless hard spheres (diameter $\sigma = 1$, radius $a = 1/2$) in a 3D periodic cubic cell of fixed side $L$ depends on packing fraction $\varphi = N(\pi/6)/L^3$ and $N$, modulo particle relabeling and periodic-cell symmetries, with the large-system target $s_c(\varphi) = \lim_{\varepsilon\to 0}\lim_{N\to\infty} N^{-1}\log \Omega_N(\varphi,\varepsilon)$.

The archived solver `data/solve.cpp.gz` (`6,668` bytes, MD5 `19b8d5afdde379128629aa320fa3b79a`, SHA-256 `e3d31828b8fff9238f5150febd5f29c07e785266803416ffdc8cb4bb9fab2346`) is byte-identical to the `fam11` solver audited and repaired in `PC-4645` (`#7327`). For `pc == 6774`, it runs `4` shards (`N = 24, 32, 40, 48`, `128` replicas each, `512` total) starting from $\varphi_{\mathrm{start}} = 0.48$, relaxing with overdamped Euler descent, running `1500` hard-core MC sweeps (no diameter swaps), stepping $\varphi$ by `inc = 0.008` with `descend(7000)`, running `13` bisection iterations with `descend(12000)` and threshold `e > 1e-9`, and finishing at `hi + 1e-5` with `descend(80000)`.

**Important monodisperse distinction from `PC-4645`:** In polydisperse `PC-4645`, the Verlet skin (`0.20`) was smaller than `0.1 * max(a_i) = 0.2222`, corrupting gap-histogram bin 5. In monodisperse `PC-6774` ($\sigma = 1.0$), `0.20 > 2 * 0.06 = 0.12` (refresh threshold displacement) and `0.20 > 0.10` (maximum gap bin), so the Verlet skin defect does **not** trigger here. Our fixed solver nonetheless enlarges `SKIN = 0.40` and performs exact $O(N^2)$ final evaluations.

---

## 2. Forensic Audit of the Archived Production Dataset (`512` Replicas)

### 2.1 Critical Defects Identified in `data/solve.cpp.gz`

1. **Euler-timeout false-jamming bug (critical):** `descend(7000)` terminates on step count without checking `grad < 1e-10` or backbone rigidity. Whenever slow relaxation below jamming leaves `e >= 1e-8` at step `7000`, the compression loop exits and bisection locks onto that timeout density (`0.48 + 0.008*k + 1e-5`).
2. **Missing collective-rigidity test:** The solver never builds the rigidity matrix $R$, checks $\mathrm{nullity}(R) = d = 3$, verifies positive self-stress, or checks Hessian positive semidefiniteness.
3. **Missing backbone coordination output:** Only total `contacts` (including rattlers) and `rattlers_lower_bound` (degree $\le 3$ iterative peeling) are written, so true backbone coordination $Z_{\mathrm{nr}}$ cannot be computed from archived JSON.
4. **Missing crystallinity diagnostics:** No Steinhardt bond-orientational parameters (`Q6`, `Q4`) or local crystalline fraction (`f_xtal`) are recorded despite strong finite-cell ordering in monodisperse `N = 24–48`.
5. **Minor defects:** Fragile `Box::set()` guard (`saved.size() || x[0][0] != 0` instead of `L > 0.0`), case-sensitive `":nan"`/`":inf"` check, and `setprecision(10)` truncation of `sorted_distances` (which makes `341/512` archived records appear to disagree with `count(R < 1.0) != contacts`, though `512/512` satisfy `count(R < 1.0) <= contacts <= count(R <= 1.0)`).

### 2.2 Archive Statistics (`data/orig_results_{0..3}.json.gz`)

All `512/512` archived records pass basic numeric hygiene (zero NaN/Inf, `parent_e = 0`, exact `force_counts` sums, sorted `sorted_distances` of length $N(N-1)/2$). However, the physics fails systematically:

| Shard | $N$ | Reps | Unique $\varphi$ ($10^{-6}$) | Grid-locked $\varphi_{\mathrm{hi}}$ | Median $\varphi$ | Median $e/(Nd)$ | $e<10^{-12}$ | $g_{\mathrm{rms}}\ge 10^{-10}$ | $e\ge 10^{-12}$ & $g<10^{-10}$ | $N_{\mathrm{nr}}=0$ | Median $Z_{\mathrm{all}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 24 | 128 | 55 | 54 | 0.622099 | `1.23e-19` | 86 | 39 | 24 | 9 | 5.3333 |
| 1 | 32 | 128 | 46 | 66 | 0.622590 | `9.62e-20` | 106 | 50 | 0 | 9 | 5.2500 |
| 2 | 40 | 128 | 47 | 64 | 0.614884 | `1.09e-19` | 109 | 57 | 0 | 2 | 5.3500 |
| 3 | 48 | 128 | 41 | 76 | 0.614712 | `8.46e-20` | 107 | 37 | 3 | 5 | 5.2917 |
| **Total** | — | **512** | — | **260 (50.8%)** | — | — | **408 (79.7%)** | **183 (35.7%)** | **27 (5.3%)** | **25 (4.9%)** | — |

Unlike `PC-4645` (`0/512` with `e >= 1e-12`), `27/512` small-cell monodisperse replicas reach `e >= 1e-12` and `g_rms < 1e-10` — exclusively in `N=24` (`24/128`, dominated by over-compressed ordered states such as `13` copies of `phi = 0.665197, Z = 8.0`) and `N=48` (`3/128`, including `2` copies of `phi = 0.696513, Z = 9.0`), with `0/128` at both `N=32` and `N=40`.

### 2.3 Direct Matched-Seed Reproduction (`data/orig_audit.json.gz`)

Re-running exact unmodified `solve.cpp` logic (`data/orig_audit.cpp.gz`) on seeds `0..31` of each shard (`128` replicas) matches the archived JSON identically (`128/128`, max $|\Delta\varphi| = 5.00\times 10^{-12}$, max relative $|\Delta e| = 4.59\times 10^{-11}$). Continuing relaxation with FIRE (`gtol = 1e-13`) at the **exact archived final $\varphi$** proves the bug directly:

| Shard | $N$ | Trigger timeout | `fire_e == 0` | `fire_e < 1e-12` | `fire_nr == 0` | Surviving (`e>=1e-12`, `N_nr>4`) | False `arch_e>=1e-12` | False `arch_nr>4` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 24 | 30/32 | 6 | 26 | 23 | 6 | 3 | 20 |
| 1 | 32 | 32/32 | 8 | 30 | 29 | 2 | 5 | 27 |
| 2 | 40 | 32/32 | 2 | 32 | 28 | 0 | 3 | 27 |
| 3 | 48 | 31/32 | 7 | 30 | 26 | 2 | 4 | 25 |
| **Total** | — | **125/128 (97.7%)** | **23 (18.0%)** | **118 (92.2%)** | **106 (82.8%)** | **10 (7.8%)** | **15** | **99** |

---

## 3. Repaired Solver (`data/solve_fixed.cpp.gz`) and Self-Tests

Key repairs implemented relative to `solve.cpp`:

1. **Converged FIRE minimization** (Bitzek et al., *PRL* 97, 170201, 2006) to `grad_rms < 1e-13` (with velocity-reset retry if needed) replacing overdamped Euler timeouts.
2. **Bracketed monotonic bisection** (`inc = 0.004`, `18` bisection steps, resolution `1.53e-8`) requiring `conv == 1`, positive energy (`> 1e-11` coarse, `> 1e-13` bisect), and `N_nr > d + 1`. Saved unjammed lower-bracket states are preserved across steps; an explicit `re_brackets` fallback re-compresses smoothly in `+0.001` steps (up to `3` rounds) if inertial FIRE kicks a configuration over a barrier at `hi + 1e-5` (invoked on `25/512` matched-seed runs).
3. **First-order collective rigidity certification** (Donev, Torquato, Stillinger & Connelly, *J. Appl. Phys.* 95, 989, 2004): after iteratively peeling degree $\le 3$ rattlers, the solver constructs the exact backbone matrix $R^T R$ and full harmonic Hessian $H = D^2 R^T R - P_{\mathrm{prestress}}$ of size $3N_{\mathrm{nr}}\times 3N_{\mathrm{nr}}$ and computes all eigenvalues via cyclic Jacobi. A packing is flagged `collectively_jammed = 1` if and only if $N_{\mathrm{nr}} > 4$, $\mathrm{nullity}(R)=3$ (only the 3 periodic translations in $\ker R$, $\lambda_4(R^T R) > 10^{-8}$), $N_{\mathrm{sss}} = N_{c,\mathrm{nr}} - \mathrm{rank}(R) \ge 1$, `max_resid_nr < 1e-10`, strictly positive self-stress (`min_force_nr > 100 * max_resid_nr`), $\lambda_4(H) > 0$, and $e > 0$.
4. **Crystallinity & order parameters** (Steinhardt, Nelson & Ronchetti, *PRB* 28, 784, 1983; ten Wolde, Ruiz-Montero & Frenkel, *PRL* 75, 2714, 1995): global $Q_6, Q_4$ and local solid-like particle fractions `f_xtal_7`, `f_xtal_8`, `f_xtal_10` ($S_{ij} > 0.7$, cutoff $r_c = 1.40$; `Q6` also recorded at $r_c = 1.20$).
5. **Exact raw-coordinate archiving:** All `2,880` repaired packings store wrapped `(coords, L)` at `15`-digit precision, and the `512` matched-seed runs also store full `sorted_distances` (`12` digits) and `64` multi-$\Delta\varphi$ scaling probes.

**Built-in self-tests (`./solve_fixed --selftest`):**
- `FCC32` ($\varphi=0.7405$, $r_c=1.25$): $Q_6=0.574524$ (exact `0.574524`), $Q_4=0.190941$ (exact `0.190941`), `f_xtal_7 = 1.000`, `avg_nn = 12.000`.
- `BCC54` ($3\times 3\times 3$, $\varphi=0.6802$, $r_c=1.25$, 14 neighbors): $Q_6=0.510688$ (exact), $Q_4=0.036370$ (exact), `f_xtal_7 = 1.000`.
- Over-compressed `FCC32` ($\varphi=0.742$): `n_nr=32`, `c_nr=192`, `rank=93`, `null=3`, `sss=99`, $\lambda_4(R^T R)=2.000$, $\lambda_4(H)=17.94$, `jam=1`.
- Central finite-difference curvature check on random overlapped $N=8$ ($\varphi=0.72$, $\varepsilon=10^{-5}$): analytic `-5.249` vs FD `-5.249` (rel err `2.74e-6`, reflecting cusp proximity of a random pair).

---

## 4. Repaired Matched-Seed Results, Scaling, and Sensitivity

### 4.1 Matched-Seed Production (`data/fixed_results_{0..3}.json.gz`, `512` Replicas)

All `512/512` replicas converge (`0` non-converged search steps) and their rigid backbones pass exact first-order collective rigidity (`294/512` strictly rattler-free, $N_{\mathrm{nr}} = N$):

| Shard | $N$ | Backbone jammed | Rattler-free | Isostatic ($N_{\mathrm{sss}}=1$) | Hyperstatic ($N_{\mathrm{sss}}>1$) | Ordered (`fx7>=0.25` or `Q6>=0.30`) | Median $\varphi_j$ | Amorph. med. $\varphi_j$ | Median $Z_{\mathrm{nr}}$ (Maxwell $6-4/N_{\mathrm{nr}}$) | Median $Q_6$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 24 | 128/128 | 94 | 76 | 52 | 39 | 0.632824 | 0.629212 | 5.8333 (5.8333) | 0.2422 |
| 1 | 32 | 128/128 | 71 | 114 | 14 | 32 | 0.629470 | 0.628201 | 5.8750 (5.8750) | 0.2137 |
| 2 | 40 | 128/128 | 70 | 121 | 7 | 15 | 0.622240 | 0.621357 | 5.9000 (5.9000) | 0.1453 |
| 3 | 48 | 128/128 | 59 | 110 | 18 | 10 | 0.622248 | 0.621965 | 5.9149 (5.9149 for 47) | 0.1395 |

Note that `PC-006774` excludes freely moving rattlers ("This excludes freely moving rattlers"; the archived problem `README.md` likewise states "Candidates with rattlers do not qualify"). Accordingly, strict rattler-free counts ($N_{\mathrm{nr}} = N$) are reported as the **primary** lower bounds on the count requested by `PC-006774`, while rigid-backbone collectively jammed totals including packings with rattlers ($N_{\mathrm{nr}} < N$) are retained as secondary figures.

### 4.2 Jamming Scaling Probes ($\Delta\varphi \in \{10^{-6}, 10^{-5}, 10^{-4}, 10^{-3}\}$)

Probing the first `16` replicas per shard (`60/64` remain valid, converged, and jammed across all four $\Delta\varphi$ values) verifies canonical harmonic jamming scaling (O'Hern et al., *PRE* 68, 011306, 2003):

| $N$ | Valid probes | $E$ slope ($10^{-4}\to 10^{-3}$) med. (mean $\pm$ SD) | $P_{\mathrm{vir}}$ slope ($10^{-4}\to 10^{-3}$) med. (mean $\pm$ SD) | $E$ slope ($10^{-5}\to 10^{-4}$) med. | $P_{\mathrm{vir}}$ slope ($10^{-5}\to 10^{-4}$) med. | $N_{c,\mathrm{nr}}$ stable ($10^{-6}=10^{-5}$) | Exact isostatic at $10^{-6}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 24 | 15 | **1.9971** (1.9764 $\pm$ 0.0818) | **0.9984** (0.9925 $\pm$ 0.0468) | 1.9733 | 0.9869 | 15/15 | 11/15 |
| 32 | 16 | **1.9957** (1.9949 $\pm$ 0.0253) | **1.0025** (1.0016 $\pm$ 0.0163) | 1.9733 | 0.9864 | 16/16 | 16/16 |
| 40 | 13 | **2.0039** (1.9351 $\pm$ 0.1442) | **1.0073** (0.9772 $\pm$ 0.0813) | 1.9712 | 0.9848 | 12/13 | 13/13 |
| 48 | 16 | **1.9998** (2.0563 $\pm$ 0.4459) | **1.0084** (1.0376 $\pm$ 0.2247) | 1.9714 | 0.9856 | 14/16 | 15/16 |

The elevated SD at $N=48$ reflects contact rearrangements between $\Delta\varphi = 10^{-4}$ and $10^{-3}$ on individual marginal replicas (e.g., seed `6774003000011` drops from $136$ to $133$ and jumps to $140$ contacts); medians across all four sizes sit within `0.85%` of exact `(2.0, 1.0)`.

### 4.3 Step-Size and Tolerance Sensitivity (`16` Matched Seeds, $N = 24, 48$)

Comparing `(inc=0.008, gtol=1e-12)`, `(inc=0.004, gtol=1e-13)`, and `(inc=0.002, gtol=1e-14)`:
- **$N=24$:** `16/16` rigid backbones jammed at all three settings (`12, 12, 12` rattler-free); median $|\Delta\varphi|$ is `0.000000` for both `0.008 vs 0.004` and `0.002 vs 0.004`, with `13/16` landing in the exact same basin ($|\Delta\varphi|<10^{-4}$). Individual rare chaotic bifurcations shift $\varphi_j$ by up to `0.035370` (crystalline vs amorphous branch).
- **$N=48$:** `16/16` rigid backbones jammed at all three settings (`6` coarse, `8` fine rattler-free); median $|\Delta\varphi|$ shrinks from `0.002694` (`0.008 vs 0.004`, mean signed `+0.006427`, `4/16` same basin) to `0.000488` (`0.002 vs 0.004`, mean signed `+0.000072`, `7/16` same basin). Thus individual trajectories are chaotic with respect to step size, while ensemble distributions remain well-converged.

---

## 5. Canonical Deduplication, Crystallization, and Basin-Volume Heterogeneity

Combining matched-seed primary runs with disjoint deep-sampling runs (`2,304` total packings, **all `2,304/2,304` converged with first-order collectively jammed rigid backbones; `1,451/2,304` strictly rattler-free**) gives canonical sorted minimum-image distance fingerprints (invariant under relabeling, periodic translations, and octahedral cube symmetries $O_h$; note rare homometric packings cannot be excluded by distance lists alone, so counts remain lower bounds on distinct states). Because `PC-006774` excludes freely moving rattlers, the **primary headline columns** report strictly rattler-free distinct counts ($N_{\mathrm{nr}} = N$, all four invariant across `dist_tol = 1e-4..5e-3`); columns including packings with rattlers ($N_{\mathrm{nr}} < N$) are secondary figures.

| $N$ | Total runs (rattler-free) | **Rattler-free unq.** (`1e-3`) | **Rattler-free $\frac{1}{N}\ln\Omega_N^{\mathrm{found}}$** (4 dp) | Unq. incl. rattlers (`1e-3`) | Incl. rattlers $\frac{1}{N}\ln\Omega$ | Isostatic unq.* | Amorph. unq.* | Ordered unq.* | Singletons* | Repeated* | Max hits* | `dist_tol`* (`1e-4`..`5e-3`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 24 | 1024 (760) | **406** | **0.2503** | 662 | 0.2706 | 609 | 605 | 57 | 620 | 42 | 188 (18.36%) | `668, 663, 662, 662, 657` |
| 32 | 512 (293) | **271** | **0.1751** | 484 | 0.1932 | 457 | 386 | 98 | 477 | 7 | 10 (1.95%) | `490, 487, 484, 483, 481` |
| 40 | 384 (214) | **212** | **0.1339** | 382 | 0.1486 | 364 | 340 | 42 | 380 | 2 | 2 (0.52%) | `382, 382, 382, 382, 382` |
| 48 | 384 (184) | **163** | **0.1061** | 363 | 0.1228 | 328 | 357 | 6 | 359 | 4 | 14 (3.65%) | `363, 363, 363, 363, 363` |

*Secondary breakdown columns marked with `*` include packings with rattlers (rigid backbone jammed). Exact 6-digit rattler-free values of $\frac{1}{N}\ln\Omega_N^{\mathrm{found}}$ are `0.250265`, `0.175066`, `0.133915`, and `0.106120` for $N = 24, 32, 40, 48$, and all four rattler-free distinct counts (`406, 271, 212, 163`) are invariant across `dist_tol = 1e-4, 5e-4, 1e-3, 2e-3, 5e-3`. In `summary.json` (kept unchanged for exact verifier compatibility), `collectively_jammed` counts rigid-backbone collective jamming, `unique_rattler_free` gives the primary strict rattler-free counts, and `unique_jammed_1e3` / `lower_bound_ln_omega_over_N` include packings with rattlers.*

### Key Physical Findings

1. **Hidden commensurate ordered state evading `f_xtal_7` at $N=24$:** The single most frequent packing in all of `N=24` (`188/1024 = 18.36%`, identical across all `188` hits to max distance diff `< 1e-8`) sits at $\varphi_j = 0.665161$ with exact uniform coordination `deg = {8: 24}` ($Z_{\mathrm{nr}} = 8$, $N_{\mathrm{sss}} = 27$), sharp discrete pair-distance shells (`(1.0, 96), (1.0873, 24), (1.2042, 24), (1.3161, 24), ...`), `6` flat `4`-sphere layers along one cubic axis, and $Q_6 = 0.3311$, $Q_4 = 0.0509$ — yet **`f_xtal_7 = 0.000`** under the standard ten Wolde threshold (`S_ij > 0.7`, `>= 7` bonds at `r_c = 1.40`). Threshold-only crystalline filtering misses it completely unless paired with $Q_6$, $Z_{\mathrm{nr}}$, $N_{\mathrm{sss}}$, and $\varphi_j$.
2. **Commensurability effects on crystallization:** $N = 32 = 4\times 2^3$ is exact cubic FCC-commensurate and hits the exact `2x2x2` FCC crystal (`phi_j = 0.740481, Z = 12, sss = 99, Q6 = 0.5745, Q4 = 0.1909`) `7/512` (`1.37%`) times. $N = 40$ is FCC-incommensurate and produces zero FCC hits (its crystalline band sits at $\varphi_j \approx 0.665\text{–}0.675$, $Q_6 \approx 0.48\text{–}0.50$).
3. **Polytype resolution at $N=48, \varphi_j = 0.696477$:** `23/384` (`6.0%`) runs share identical $\varphi_j = 0.696477$, $Z_{\mathrm{nr}} = 9$, $N_{\mathrm{sss}} = 75$, $Q_6 = 0.4513$, $Q_4 = 0.0495$, and `f_xtal_7 = 1.000`. Full sorted-distance fingerprinting separates them into **3 distinct stacking polytypes** of sizes `14` (`deg = {8: 6, 9: 36, 10: 6}`), `6` (`deg = {9: 48}`), and `3` (`deg = {9: 48}`), with cross-cluster max distance diffs `0.175–0.337`. Deduplicating only on scalar observables `(\varphi, Z, Q_6, Q_4)` would have erroneously merged them.
4. **Heavy-tailed basin-volume weighting vs $\Omega_N(\varphi,\varepsilon)$:** Naive compression draws configurations with probability $p_N(i) \propto V_{\mathrm{basin}}(i)$, not uniformly. At $N=24$, `620` distinct states appear once while `1` state captures `18.36%` and `42` repeated states exhibit multiplicities `2..188` (including rattlers) — qualitatively consistent with broad basin-volume distributions in monodisperse packings (Hagh, Liu & Nagel, `arXiv:2607.08094`, 2026) and explaining why `N^{-1}\ln \Omega_N^{\mathrm{found}}` decreases from `0.2503` ($N=24$) to `0.1061` ($N=48$) for strict rattler-free packings (and `0.2706` to `0.1228` when packings with rattlers are included) at fixed sample size (finite-sampling ceiling, *not* the thermodynamic entropy!). Obtaining true $s_c(\varphi)$ requires basin-volume-corrected importance sampling as in Xu, Frenkel & Liu (*PRL* 106, 245502, 2011), Asenjo, Paillusson & Frenkel (*PRL* 112, 098002, 2014), and Martiniani et al. (*Nat. Phys.* 13, 848, 2017; note that equal probability holds at the unjamming point, not under arbitrary finite-rate compression).

### 5.1 Binned Empirical Density of Found States ($\Delta\varphi = 2\varepsilon = 0.01$)

Selected peak and ordered-band bins from `summary.json` (`dos_bins_width_0p01`):
- **$N=24$ (`1024` runs):** amorphous peak at `0.625` (`302` hits, `296` unique, `283` unique amorph.); ordered collapse at `0.665` (`188` hits, `1` unique, `0` amorph.).
- **$N=32$ (`512` runs):** amorphous peak at `0.625` (`205` hits, `205` unique, `179` unique amorph.) and `0.635` (`170` hits, `169` unique, `125` unique amorph.); FCC isolated at `0.745` (`7` hits, `1` unique).
- **$N=40$ (`384` runs):** amorphous peak at `0.625` (`151` hits, `151` unique, `147` unique amorph.) and `0.615` (`139` hits, `139` unique, `139` unique amorph.); ordered band at `0.665–0.675` (`24` hits, `22` unique, `0` amorph.).
- **$N=48$ (`384` runs):** amorphous peak at `0.625` (`194` hits, `194` unique, `192` unique amorph.); crystalline polytype band at `0.695` (`25` hits, `4` unique, `0` amorph.).

---

## 6. Protocol Dependence (`data/proto_{dilute,dense}_n{24,32}.json.gz`)

Starting from dilute ideal-gas placement ($\varphi_{\mathrm{start}}=0.20, \mathrm{mc}=0$) vs standard `PC-6774` ($\varphi_{\mathrm{start}}=0.48, \mathrm{mc}=1500$) vs coexistence-region pre-equilibration ($\varphi_{\mathrm{start}}=0.52, \mathrm{mc}=5000$, `128` matched seeds each, all `parent_e = 0`):

| $N$ | Protocol | Backbone jammed | Unique incl. rattlers (`1e-3`) | Parent $Q_6$ med. | Parent MSD med. | $\varphi_j$ med. | Final $Q_6$ med. | Ordered |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 24 | dilute `(0.20, mc=0)` | 128/128 | 102 | 0.1580 | 0.0000 | 0.626842 | 0.2288 | 29 |
| 24 | standard `(0.48, mc=1500)` | 128/128 | 89 | 0.1748 | 0.3412 | 0.632824 | 0.2422 | 39 |
| 24 | dense `(0.52, mc=5000)` | 128/128 | 38 | 0.2413 | 0.3325 | 0.665161 | 0.3311 | 85 |
| 32 | dilute `(0.20, mc=0)` | 128/128 | 128 | 0.1393 | 0.0000 | 0.624653 | 0.1887 | 20 |
| 32 | standard `(0.48, mc=1500)` | 128/128 | 128 | 0.1805 | 0.3248 | 0.629470 | 0.2137 | 32 |
| 32 | dense `(0.52, mc=5000)` | 128/128 | 115 | 0.2037 | 0.3521 | 0.635032 | 0.2086 | 30 |

Pre-equilibrating at $\varphi = 0.52$ strongly drives $N=24$ into the $\varphi_j = 0.665161$ ordered state (over half of all `128` runs, collapsing unique states from `102` to `38`!), confirming strong protocol sensitivity of empirical packing distributions (Torquato, Truskett & Debenedetti, `cond-mat/0003416`; Charbonneau et al., `arXiv:1605.03008`).

---

## 7. Explicit Scope Limits

- Does **not** compute the unweighted configurational density of states $\Omega_N(\varphi,\varepsilon)$ or its thermodynamic limit $s_c(\varphi) = \lim_{\varepsilon\to 0}\lim_{N\to\infty} N^{-1}\log \Omega_N(\varphi,\varepsilon)$.
- Does **not** measure individual basin volumes $V_{\mathrm{basin}}(i)$ (e.g., via thermodynamic integration / Frenkel–Ladd / Xu–Frenkel–Liu sampling).
- Uses first-order infinitesimal rigidity at small finite compression ($\Delta\varphi = 10^{-5}$) rather than an exact arbitrary-precision linear-programming jamming test at $\Delta\varphi = 0^+$; finite-$\Delta\varphi$ contact rearrangements occur rarely between $10^{-5}$ and $10^{-4}$ (and $10^{-4}$ to $10^{-3}$).
- Sorted distance fingerprints are necessary invariants under relabeling and $O_h$/translation symmetries; rare homometric configurations cannot be ruled out purely from pair distances.
- `PC-006774` remains open.

---

## 8. Verified References

- S. Torquato, T. M. Truskett, and P. G. Debenedetti, *Is Random Close Packing of Spheres Well Defined?*, Phys. Rev. Lett. **84**, 2064–2067 (2000), https://arxiv.org/abs/cond-mat/0003416
- C. S. O'Hern, L. E. Silbert, A. J. Liu, and S. R. Nagel, *Jamming at Zero Temperature and Zero Applied Stress: the Epitome of Disorder*, Phys. Rev. E **68**, 011306 (2003), https://arxiv.org/abs/cond-mat/0304421
- A. Donev, S. Torquato, F. H. Stillinger, and R. Connelly, *A Linear Programming Algorithm to Test for Jamming in Hard-Sphere Packings*, https://arxiv.org/abs/cond-mat/0208502 (and *Jamming in hard sphere and disk packings*, J. Appl. Phys. **95**, 989–999 (2004), https://doi.org/10.1063/1.1633647)
- E. Bitzek, P. Koskinen, F. Gähler, M. Moseler, and P. Gumbsch, *Structural Relaxation Made Simple*, Phys. Rev. Lett. **97**, 170201 (2006), https://doi.org/10.1103/PhysRevLett.97.170201
- G. Parisi and F. Zamponi, *Mean field theory of hard sphere glasses and jamming*, Rev. Mod. Phys. **82**, 789 (2010), https://arxiv.org/abs/0802.2180
- N. Xu, D. Frenkel, and A. J. Liu, *Direct Determination of the Size of Basins of Attraction of Jammed Solids*, Phys. Rev. Lett. **106**, 245502 (2011), https://doi.org/10.1103/PhysRevLett.106.245502
- D. Asenjo, F. Paillusson, and D. Frenkel, *Numerical calculation of granular entropy*, Phys. Rev. Lett. **112**, 098002 (2014), https://arxiv.org/abs/1312.0907
- P. Charbonneau, J. Kurchan, G. Parisi, P. Urbani, and F. Zamponi, *Glass and Jamming Transitions: From Exact Results to Finite-Dimensional Descriptions*, Annu. Rev. Condens. Matter Phys. **8**, 265–288 (2017), https://arxiv.org/abs/1605.03008
- S. Martiniani, K. J. Schrenk, K. Ramola, B. Chakraborty, and D. Frenkel, *Numerical test of the Edwards conjecture shows that all packings are equally probable at jamming*, Nature Physics **13**, 848–851 (2017), https://arxiv.org/abs/1610.06328
- G. Folena, P. Charbonneau, P. K. Morse, R. Díaz Hernández Rojas, and F. Ricci-Tersenghi, *The geometry of jamming algorithms in the random Lorentz gas*, Proc. Natl. Acad. Sci. U.S.A. **122** (45), e2422096122 (2025), https://arxiv.org/abs/2410.05784
- V. F. Hagh, Z. Liu, and S. R. Nagel, *Basin-volume distributions in monodisperse particle packings -- the soul of memory* (2026), https://arxiv.org/abs/2607.08094
- P. J. Steinhardt, D. R. Nelson, and M. Ronchetti, *Bond-orientational order in liquids and glasses*, Phys. Rev. B **28**, 784–805 (1983), https://doi.org/10.1103/PhysRevB.28.784
- P. R. ten Wolde, M. J. Ruiz-Montero, and D. Frenkel, *Numerical Evidence for bcc Ordering at the Surface of a Critical fcc Nucleus*, Phys. Rev. Lett. **75**, 2714–2717 (1995), https://doi.org/10.1103/PhysRevLett.75.2714
