# PC-6774: Forensic Solver Audit, Rigidity-Certified Repair, and Finite-Size Jamming Counting for Monodisperse 3D Hard Spheres

Independent audit, solver repair, collective-rigidity certification, crystallinity analysis, and finite-size canonical counting lower bounds for Physics Commons problem **PC-006774** (*Configurational density of states of collectively jammed identical hard spheres*).

## Scope (Partial Result)

This repository **does not** determine the thermodynamic-limit configurational entropy per sphere $s_c(\varphi) = \lim_{\varepsilon\to 0}\lim_{N\to\infty} N^{-1}\log \Omega_N(\varphi,\varepsilon)$ or eliminate basin-volume sampling bias across all states. It contributes:

1. **Forensic audit of the archived `PC-6774` production dataset** (`4` shards, `N = 24, 32, 40, 48`, `512/512` replicas) and exact matched-seed reproduction (`128/128` seeds, max $|\Delta\varphi|=5.00\times 10^{-12}$) proving the same Euler-timeout false-jamming bug found in sibling `fam11` problem `PC-4645` (`#7327`), where `solve.cpp` (SHA-256 `e3d31828b8fff9238f5150febd5f29c07e785266803416ffdc8cb4bb9fab2346`) is byte-identical.
2. **Repaired solver (`data/solve_fixed.cpp.gz`)** using converged FIRE minimization (`grad_rms < 1e-13`), monotonic bracket bisection (`18` steps, `re_brackets` fallback for inertial unjamming), exact infinitesimal collective-rigidity certification (`R^T R` and full prestress Hessian eigenvalues via cyclic Jacobi, positive self-stress check), non-rattler coordination `Z_nr` and Maxwell deficit `delta_nc`, Steinhardt `Q6`/`Q4`, and local ten Wolde crystalline fractions `f_xtal_7`/`f_xtal_8` (`r_c = 1.40`).
3. **Rigidity-certified datasets (`2,880` packings total, all `100%` converged with first-order collectively jammed rigid backbones; `1,853/2,880` strictly rattler-free)** stored as compressed raw coordinates and metadata:
   - Matched-seed repaired production (`fixed_results_{0..3}.json.gz`, `512` replicas with full `sorted_distances` and `64` scaling probes across $\Delta\varphi \in \{10^{-6}, 10^{-5}, 10^{-4}, 10^{-3}\}$).
   - Deep disjoint-seed sampling (`deep_n{24,32,40,48}.json.gz`, combined with primary: `1024, 512, 384, 384` packings) measuring canonical distance-fingerprint lower bounds $\Omega_N^{\mathrm{found}}(\varphi,\varepsilon)$ (leading with strict rattler-free counts matching the `PC-6774` definition) and basin-volume heterogeneity.
   - Step-size/tolerance sensitivity (`conv_n{24,48}_{coarse,fine}.json.gz`, `64` matched runs) and protocol comparison (`proto_{dilute,dense}_n{24,32}.json.gz`, `512` runs).
4. **Pure Python 3 stdlib independent verifier (`verify.py`, `verify.sh`)** that validates all `25` compressed files in `data/manifest.json`, audits all `512` archived replicas and `128` Euler-vs-FIRE traces, independently recomputes energies, forces, pressures, backbones, and histograms from raw `(coords, L)` on all `2,880` repaired packings, checks `512` full `sorted_distances` lists, independently computes `rank(R)` via Gaussian elimination on `32` backbones and `Q6`/`Q4` on `32` packings, and asserts exact equality with `summary.json`.

## Key Numbers

- **Archived production (`512` replicas, `orig_results_{0..3}.json.gz`):** `408/512` (`79.7%`) have `energy_over_Nd < 1e-12` (shard medians `8.46e-20` to `1.23e-19`), `183/512` (`35.7%`) fail `grad_rms < 1e-10`, `25/512` have `N_nr = 0`, `260/512` (`50.8%`) lock onto the coarse grid `0.48 + 0.008*k + 1e-5`, and only `27/512` (`24` at `N=24`, `0` at `N=32`, `0` at `N=40`, `3` at `N=48`) satisfy both `e >= 1e-12` and `grad_rms < 1e-10`.
- **Exact Euler-timeout proof (`128` matched seeds, `orig_audit.json.gz`):** `125/128` (`97.7%`) trigger bisection on an unconverged `descend(7000)` timeout. Continuing FIRE relaxation at the exact archived `phi` drives `23/128` to `e = 0`, `118/128` (`92.2%`) to `e < 1e-12`, and `106/128` (`82.8%`) to `N_nr = 0` (`100%` rattlers), leaving only `10/128` (`7.8%`) with `e >= 1e-12` and `N_nr > 4`.
- **Repaired matched-seed production (`512` replicas):** `512/512` converged with first-order collectively jammed rigid backbones (`294/512` strictly rattler-free: `94, 71, 70, 59` for `N = 24, 32, 40, 48`). Median `Z_nr` follows finite-size Maxwell isostaticity $6 - 4/N_{\mathrm{nr}}$ (`5.8333, 5.8750, 5.9000, 5.9149`). Median jamming scaling slopes over $\Delta\varphi = 10^{-4}\to 10^{-3}$ are `E`: `1.9957–2.0039` (expected `2.0`) and `P_vir`: `0.9984–1.0084` (expected `1.0`).
- **Canonical counting lower bounds & crystallization (`2,304` combined packings, `1,451/2,304` strictly rattler-free, `dist_tol = 1e-3`):** Because the `PC-6774` definition of collective jamming excludes freely moving rattlers, headline counts below are **strictly rattler-free** (`N_nr == N`, all four invariant across `dist_tol = 1e-4..5e-3`); totals including packings with rattlers (rigid backbone jammed) are given as secondary figures in parentheses:
  - `N=24` (`760` rattler-free / `1024` total runs): **`406` distinct rattler-free** (`ln(count)/N >= 0.2503` at 4 dp, exact `0.250265`); secondary incl. rattlers: `662` (`0.2706`). `188/1024` (`18.36%`) collapse into a single rattler-free commensurate `Z=8, sss=27, phi_j=0.665161` 6-layer ordered packing that evades `f_xtal_7 = 0` (`Q6 = 0.3311`).
  - `N=32` (`293` rattler-free / `512` total runs): **`271` distinct rattler-free** (`>= 0.1751` at 4 dp, exact `0.175066`); secondary incl. rattlers: `484` (`0.1932`). `7/512` (`1.37%`) hit the exact rattler-free `2x2x2` FCC crystal (`phi_j = 0.740481, Z=12, sss=99, Q6=0.5745, Q4=0.1909`).
  - `N=40` (`214` rattler-free / `384` total runs): **`212` distinct rattler-free** (`>= 0.1339` at 4 dp, exact `0.133915`); secondary incl. rattlers: `382` (`0.1486`, invariant across `dist_tol = 1e-4..5e-3`). `0` FCC hits (incommensurate), `42` distinct ordered states (incl. rattlers).
  - `N=48` (`184` rattler-free / `384` total runs): **`163` distinct rattler-free** (`>= 0.1061` at 4 dp, exact `0.106120`); secondary incl. rattlers: `363` (`0.1228`, invariant across `dist_tol = 1e-4..5e-3`). `23/384` (`6.0%`) land at rattler-free `phi_j = 0.696477` (`Z=9, sss=75, Q6=0.4513, f_xtal_7=1.000`), which full sorted-distance fingerprinting resolves into **3 distinct stacking polytypes** (sizes `14, 6, 3`).
- **`summary.json` field note:** Schema kept unchanged for exact verifier compatibility: `collectively_jammed` refers to the **rigid backbone** (`N_nr` particles after iterative degree-`<= 3` peeling), `unique_rattler_free` gives the primary strict rattler-free counts (`406, 271, 212, 163`), and `unique_jammed_1e3` / `lower_bound_ln_omega_over_N` are secondary figures including packings with rattlers (`662, 484, 382, 363`).

## Verification

Requires only Python 3 standard library:

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

Expected output matches `check_output.txt` (SHA-256 `e2357323e0868b7d8e6b73f1dbc0149d5eca5b98cf24cdd21cb159ec0c7ce181`) identically and ends with `VERDICT: PASS`.

## License

Code is licensed under Apache-2.0 and text/data under CC BY 4.0 unless otherwise noted.
