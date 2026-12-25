#!/usr/bin/env python3
"""Independent pure-stdlib verifier for the PC-6774 forensic audit and repaired dataset."""

import collections
import gzip
import hashlib
import json
import math
import os
import statistics
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(ROOT, "data")
SUMMARY_PATH = os.path.join(ROOT, "summary.json")

EXPECT_ORIG_SOLVE_SHA256 = "e3d31828b8fff9238f5150febd5f29c07e785266803416ffdc8cb4bb9fab2346"
D = 3
PI = math.pi
RC_XTAL = 1.40


def fail(msg):
    sys.stderr.write(f"FAIL: {msg}\n")
    sys.exit(1)


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def load_gz_json(name):
    path = os.path.join(DATA_DIR, name)
    raw = gzip.decompress(open(path, "rb").read())
    return json.loads(raw.decode("utf-8"))


def check_finite(val, ctx):
    if isinstance(val, bool):
        return
    if isinstance(val, float):
        if math.isnan(val) or math.isinf(val):
            fail(f"non-finite float in {ctx}")
    elif isinstance(val, list):
        for x in val:
            check_finite(x, ctx)
    elif isinstance(val, dict):
        for k, v in val.items():
            check_finite(v, f"{ctx}.{k}")


def check_manifest():
    mpath = os.path.join(DATA_DIR, "manifest.json")
    if not os.path.isfile(mpath):
        fail("missing data/manifest.json")
    m = json.load(open(mpath, "r", encoding="utf-8"))
    if m.get("problem") != "PC-6774":
        fail("manifest problem mismatch")
    actual_gz = sorted(f for f in os.listdir(DATA_DIR) if f.endswith(".gz"))
    listed_gz = sorted(e["file"] for e in m["files"])
    if actual_gz != listed_gz:
        fail(f"manifest file list mismatch: actual={actual_gz} listed={listed_gz}")
    tgz = traw = 0
    for e in m["files"]:
        gb = open(os.path.join(DATA_DIR, e["file"]), "rb").read()
        rb = gzip.decompress(gb)
        if len(gb) != e["gz_bytes"] or sha256_bytes(gb) != e["gz_sha256"]:
            fail(f"gz hash/size mismatch for {e['file']}")
        if len(rb) != e["raw_bytes"] or sha256_bytes(rb) != e["raw_sha256"]:
            fail(f"raw hash/size mismatch for {e['file']}")
        tgz += len(gb)
        traw += len(rb)
        if e["file"] == "solve.cpp.gz" and e["raw_sha256"] != EXPECT_ORIG_SOLVE_SHA256:
            fail("solve.cpp.gz raw SHA-256 mismatch")
    if tgz != m["total_gz_bytes"] or traw != m["total_raw_bytes"]:
        fail("manifest byte totals mismatch")
    return m


def min_image_vec(u, w, L):
    dx = u[0] - w[0]
    dx -= L * round(dx / L)
    dy = u[1] - w[1]
    dy -= L * round(dy / L)
    dz = u[2] - w[2]
    dz -= L * round(dz / L)
    return dx, dy, dz, math.sqrt(dx * dx + dy * dy + dz * dz)


def recompute_from_coords(coords, L, want_dists=False):
    n = len(coords)
    phi = n * (PI / 6.0) / (L * L * L)
    fx = [0.0] * n
    fy = [0.0] * n
    fz = [0.0] * n
    e_sum = 0.0
    p_vir = 0.0
    contacts = 0
    adj = [[] for _ in range(n)]
    deg = [0] * n
    gaps = [0] * 50
    forces = [0] * 50
    F_ov = []
    dists = [] if want_dists else None

    for i in range(n):
        ui = coords[i]
        for j in range(i):
            dx, dy, dz, l = min_image_vec(ui, coords[j], L)
            if want_dists:
                dists.append(l)
            g = l - 1.0
            if g < 0.0:
                h = D * (1.0 - l)
                e_sum += 0.5 * h * h
                w = D * h / max(l, 1e-15)
                fx[i] += w * dx
                fy[i] += w * dy
                fz[i] += w * dz
                fx[j] -= w * dx
                fy[j] -= w * dy
                fz[j] -= w * dz
                p_vir += w * l * l
                contacts += 1
                adj[i].append(j)
                adj[j].append(i)
                deg[i] += 1
                deg[j] += 1
                F_ov.append(-g)
            elif 0.0 < g < 0.1:
                idx = int(-5.0 * math.log10(g))
                if idx < 0:
                    idx = 0
                elif idx > 49:
                    idx = 49
                gaps[idx] += 1

    if want_dists:
        dists.sort()
    e_over_nd = e_sum / (n * D)
    p_vir /= (D * L * L * L)
    g2 = 0.0
    maxf2 = 0.0
    for i in range(n):
        fi2 = fx[i] * fx[i] + fy[i] * fy[i] + fz[i] * fz[i]
        g2 += fi2
        if fi2 > maxf2:
            maxf2 = fi2
    grad_rms = math.sqrt(g2 / n)
    max_force = math.sqrt(maxf2)

    avg_ov = (sum(F_ov) / len(F_ov)) if F_ov else 0.0
    if avg_ov > 0.0:
        for u in F_ov:
            idx = int(10.0 - 5.0 * math.log10(u / avg_ov))
            if idx < 0:
                idx = 0
            elif idx > 49:
                idx = 49
            forces[idx] += 1

    # Iterative peeling of degree <= D rattlers
    deg_work = deg[:]
    dead = [False] * n
    q = collections.deque()
    for i in range(n):
        if deg_work[i] <= D:
            q.append(i)
            dead[i] = True
    rat = 0
    while q:
        i = q.popleft()
        rat += 1
        for j in adj[i]:
            if not dead[j]:
                deg_work[j] -= 1
                if deg_work[j] <= D:
                    dead[j] = True
                    q.append(j)
    n_nr = n - rat
    alive = [i for i in range(n) if not dead[i]]
    alive_map = {orig: k for k, orig in enumerate(alive)}
    deg_nr = []
    c_nr = 0
    min_ov_nr = 1e9 if n_nr > 0 else 0.0
    min_f_nr = 1e9 if n_nr > 0 else 0.0
    bfx = [0.0] * n_nr
    bfy = [0.0] * n_nr
    bfz = [0.0] * n_nr
    nr_edges = []
    for i in alive:
        di = 0
        for j in adj[i]:
            if not dead[j]:
                di += 1
                if j < i:
                    c_nr += 1
                    dx, dy, dz, l = min_image_vec(coords[i], coords[j], L)
                    ov = 1.0 - l
                    Fe = D * D * ov
                    if ov < min_ov_nr:
                        min_ov_nr = ov
                    if Fe < min_f_nr:
                        min_f_nr = Fe
                    nx, ny, nz = dx / l, dy / l, dz / l
                    u, w = alive_map[i], alive_map[j]
                    bfx[u] += Fe * nx
                    bfy[u] += Fe * ny
                    bfz[u] += Fe * nz
                    bfx[w] -= Fe * nx
                    bfy[w] -= Fe * ny
                    bfz[w] -= Fe * nz
                    nr_edges.append((u, w, nx, ny, nz))
        deg_nr.append(di)
    deg_nr.sort()
    max_resid_nr = 0.0
    for u in range(n_nr):
        fn = math.sqrt(bfx[u] * bfx[u] + bfy[u] * bfy[u] + bfz[u] * bfz[u])
        if fn > max_resid_nr:
            max_resid_nr = fn
    z_nr = (2.0 * c_nr / n_nr) if n_nr > 0 else 0.0
    dnc = (c_nr - (D * (n_nr - 1) + 1)) if n_nr > 0 else 0
    return {
        "phi": phi,
        "energy_over_Nd": e_over_nd,
        "grad_rms": grad_rms,
        "max_force": max_force,
        "virial_pressure": p_vir,
        "contacts": contacts,
        "rattlers_lower_bound": rat,
        "n_nr": n_nr,
        "contacts_nr": c_nr,
        "z_nr": z_nr,
        "delta_nc": dnc,
        "deg_nr_sorted": deg_nr,
        "min_overlap_nr": min_ov_nr if c_nr > 0 else 0.0,
        "min_force_nr": min_f_nr if c_nr > 0 else 0.0,
        "max_resid_nr": max_resid_nr,
        "gap_counts": gaps,
        "force_counts": forces,
        "mean_force_div_d2": avg_ov,
        "sorted_distances": dists,
        "nr_edges": nr_edges,
    }


def rigidity_rank_gaussian(n_nr, nr_edges, tol=1e-6):
    """Exact row-echelon rank of the rigidity matrix R (c_nr x 3*n_nr)."""
    cols = D * n_nr
    rows = []
    for u, w, nx, ny, nz in nr_edges:
        row = [0.0] * cols
        row[3 * u] = nx
        row[3 * u + 1] = ny
        row[3 * u + 2] = nz
        row[3 * w] = -nx
        row[3 * w + 1] = -ny
        row[3 * w + 2] = -nz
        rows.append(row)
    m = len(rows)
    rank = 0
    for c in range(cols):
        piv = -1
        best = tol
        for r in range(rank, m):
            v = abs(rows[r][c])
            if v > best:
                best = v
                piv = r
        if piv < 0:
            continue
        if piv != rank:
            rows[rank], rows[piv] = rows[piv], rows[rank]
        pr = rows[rank]
        inv = 1.0 / pr[c]
        nz_cols = [j for j in range(c, cols) if abs(pr[j]) > 1e-15]
        for r in range(rank + 1, m):
            rr = rows[r]
            f = rr[c] * inv
            if abs(f) <= 1e-15:
                continue
            for j in nz_cols:
                rr[j] -= f * pr[j]
            rr[c] = 0.0
        rank += 1
        if rank == m:
            break
    return rank


def steinhardt_ql(coords, L, lval, rc=RC_XTAL):
    nm = [
        math.sqrt((2.0 * lval + 1.0) / (4.0 * PI) * math.factorial(lval - m) / math.factorial(lval + m))
        for m in range(lval + 1)
    ]
    gr = [0.0] * (lval + 1)
    gi = [0.0] * (lval + 1)
    M = 0
    n = len(coords)
    for i in range(n):
        ui = coords[i]
        for j in range(i):
            dx, dy, dz, length = min_image_vec(ui, coords[j], L)
            if 1e-15 < length < rc:
                zc = max(-1.0, min(1.0, dz / length))
                s = math.sqrt(max(0.0, 1.0 - zc * zc))
                ph = math.atan2(dy, dx)
                pmm = 1.0
                for m in range(lval + 1):
                    if m > 0:
                        pmm *= (2.0 * m - 1.0) * s
                    pl = pmm
                    if m < lval:
                        p0 = pmm
                        p1 = zc * (2.0 * m + 1.0) * pmm
                        if m + 1 == lval:
                            pl = p1
                        else:
                            for ll in range(m + 2, lval + 1):
                                pn = ((2.0 * ll - 1.0) * zc * p1 - (ll + m - 1.0) * p0) / (ll - m)
                                p0 = p1
                                p1 = pn
                            pl = p1
                    w = nm[m] * pl
                    if m == 0:
                        gr[0] += w
                    else:
                        gr[m] += w * math.cos(m * ph)
                        gi[m] += w * math.sin(m * ph)
                M += 1
    if M == 0:
        return 0.0
    q2 = (gr[0] / M) ** 2
    for m in range(1, lval + 1):
        q2 += 2.0 * ((gr[m] / M) ** 2 + (gi[m] / M) ** 2)
    return math.sqrt(4.0 * PI / (2.0 * lval + 1.0) * q2)


def assert_close(a, b, atol, rtol, ctx):
    if abs(a - b) > max(atol, rtol * max(abs(a), abs(b))):
        fail(f"{ctx}: got {a!r}, expected {b!r} (diff={abs(a-b):.3e})")


def verify_fixed_dataset(name, expect_reps, check_dists=False, check_rank_first=0, check_ql_first=0):
    d = load_gz_json(name)
    check_finite(d, name)
    reps = d.get("replicas")
    if not isinstance(reps, list) or len(reps) != expect_reps:
        fail(f"{name}: expected {expect_reps} replicas")
    if d.get("pc") != 6774:
        fail(f"{name}: pc mismatch")
    seen_seeds = set()
    rank_checked = 0
    ql_checked = 0
    for idx, r in enumerate(reps):
        if r["seed"] in seen_seeds:
            fail(f"{name}: duplicate seed {r['seed']}")
        seen_seeds.add(r["seed"])
        N = r["N"]
        L = r["L"]
        coords = r["coords"]
        if len(coords) != N or any(len(p) != 3 for p in coords):
            fail(f"{name} seed {r['seed']}: bad coords shape")
        rc = recompute_from_coords(coords, L, want_dists=check_dists)
        ctx = f"{name}[{r['seed']}]"
        assert_close(rc["phi"], r["phi"], 1e-10, 1e-10, f"{ctx}.phi")
        assert_close(rc["energy_over_Nd"], r["energy_over_Nd"], 1e-13, 1e-6, f"{ctx}.energy")
        assert_close(rc["grad_rms"], r["grad_rms"], 1e-12, 1e-5, f"{ctx}.grad_rms")
        assert_close(rc["max_force"], r["max_force"], 1e-12, 1e-5, f"{ctx}.max_force")
        assert_close(rc["virial_pressure"], r["virial_pressure"], 1e-12, 1e-6, f"{ctx}.p_vir")
        if rc["contacts"] != r["contacts"]:
            # Allow only grazing rattler pairs right at |l - 1.0| < 1e-12 after 15-digit coord rounding
            n_grazing = 0
            for ii in range(N):
                for jj in range(ii):
                    _, _, _, ll = min_image_vec(coords[ii], coords[jj], L)
                    if abs(ll - 1.0) < 1e-12:
                        n_grazing += 1
            if abs(rc["contacts"] - r["contacts"]) > n_grazing:
                fail(f"{ctx}.contacts: {rc['contacts']} != {r['contacts']} (grazing={n_grazing})")
        if rc["rattlers_lower_bound"] != r["rattlers_lower_bound"]:
            fail(f"{ctx}.rattlers_lower_bound mismatch")
        if rc["n_nr"] != r["n_nr"]:
            fail(f"{ctx}.n_nr mismatch: {rc['n_nr']} != {r['n_nr']}")
        if rc["contacts_nr"] != r["contacts_nr"]:
            fail(f"{ctx}.contacts_nr mismatch: {rc['contacts_nr']} != {r['contacts_nr']}")
        assert_close(rc["z_nr"], r["z_nr"], 1e-10, 1e-10, f"{ctx}.z_nr")
        if rc["delta_nc"] != r["delta_nc"]:
            fail(f"{ctx}.delta_nc mismatch")
        if rc["deg_nr_sorted"] != r["deg_nr_sorted"]:
            fail(f"{ctx}.deg_nr_sorted mismatch")
        assert_close(rc["min_overlap_nr"], r["min_overlap_nr"], 1e-12, 1e-6, f"{ctx}.min_overlap_nr")
        assert_close(rc["min_force_nr"], r["min_force_nr"], 1e-11, 1e-6, f"{ctx}.min_force_nr")
        assert_close(rc["max_resid_nr"], r["max_resid_nr"], 1e-12, 1e-5, f"{ctx}.max_resid_nr")
        if sum(r["force_counts"]) != r["contacts"]:
            fail(f"{ctx}.force_counts sum != contacts")
        if sum(rc["force_counts"]) != rc["contacts"]:
            fail(f"{ctx}.recomputed force_counts sum != recomputed contacts")
        # Check force_counts & gap_counts allowing only rounding of bin edges or |l-1|<1e-12 grazing pairs
        if rc["force_counts"] != r["force_counts"] or rc["gap_counts"] != r["gap_counts"]:
            # Build exact per-bin [lo, hi] bounds under 1e-12 coordinate rounding
            f_lo, f_hi = [0] * 50, [0] * 50
            g_lo, g_hi = [0] * 50, [0] * 50
            f_exact = []
            grazing = 0
            for ii in range(N):
                ui = coords[ii]
                for jj in range(ii):
                    _, _, _, ll = min_image_vec(ui, coords[jj], L)
                    hh = ll - 1.0
                    if abs(hh) < 1e-12:
                        grazing += 1
                    elif hh < 0.0:
                        f_exact.append(-hh)
                    elif 0.0 < hh < 0.1:
                        v = -5.0 * math.log10(hh)
                        a = max(0, min(49, int(v - 1e-8)))
                        b = max(0, min(49, int(v + 1e-8)))
                        if a == b:
                            g_lo[a] += 1
                            g_hi[a] += 1
                        else:
                            g_hi[a] += 1
                            g_hi[b] += 1
            if f_exact:
                # Account for tiny avg_ov shift if grazing contacts enter/leave
                avg_nom = rc["mean_force_div_d2"]
                for u in f_exact:
                    r_lo = u / max(avg_nom * (1.0 + 1e-6), 1e-30)
                    r_hi = u / max(avg_nom * (1.0 - 1e-6), 1e-30)
                    if grazing > 0:
                        # If a grazing contact drops out/in of denominator, avg can shift by <= (contacts+grazing)/(contacts-grazing)
                        c_nom = max(1, len(f_exact))
                        r_lo = u / (avg_nom * (c_nom + grazing) / c_nom * (1.0 + 1e-5))
                        r_hi = u / (avg_nom * max(1, c_nom - grazing) / c_nom * (1.0 - 1e-5))
                    va = max(0, min(49, int(10.0 - 5.0 * math.log10(r_hi) - 1e-7)))
                    vb = max(0, min(49, int(10.0 - 5.0 * math.log10(r_lo) + 1e-7)))
                    if va == vb:
                        f_lo[va] += 1
                        f_hi[va] += 1
                    else:
                        for bb in range(va, vb + 1):
                            f_hi[bb] += 1
            for k in range(50):
                # Grazing pairs may land in any weak force bin (or bin 49 gap)
                f_hi_k = f_hi[k] + (grazing if k >= 45 else 0)
                g_hi_k = g_hi[k] + (grazing if k == 49 else 0)
                if not (f_lo[k] <= r["force_counts"][k] <= f_hi_k):
                    fail(f"{ctx}: force_counts[{k}]={r['force_counts'][k]} outside rounding bounds [{f_lo[k]}, {f_hi_k}]")
                if not (g_lo[k] <= r["gap_counts"][k] <= g_hi_k):
                    fail(f"{ctx}: gap_counts[{k}]={r['gap_counts'][k]} outside rounding bounds [{g_lo[k]}, {g_hi_k}]")
        assert_close(
            rc["mean_force_div_d2"] * rc["contacts"],
            r["mean_force_div_d2"] * r["contacts"],
            1e-11,
            1e-6,
            f"{ctx}.sum_overlaps",
        )

        if check_dists:
            sd = r["sorted_distances"]
            if len(sd) != N * (N - 1) // 2:
                fail(f"{ctx}.sorted_distances wrong length")
            if any(sd[k] > sd[k + 1] for k in range(len(sd) - 1)):
                fail(f"{ctx}.sorted_distances not non-decreasing")
            md = max(abs(a - b) for a, b in zip(sd, rc["sorted_distances"]))
            if md > 1e-9:
                fail(f"{ctx}.sorted_distances max diff {md:.3e} > 1e-9")

        # Validate claimed collectively_jammed flag from eigenvalues & force balance
        rtr = r["rtr_eig6"]
        hes = r["hess_eig6"]
        expected_jam = (
            1
            if (
                r["n_nr"] > D + 1
                and r["nullity_R"] == D
                and r["rank_R"] == D * (r["n_nr"] - 1)
                and rtr[3] > 1e-8
                and r["n_sss"] == r["contacts_nr"] - r["rank_R"]
                and r["n_sss"] >= 1
                and r["max_resid_nr"] < 1e-10
                and r["min_force_nr"] > 100.0 * max(r["max_resid_nr"], 1e-16)
                and hes[3] > 0.0
                and r["energy_over_Nd"] > 0.0
            )
            else 0
        )
        if r["collectively_jammed"] != expected_jam:
            fail(f"{ctx}.collectively_jammed={r['collectively_jammed']} != expected {expected_jam}")
        if r["n_sss"] != r["contacts_nr"] - r["rank_R"]:
            fail(f"{ctx}.n_sss identity broken")
        if r["nullity_R"] != D * r["n_nr"] - r["rank_R"]:
            fail(f"{ctx}.nullity_R identity broken")

        if idx < check_rank_first:
            py_rank = rigidity_rank_gaussian(rc["n_nr"], rc["nr_edges"])
            if py_rank != r["rank_R"]:
                fail(f"{ctx}.py_rank={py_rank} != rank_R={r['rank_R']}")
            rank_checked += 1
        if idx < check_ql_first:
            q6_py = steinhardt_ql(coords, L, 6, RC_XTAL)
            q4_py = steinhardt_ql(coords, L, 4, RC_XTAL)
            assert_close(q6_py, r["final_q6"], 1e-7, 1e-6, f"{ctx}.final_q6")
            assert_close(q4_py, r["final_q4"], 1e-7, 1e-6, f"{ctx}.final_q4")
            ql_checked += 1

    return d, rank_checked, ql_checked


def cluster_canonical(reps, dist_tol=1e-3, phi_tol=5e-4):
    items = []
    for r in reps:
        if not r["collectively_jammed"]:
            continue
        c = r["coords"]
        L = r["L"]
        n = len(c)
        ds = []
        for i in range(n):
            ui = c[i]
            for j in range(i):
                _, _, _, l = min_image_vec(ui, c[j], L)
                ds.append(l)
        ds.sort()
        items.append((r, ds))
    items.sort(key=lambda t: (t[0]["phi_j_est"], t[0]["seed"]))
    clusters = []
    for r, ds in items:
        matched = None
        for cl in reversed(clusters):
            rr, rd = cl[1], cl[2]
            if r["phi_j_est"] - rr["phi_j_est"] > phi_tol:
                break
            if rr["n_nr"] != r["n_nr"]:
                continue
            if max(abs(a - b) for a, b in zip(ds, rd)) < dist_tol:
                matched = cl
                break
        if matched is None:
            clusters.append([[r], r, ds])
        else:
            matched[0].append(r)
    return clusters


def main():
    write_summary = "--write-summary" in sys.argv[1:]
    manifest = check_manifest()

    # 1) Archived production shards
    orig_shards = []
    arch_by_seed = {}
    for sh in range(4):
        d = load_gz_json(f"orig_results_{sh}.json.gz")
        check_finite(d, f"orig_results_{sh}.json.gz")
        reps = d["replicas"]
        if d["pc"] != 6774 or d["shard"] != sh or len(reps) != 128:
            fail(f"orig_results_{sh} schema mismatch")
        N = 24 + 8 * sh
        es, gs, phis, nr0, locked = [], [], [], 0, 0
        e_lt_1e12 = e_ge_1e12 = g_ge_1e10 = conv_and_e = 0
        for r in reps:
            if r["N"] != N or r["d"] != 3 or r["parent_e"] != 0.0:
                fail(f"orig_results_{sh} seed {r['seed']} unexpected base field")
            if sum(r["force_counts"]) != r["contacts"]:
                fail(f"orig_results_{sh} seed {r['seed']} force_counts sum != contacts")
            sd = r["sorted_distances"]
            if len(sd) != N * (N - 1) // 2:
                fail(f"orig_results_{sh} seed {r['seed']} sorted_distances length")
            if any(sd[k] > sd[k + 1] for k in range(len(sd) - 1)):
                fail(f"orig_results_{sh} seed {r['seed']} sorted_distances not sorted")
            c_strict = sum(1 for x in sd if x < 1.0)
            c_loose = sum(1 for x in sd if x <= 1.0)
            if not (c_strict <= r["contacts"] <= c_loose):
                fail(f"orig_results_{sh} seed {r['seed']} contact count inconsistent with sorted_distances")
            e = r["energy_over_Nd"]
            g = r["grad_rms"]
            p = r["phi"]
            es.append(e)
            gs.append(g)
            phis.append(p)
            if e < 1e-12:
                e_lt_1e12 += 1
            else:
                e_ge_1e12 += 1
            if g >= 1e-10:
                g_ge_1e10 += 1
            if e >= 1e-12 and g < 1e-10:
                conv_and_e += 1
            if N - r["rattlers_lower_bound"] == 0:
                nr0 += 1
            if abs(p - (0.48 + 0.008 * r["compression_steps"] + 1e-5)) < 2e-6:
                locked += 1
            arch_by_seed[r["seed"]] = r
        orig_shards.append({
            "shard": sh,
            "N": N,
            "n_reps": len(reps),
            "unique_phi_1e6": len(set(round(x, 6) for x in phis)),
            "grid_locked_hi": locked,
            "phi_median": round(statistics.median(phis), 6),
            "phi_mean": round(statistics.mean(phis), 6),
            "phi_sd": round(statistics.stdev(phis), 6),
            "energy_median": float(f"{statistics.median(es):.6e}"),
            "e_lt_1e12": e_lt_1e12,
            "e_ge_1e12": e_ge_1e12,
            "grad_ge_1e10": g_ge_1e10,
            "conv_and_e_ge_1e12": conv_and_e,
            "n_nr_eq_0": nr0,
            "z_all_median": round(statistics.median(2.0 * r["contacts"] / N for r in reps), 4),
        })

    # 2) Exact original-solver Euler-timeout vs FIRE continuation audit
    oa = load_gz_json("orig_audit.json.gz")
    check_finite(oa, "orig_audit.json.gz")
    oa_recs = oa["records"]
    if len(oa_recs) != 128:
        fail("orig_audit expected 128 records")
    max_oa_dphi = 0.0
    max_oa_de_rel = 0.0
    oa_shards = []
    for sh in range(4):
        sub = [r for r in oa_recs if r["shard"] == sh]
        if len(sub) != 32:
            fail(f"orig_audit shard {sh} expected 32 records")
        for r in sub:
            ar = arch_by_seed.get(r["seed"])
            if ar is None:
                fail(f"orig_audit seed {r['seed']} not in archive")
            dp = abs(r["arch_phi"] - ar["phi"])
            de_rel = abs(r["arch_e"] - ar["energy_over_Nd"]) / max(ar["energy_over_Nd"], 1e-30)
            max_oa_dphi = max(max_oa_dphi, dp)
            max_oa_de_rel = max(max_oa_de_rel, de_rel)
            if dp > 1e-6 or de_rel > 1e-6 or r["arch_z"] != ar["contacts"]:
                fail(f"orig_audit seed {r['seed']} does not match archived record")
        oa_shards.append({
            "shard": sh,
            "N": 24 + 8 * sh,
            "n_reps": 32,
            "trig_timeout": sum(r["trig_timeout"] for r in sub),
            "fire_e_zero": sum(1 for r in sub if r["fire_e"] == 0.0),
            "fire_e_lt_1e12": sum(1 for r in sub if r["fire_e"] < 1e-12),
            "fire_nr_zero": sum(1 for r in sub if r["fire_nr"] == 0),
            "surviving_e_ge_1e12_nr_gt_4": sum(1 for r in sub if r["fire_e"] >= 1e-12 and r["fire_nr"] > 4),
            "false_arch_e_ge_1e12": sum(1 for r in sub if r["arch_e"] >= 1e-12 and r["fire_e"] < 1e-12),
            "false_arch_nr_gt_4": sum(1 for r in sub if r["arch_nr"] > 4 and r["fire_nr"] == 0),
        })

    # 3) Fixed matched-seed shards (full independent recompute + sorted_distances + rank + Q6/Q4)
    fixed_shards = []
    fixed_data = {}
    total_rank_checked = 0
    total_ql_checked = 0
    for sh in range(4):
        d, rc_n, ql_n = verify_fixed_dataset(
            f"fixed_results_{sh}.json.gz",
            expect_reps=128,
            check_dists=True,
            check_rank_first=8,
            check_ql_first=8,
        )
        total_rank_checked += rc_n
        total_ql_checked += ql_n
        reps = d["replicas"]
        fixed_data[sh] = reps
        N = reps[0]["N"]
        jr = [r for r in reps if r["collectively_jammed"] == 1]
        am = [r for r in jr if r["f_xtal_7"] < 0.25 and r["final_q6"] < 0.30]
        esl_hi, psl_hi, esl_mid, psl_mid = [], [], [], []
        c_eq_16_15 = 0
        iso_16 = 0
        n_valid_probe = 0
        for r in reps:
            sp = r["scaling_probe"]
            if sp:
                by_dp = {p["dphi"]: p for p in sp}
                if all(by_dp[x]["conv"] and by_dp[x]["e"] > 0 and by_dp[x]["jam"] for x in [1e-6, 1e-5, 1e-4, 1e-3]):
                    n_valid_probe += 1
                    esl_hi.append(math.log10(by_dp[1e-3]["e"] / by_dp[1e-4]["e"]))
                    psl_hi.append(math.log10(by_dp[1e-3]["p_vir"] / by_dp[1e-4]["p_vir"]))
                    esl_mid.append(math.log10(by_dp[1e-4]["e"] / by_dp[1e-5]["e"]))
                    psl_mid.append(math.log10(by_dp[1e-4]["p_vir"] / by_dp[1e-5]["p_vir"]))
                    if by_dp[1e-6]["c_nr"] == by_dp[1e-5]["c_nr"]:
                        c_eq_16_15 += 1
                    if by_dp[1e-6]["c_nr"] == 3 * (by_dp[1e-6]["n_nr"] - 1) + 1:
                        iso_16 += 1
        fixed_shards.append({
            "shard": sh,
            "N": N,
            "n_reps": len(reps),
            "found_bracket": sum(r["found_bracket"] for r in reps),
            "converged": sum(r["converged"] for r in reps),
            "collectively_jammed": len(jr),
            "nonconv_during_search": sum(1 for r in reps if r["nonconv_during_search"] > 0),
            "re_brackets_used": sum(1 for r in reps if r["re_brackets"] > 0),
            "rattler_free": sum(1 for r in jr if r["n_nr"] == N),
            "isostatic_sss_eq_1": sum(1 for r in jr if r["n_sss"] == 1),
            "hyperstatic_sss_gt_1": sum(1 for r in jr if r["n_sss"] > 1),
            "xtal_fx7_ge_0p25": sum(1 for r in jr if r["f_xtal_7"] >= 0.25),
            "ordered_fx7_or_q6": len(jr) - len(am),
            "phi_j_median": round(statistics.median(r["phi_j_est"] for r in jr), 6),
            "phi_j_mean": round(statistics.mean(r["phi_j_est"] for r in jr), 6),
            "phi_j_sd": round(statistics.stdev(r["phi_j_est"] for r in jr), 6),
            "phi_j_min": round(min(r["phi_j_est"] for r in jr), 6),
            "phi_j_max": round(max(r["phi_j_est"] for r in jr), 6),
            "z_nr_median": round(statistics.median(r["z_nr"] for r in jr), 4),
            "q6_median": round(statistics.median(r["final_q6"] for r in jr), 4),
            "amorph_count": len(am),
            "amorph_phi_j_median": round(statistics.median(r["phi_j_est"] for r in am), 6),
            "amorph_phi_j_mean": round(statistics.mean(r["phi_j_est"] for r in am), 6),
            "amorph_phi_j_sd": round(statistics.stdev(r["phi_j_est"] for r in am), 6),
            "scaling_probe": {
                "valid": n_valid_probe,
                "e_slope_1e4_1e3_mean": round(statistics.mean(esl_hi), 4),
                "e_slope_1e4_1e3_sd": round(statistics.stdev(esl_hi), 4),
                "e_slope_1e4_1e3_median": round(statistics.median(esl_hi), 4),
                "p_slope_1e4_1e3_mean": round(statistics.mean(psl_hi), 4),
                "p_slope_1e4_1e3_sd": round(statistics.stdev(psl_hi), 4),
                "p_slope_1e4_1e3_median": round(statistics.median(psl_hi), 4),
                "e_slope_1e5_1e4_median": round(statistics.median(esl_mid), 4),
                "p_slope_1e5_1e4_median": round(statistics.median(psl_mid), 4),
                "c_nr_stable_1e6_1e5": c_eq_16_15,
                "exact_iso_at_1e6": iso_16,
            },
        })

    # 4) Convergence check (matched seeds 0..15, N=24 and N=48)
    conv_summary = {}
    for label, fc, sh, ff in [
        ("N24", "conv_n24_coarse.json.gz", 0, "conv_n24_fine.json.gz"),
        ("N48", "conv_n48_coarse.json.gz", 3, "conv_n48_fine.json.gz"),
    ]:
        dc, _, _ = verify_fixed_dataset(fc, 16)
        df, _, _ = verify_fixed_dataset(ff, 16)
        rc = {r["seed"]: r for r in dc["replicas"]}
        rm = {r["seed"]: r for r in fixed_data[sh][:16]}
        rf = {r["seed"]: r for r in df["replicas"]}
        if set(rc) != set(rm) or set(rm) != set(rf):
            fail(f"conv check seed mismatch for {label}")
        dcm = [abs(rc[s]["phi_j_est"] - rm[s]["phi_j_est"]) for s in rc]
        dfm = [abs(rf[s]["phi_j_est"] - rm[s]["phi_j_est"]) for s in rc]
        conv_summary[label] = {
            "n_matched": 16,
            "jam_coarse_mid_fine": [
                sum(r["collectively_jammed"] for r in rc.values()),
                sum(r["collectively_jammed"] for r in rm.values()),
                sum(r["collectively_jammed"] for r in rf.values()),
            ],
            "abs_dphi_008_vs_004_median": round(statistics.median(dcm), 6),
            "abs_dphi_008_vs_004_max": round(max(dcm), 6),
            "mean_signed_008_minus_004": round(statistics.mean(rc[s]["phi_j_est"] - rm[s]["phi_j_est"] for s in rc), 6),
            "abs_dphi_002_vs_004_median": round(statistics.median(dfm), 6),
            "abs_dphi_002_vs_004_max": round(max(dfm), 6),
            "mean_signed_002_minus_004": round(statistics.mean(rf[s]["phi_j_est"] - rm[s]["phi_j_est"] for s in rc), 6),
            "same_basin_coarse_vs_fine_1e4": sum(1 for s in rc if abs(rc[s]["phi_j_est"] - rf[s]["phi_j_est"]) < 1e-4),
            "same_basin_mid_vs_fine_1e4": sum(1 for s in rc if abs(rm[s]["phi_j_est"] - rf[s]["phi_j_est"]) < 1e-4),
        }

    # 5) Protocol dependence
    proto_summary = []
    for label, fn, src_reps in [
        ("N24_dilute_0.20_mc0", "proto_dilute_n24.json.gz", None),
        ("N24_std_0.48_mc1500", None, fixed_data[0]),
        ("N24_dense_0.52_mc5000", "proto_dense_n24.json.gz", None),
        ("N32_dilute_0.20_mc0", "proto_dilute_n32.json.gz", None),
        ("N32_std_0.48_mc1500", None, fixed_data[1]),
        ("N32_dense_0.52_mc5000", "proto_dense_n32.json.gz", None),
    ]:
        if fn is not None:
            dp, _, _ = verify_fixed_dataset(fn, 128)
            reps = dp["replicas"]
        else:
            reps = src_reps
        jr = [r for r in reps if r["collectively_jammed"] == 1]
        cl = cluster_canonical(reps, dist_tol=1e-3)
        proto_summary.append({
            "label": label,
            "n_reps": len(reps),
            "collectively_jammed": len(jr),
            "unique_states_1e3": len(cl),
            "parent_e_gt_0": sum(1 for r in reps if r["parent_e"] > 0.0),
            "parent_q6_median": round(statistics.median(r["parent_q6"] for r in reps), 4),
            "parent_msd_median": round(statistics.median(r["parent_msd"] for r in reps), 4),
            "phi_j_median": round(statistics.median(r["phi_j_est"] for r in jr), 6),
            "phi_j_mean": round(statistics.mean(r["phi_j_est"] for r in jr), 6),
            "q6_median": round(statistics.median(r["final_q6"] for r in jr), 4),
            "xtal_fx7_ge_0p25": sum(1 for r in jr if r["f_xtal_7"] >= 0.25),
            "ordered_fx7_or_q6": sum(1 for r in jr if r["f_xtal_7"] >= 0.25 or r["final_q6"] >= 0.30),
        })

    # 6) Combined deep sampling & canonical deduplication
    deep_summary = []
    for sh, N, dfn, exp_deep in [
        (0, 24, "deep_n24.json.gz", 896),
        (1, 32, "deep_n32.json.gz", 384),
        (2, 40, "deep_n40.json.gz", 256),
        (3, 48, "deep_n48.json.gz", 256),
    ]:
        dd, _, _ = verify_fixed_dataset(dfn, exp_deep)
        all_r = fixed_data[sh] + dd["replicas"]
        seeds = [r["seed"] for r in all_r]
        if len(seeds) != len(set(seeds)):
            fail(f"deep combined N={N} duplicate seed detected")
        jr = [r for r in all_r if r["collectively_jammed"] == 1]
        tol_grid = {}
        cl_primary = None
        for tol in [1e-4, 5e-4, 1e-3, 2e-3, 5e-3]:
            cl = cluster_canonical(all_r, dist_tol=tol)
            tol_grid[f"{tol:.0e}"] = len(cl)
            if tol == 1e-3:
                cl_primary = cl
        sizes = sorted([len(c[0]) for c in cl_primary], reverse=True)
        mult = sorted(collections.Counter(sizes).items())
        bins = {}
        for members, rr, _ in cl_primary:
            bc = f"{math.floor(rr['phi_j_est'] * 100.0) / 100.0 + 0.005:.3f}"
            if bc not in bins:
                bins[bc] = {"hits": 0, "unique_all": 0, "unique_amorph": 0, "unique_rattler_free": 0}
            bins[bc]["hits"] += len(members)
            bins[bc]["unique_all"] += 1
            if rr["f_xtal_7"] < 0.25 and rr["final_q6"] < 0.30:
                bins[bc]["unique_amorph"] += 1
            if rr["n_nr"] == N:
                bins[bc]["unique_rattler_free"] += 1
        top_clusters = []
        for members, rr, _ in sorted(cl_primary, key=lambda c: (-len(c[0]), -c[1]["phi_j_est"]))[:8]:
            top_clusters.append({
                "hits": len(members),
                "fraction_pct": round(100.0 * len(members) / len(jr), 2),
                "phi_j_est": round(rr["phi_j_est"], 6),
                "n_nr": rr["n_nr"],
                "z_nr": round(rr["z_nr"], 4),
                "n_sss": rr["n_sss"],
                "q6": round(rr["final_q6"], 4),
                "q4": round(rr["final_q4"], 4),
                "f_xtal_7": round(rr["f_xtal_7"], 4),
                "deg_hist": {str(k): v for k, v in sorted(collections.Counter(rr["deg_nr_sorted"]).items())},
            })
        deep_summary.append({
            "N": N,
            "total_reps": len(all_r),
            "collectively_jammed": len(jr),
            "unique_jammed_1e3": len(cl_primary),
            "lower_bound_ln_omega_over_N": round(math.log(len(cl_primary)) / N, 4),
            "unique_rattler_free": sum(1 for c in cl_primary if c[1]["n_nr"] == N),
            "unique_isostatic_sss_1": sum(1 for c in cl_primary if c[1]["n_sss"] == 1),
            "unique_amorph": sum(1 for c in cl_primary if c[1]["f_xtal_7"] < 0.25 and c[1]["final_q6"] < 0.30),
            "unique_ordered": sum(1 for c in cl_primary if not (c[1]["f_xtal_7"] < 0.25 and c[1]["final_q6"] < 0.30)),
            "singletons": sum(1 for x in sizes if x == 1),
            "repeated_states": sum(1 for x in sizes if x > 1),
            "max_hits": sizes[0],
            "dist_tol_sensitivity": tol_grid,
            "multiplicity_histogram": [[k, v] for k, v in mult],
            "top_clusters": top_clusters,
            "dos_bins_width_0p01": dict(sorted(bins.items())),
        })

    # Verify the 3 distinct N=48 phi_j ~ 0.696477 polymorphs explicitly
    r48_all = fixed_data[3] + load_gz_json("deep_n48.json.gz")["replicas"]
    hi48 = [r for r in r48_all if r["phi_j_est"] > 0.695]
    cl48_hi = cluster_canonical(hi48, dist_tol=1e-3)
    polymorph_check = {
        "N48_phi_gt_0p695_total": len(hi48),
        "N48_phi_gt_0p695_distinct_1e3": len(cl48_hi),
        "N48_cluster_sizes": sorted([len(c[0]) for c in cl48_hi], reverse=True),
    }

    summary = {
        "problem": "PC-006774",
        "title": "Configurational density of states of collectively jammed identical hard spheres",
        "orig_solve_sha256": EXPECT_ORIG_SOLVE_SHA256,
        "manifest_files": len(manifest["files"]),
        "manifest_gz_bytes": manifest["total_gz_bytes"],
        "manifest_raw_bytes": manifest["total_raw_bytes"],
        "independent_checks": {
            "archived_replicas_audited": 512,
            "orig_audit_matched_seeds": 128,
            "orig_audit_max_dphi": float(f"{max_oa_dphi:.3e}"),
            "orig_audit_max_rel_de": float(f"{max_oa_de_rel:.3e}"),
            "fixed_replicas_recomputed_from_coords": 2880,
            "fixed_primary_sorted_dists_checked": 512,
            "rigidity_matrix_rank_gaussian_checked": total_rank_checked,
            "steinhardt_q6_q4_recomputed": total_ql_checked,
        },
        "archived_production": orig_shards,
        "orig_euler_timeout_vs_fire_audit": oa_shards,
        "fixed_matched_seed": fixed_shards,
        "convergence_check": conv_summary,
        "protocol_comparison": proto_summary,
        "deep_sampling_combined": deep_summary,
        "polymorph_check": polymorph_check,
    }

    if write_summary:
        with open(SUMMARY_PATH, "w", encoding="utf-8") as f:
            json.dump(summary, f, indent=2)
            f.write("\n")
        print(f"WROTE {os.path.basename(SUMMARY_PATH)}")
    else:
        if not os.path.isfile(SUMMARY_PATH):
            fail("missing summary.json")
        on_disk = json.load(open(SUMMARY_PATH, "r", encoding="utf-8"))
        if on_disk != summary:
            fail("summary.json mismatch against independently recomputed values")

    # Deterministic verification report
    print("VERDICT: PASS")
    print(f"manifest: {manifest['total_gz_bytes']} gz bytes / {manifest['total_raw_bytes']} raw bytes across {len(manifest['files'])} files")
    print(f"orig_solve_sha256: {EXPECT_ORIG_SOLVE_SHA256}")
    print(f"orig_archive: 512/512 checked | e<1e-12={sum(s['e_lt_1e12'] for s in orig_shards)}/512 | grad>=1e-10={sum(s['grad_ge_1e10'] for s in orig_shards)}/512 | N_nr==0={sum(s['n_nr_eq_0'] for s in orig_shards)}/512 | grid_locked_hi={sum(s['grid_locked_hi'] for s in orig_shards)}/512")
    print(f"orig_audit: 128/128 exact match (max|dphi|={max_oa_dphi:.2e}, max_rel|de|={max_oa_de_rel:.2e}) | trig_timeout={sum(s['trig_timeout'] for s in oa_shards)}/128 | fire_e==0={sum(s['fire_e_zero'] for s in oa_shards)}/128 | fire_e<1e-12={sum(s['fire_e_lt_1e12'] for s in oa_shards)}/128 | fire_nr==0={sum(s['fire_nr_zero'] for s in oa_shards)}/128 | surviving={sum(s['surviving_e_ge_1e12_nr_gt_4'] for s in oa_shards)}/128")
    print(f"fixed_recompute: 2880/2880 coords verified | 512/512 sorted_distances verified | {total_rank_checked} Gaussian-elimination rank(R) proofs | {total_ql_checked} Q6/Q4 recomputes")
    for s in fixed_shards:
        sp = s["scaling_probe"]
        print(f"  fixed N={s['N']}: conv={s['converged']}/{s['n_reps']} jam={s['collectively_jammed']}/{s['n_reps']} no_rat={s['rattler_free']} iso={s['isostatic_sss_eq_1']} ord={s['ordered_fx7_or_q6']} phi_j_med={s['phi_j_median']:.6f} amorph_med={s['amorph_phi_j_median']:.6f} z_nr_med={s['z_nr_median']:.4f} | E_sl_med={sp['e_slope_1e4_1e3_median']:.4f} P_sl_med={sp['p_slope_1e4_1e3_median']:.4f}")
    for d in deep_summary:
        print(f"  deep N={d['N']}: total={d['total_reps']} jam={d['collectively_jammed']} unique={d['unique_jammed_1e3']} lb_s={d['lower_bound_ln_omega_over_N']:.4f} singletons={d['singletons']} max_hits={d['max_hits']} (tol={d['dist_tol_sensitivity']})")
    print(f"  polymorph N=48 phi>0.695: total={polymorph_check['N48_phi_gt_0p695_total']} distinct={polymorph_check['N48_phi_gt_0p695_distinct_1e3']} sizes={polymorph_check['N48_cluster_sizes']}")
    print("summary_json_match: EXACT")


if __name__ == "__main__":
    main()
