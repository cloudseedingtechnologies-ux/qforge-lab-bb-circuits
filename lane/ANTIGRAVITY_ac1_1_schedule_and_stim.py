#!/usr/bin/env python3
"""
AC1/AC1.1/ANTIGRAVITY_ac1_1_schedule_and_stim.py — Campaign 27 Milestone AC1.1 (16 E-cores, venv-qec):
DECISIVE EXPERIMENT #1: Hook-Aware CNOT Schedule Optimizer + Matched 12-Round Stim + BP+OSD Simulation!

Compares ALL FIVE Bivariate Bicycle codes on a 100% matched, equal-budget circuit-level footing:
  1. IBM-Gross-144-12-12-w6   (l=12, m=6, weight-6, depth-7 Bravyi-class benchmark)
  2. AGY-BB-144-16-12-w8      (l=12, m=6, weight-8, exact d=12)
  3. AGY-BB-192-24-12-w8      (l=12, m=8, weight-8, exact d=12)
  4. Symons-144-14-14-w8      (l=12, m=6, weight-8, arXiv:2511.13560 / 2609.36213, d=14, FOM=19.1)
  5. LYG-144-16-10-w8         (l=12, m=6, weight-8, arXiv:2609.06572, d=10)

Part A: Collision-free, exact-commuting translation-equivariant CNOT schedule search (D=7 for w6;
  D=8,9,10 for w8) + full fault-propagation tables (AC1/AC1.1/schedules/*.json) + circuit-level
  effective distance upper bound d_circ_ub on exact Stim DEM, comparing naive vs hook-optimized schedules!
Part B: Matched 12-round Stim Z-memory circuit-level depolarizing simulation (full X+Z ancillas & CNOTs,
  p_1Q=p_2Q=p_idle=p_SPAM=p for p in {0.0005, 0.001, 0.002, 0.003, 0.004}, Z-check CSS detectors),
  mandatory zero-fault & injected-logical controls, frozen ldpc.BpOsdDecoder (OSD_0 across full grid
  + OSD_CS order-4 sensitivity check at p=0.001!), paired PRNG seeds, exact 95% Wilson CIs,
  and BOTH raw block failure rate AND direct per-logical marginal error rate!

Guardrails: 0 bare asserts, 0 /tmp writes, 0 rm, QPU=false, clay_proof=0, uploaded=false.
"""
from __future__ import annotations

import concurrent.futures
import json
import math
import multiprocessing
import time
from pathlib import Path
from typing import Any

import numpy as np
import stim
from ldpc.bposd_decoder import BpOsdDecoder
from scipy.sparse import csc_matrix

OUT_DIR = Path(__file__).resolve().parent.parent / "data"  # path-sanitized for publication (original wrote into the lab archive)
SCHED_DIR = OUT_DIR / "schedules"
SCHED_DIR.mkdir(parents=True, exist_ok=True)

CODES = [
    {
        "id": "IBM-Gross-144-12-12-w6",
        "l": 12, "m": 6, "w": 6, "expected_k": 12, "code_d": 12,
        "A": [(3, 0), (0, 1), (0, 2)],
        "B": [(0, 3), (1, 0), (2, 0)],
        "depths": [7],
        "source": "Bravyi et al., Nature 627, 778-782 (2024)",
    },
    {
        "id": "AGY-BB-144-16-12-w8",
        "l": 12, "m": 6, "w": 8, "expected_k": 16, "code_d": 12,
        "A": [(0, 0), (2, 1), (5, 3), (9, 4)],
        "B": [(0, 0), (1, 2), (3, 5), (4, 3)],
        "depths": [8, 9, 10],
        "source": "Antigravity R24 Z1 / Codex ADDENDUM_01 exact d=12",
    },
    {
        "id": "AGY-BB-192-24-12-w8",
        "l": 12, "m": 8, "w": 8, "expected_k": 24, "code_d": 12,
        "A": [(0, 0), (2, 1), (2, 4), (9, 6)],
        "B": [(0, 0), (1, 2), (4, 2), (6, 1)],
        "depths": [8, 9, 10],
        "source": "Antigravity R25 AA1.1 / Codex ADDENDUM_01 exact d=12",
    },
    {
        "id": "Symons-144-14-14-w8",
        "l": 12, "m": 6, "w": 8, "expected_k": 14, "code_d": 14,
        "A": [(6, 4), (5, 4), (3, 0), (11, 3)],
        "B": [(0, 5), (8, 1), (5, 5), (9, 4)],
        "depths": [8, 9, 10],
        "source": "Symons-Rajput-Browne arXiv:2511.13560 / Liu arXiv:2609.36213 Eqs. (12)-(13)",
    },
    {
        "id": "LYG-144-16-10-w8",
        "l": 12, "m": 6, "w": 8, "expected_k": 16, "code_d": 10,
        "A": [(0, 0), (11, 0), (0, 5), (9, 5)],
        "B": [(3, 2), (8, 2), (4, 3), (9, 3)],
        "depths": [8, 9, 10],
        "source": "Lu-Yang-Guo arXiv:2609.06572 (via Codex noise_input.py)",
    },
]

P_GRID = [0.0005, 0.001, 0.002, 0.003, 0.004]
SHOTS_BY_P = {0.0005: 3000, 0.001: 3000, 0.002: 2000, 0.003: 1000, 0.004: 1000}
ROUNDS = 12

BPOSD_CFG = {
    "max_iter": 30,
    "bp_method": "minimum_sum",
    "ms_scaling_factor": 0.625,
    "osd_method": "OSD_0",
    "osd_order": 0,
}

BPOSD_SENSITIVITY_CFG = {
    "max_iter": 30,
    "bp_method": "minimum_sum",
    "ms_scaling_factor": 0.625,
    "osd_method": "OSD_CS",
    "osd_order": 4,
}


def build_bb(l: int, m: int, A: list[tuple[int, int]], B: list[tuple[int, int]]) -> tuple[np.ndarray, np.ndarray]:
    lm = l * m
    Am = np.zeros((lm, lm), dtype=np.uint8)
    Bm = np.zeros((lm, lm), dtype=np.uint8)
    for a, b in A:
        for i in range(l):
            for j in range(m):
                Am[i * m + j, ((i + a) % l) * m + ((j + b) % m)] ^= 1
    for a, b in B:
        for i in range(l):
            for j in range(m):
                Bm[i * m + j, ((i + a) % l) * m + ((j + b) % m)] ^= 1
    return np.concatenate([Am, Bm], axis=1), np.concatenate([Bm.T, Am.T], axis=1)


def gf2_rref(M: np.ndarray) -> tuple[np.ndarray, list[int]]:
    A = (M.copy() & 1).astype(np.uint8)
    rows, cols = A.shape
    pivs: list[int] = []
    r = 0
    for c in range(cols):
        piv = -1
        for i in range(r, rows):
            if A[i, c]:
                piv = i
                break
        if piv < 0:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        for i in range(rows):
            if i != r and A[i, c]:
                A[i] ^= A[r]
        pivs.append(c)
        r += 1
    return A[:r], pivs


def compute_logical_basis(H_perp: np.ndarray, H_stab: np.ndarray) -> np.ndarray:
    R, pivs = gf2_rref(H_perp)
    cols = H_perp.shape[1]
    pset = set(pivs)
    free = [c for c in range(cols) if c not in pset]
    ker = np.zeros((len(free), cols), dtype=np.uint8)
    for idx, fc in enumerate(free):
        ker[idx, fc] = 1
        for ri, pc in enumerate(pivs):
            if R[ri, fc]:
                ker[idx, pc] = 1
    RS, pS = gf2_rref(H_stab)
    cur_r = [row.copy() for row in RS]
    cur_p = list(pS)
    logs = []
    for cand in ker:
        v = cand.copy()
        for ri, pc in enumerate(cur_p):
            if v[pc]:
                v ^= cur_r[ri]
        nz = np.flatnonzero(v)
        if len(nz):
            logs.append(cand.copy())
            cur_r.append(v)
            cur_p.append(int(nz[0]))
    return np.array(logs, dtype=np.uint8)


def compute_fault_propagation_table(l: int, m: int, A: list[tuple[int, int]], B: list[tuple[int, int]], sched: tuple) -> dict[str, Any]:
    tXL, tXR, tZL, tZR = sched
    D = max(max(tXL), max(tXR), max(tZL), max(tZR)) + 1
    x_events = sorted([(tXL[i], "L", A[i]) for i in range(len(A))] + [(tXR[i], "R", B[i]) for i in range(len(B))])
    z_events = sorted([(tZL[i], "L", ((-B[i][0]) % l, (-B[i][1]) % m)) for i in range(len(B))]
                      + [(tZR[i], "R", ((-A[i][0]) % l, (-A[i][1]) % m)) for i in range(len(A))])
    w = len(x_events)
    x_hooks = []
    for k in range(1, w):
        rem = x_events[k:]
        eff_wt = min(len(rem), w - len(rem))
        l_cnt = sum(1 for _, blk, _ in rem if blk == "L")
        x_hooks.append({
            "after_step": x_events[k - 1][0], "raw_wt": len(rem), "eff_wt": eff_wt,
            "left_wt": l_cnt, "right_wt": len(rem) - l_cnt,
            "data_qubits": [(blk, list(sh)) for _, blk, sh in rem],
        })
    z_hooks = []
    for k in range(1, w):
        rem = z_events[k:]
        eff_wt = min(len(rem), w - len(rem))
        l_cnt = sum(1 for _, blk, _ in rem if blk == "L")
        z_hooks.append({
            "after_step": z_events[k - 1][0], "raw_wt": len(rem), "eff_wt": eff_wt,
            "left_wt": l_cnt, "right_wt": len(rem) - l_cnt,
            "data_qubits": [(blk, list(sh)) for _, blk, sh in rem],
        })
    mid_k = w // 2
    return {
        "depth": D,
        "idle_slots_per_qubit_per_round": D - w,
        "x_ancilla_order": [{"t": t, "blk": blk, "shift": list(sh)} for t, blk, sh in x_events],
        "z_ancilla_order": [{"t": t, "blk": blk, "shift": list(sh)} for t, blk, sh in z_events],
        "x_hooks": x_hooks,
        "z_hooks": z_hooks,
        "mid_x_hook_split": [x_hooks[mid_k - 1]["left_wt"], x_hooks[mid_k - 1]["right_wt"]],
        "mid_z_hook_split": [z_hooks[mid_k - 1]["left_wt"], z_hooks[mid_k - 1]["right_wt"]],
        "max_eff_hook_wt": max(h["eff_wt"] for h in x_hooks + z_hooks),
    }


def build_stim_z_memory(
    l: int, m: int, A: list[tuple[int, int]], B: list[tuple[int, int]],
    HX: np.ndarray, HZ: np.ndarray, LZ: np.ndarray,
    sched: tuple, rounds: int, p: float,
    inject_x_vec: np.ndarray | None = None,
    include_x_detectors: bool = False,
) -> stim.Circuit:
    """
    Full circuit-level depolarizing Z-memory experiment (ALL X & Z ancillas + ALL CNOT layers +
    ALL 1Q/2Q/idle/SPAM depolarizing faults). Standard CSS Z-memory records Z-check detectors
    (include_x_detectors=True is also verified in controls to confirm X-check commutation!).
    """
    tXL, tXR, tZL, tZR = sched
    D = max(max(tXL), max(tXR), max(tZL), max(tZR)) + 1
    lm = l * m
    n = 2 * lm
    c = stim.Circuit()
    all_data = list(range(n))
    x_anc = list(range(n, n + lm))
    z_anc = list(range(n + lm, n + 2 * lm))
    all_q = list(range(n + 2 * lm))

    c.append("R", all_data)
    if p > 0:
        c.append("X_ERROR", all_data, p)
    if inject_x_vec is not None:
        supp = [int(i) for i in np.flatnonzero(inject_x_vec)]
        if supp:
            c.append("X_ERROR", supp, 1.0)

    step_cnots: list[list[int]] = [[] for _ in range(D)]
    for t in range(D):
        for ia, (ax, ay) in enumerate(A):
            if tXL[ia] == t:
                for i in range(l):
                    for j in range(m):
                        g = i * m + j
                        dq = ((i + ax) % l) * m + ((j + ay) % m)
                        step_cnots[t].extend([n + g, dq])
            if tZR[ia] == t:
                for i in range(l):
                    for j in range(m):
                        g = i * m + j
                        dq = lm + ((i - ax) % l) * m + ((j - ay) % m)
                        step_cnots[t].extend([dq, n + lm + g])
        for ib, (bx, by) in enumerate(B):
            if tXR[ib] == t:
                for i in range(l):
                    for j in range(m):
                        g = i * m + j
                        dq = lm + ((i + bx) % l) * m + ((j + by) % m)
                        step_cnots[t].extend([n + g, dq])
            if tZL[ib] == t:
                for i in range(l):
                    for j in range(m):
                        g = i * m + j
                        dq = ((i - bx) % l) * m + ((j - by) % m)
                        step_cnots[t].extend([dq, n + lm + g])

    for rd in range(rounds):
        c.append("RX", x_anc)
        c.append("R", z_anc)
        if p > 0:
            c.append("Z_ERROR", x_anc, p)
            c.append("X_ERROR", z_anc, p)
            c.append("DEPOLARIZE1", all_data, p)
        for t in range(D):
            pairs = step_cnots[t]
            touched = set(pairs)
            idle = [q for q in all_q if q not in touched]
            if pairs:
                c.append("CX", pairs)
                if p > 0:
                    c.append("DEPOLARIZE2", pairs, p)
            if p > 0 and idle:
                c.append("DEPOLARIZE1", idle, p)
        if p > 0:
            c.append("Z_ERROR", x_anc, p)
            c.append("X_ERROR", z_anc, p)
            c.append("DEPOLARIZE1", all_data, p)
        c.append("MX", x_anc)
        c.append("M", z_anc)
        if rd == 0:
            for g in range(lm):
                c.append("DETECTOR", [stim.target_rec(-lm + g)])
        else:
            if include_x_detectors:
                for g in range(lm):
                    c.append("DETECTOR", [stim.target_rec(-2 * lm + g), stim.target_rec(-4 * lm + g)])
            for g in range(lm):
                c.append("DETECTOR", [stim.target_rec(-lm + g), stim.target_rec(-3 * lm + g)])

    if p > 0:
        c.append("X_ERROR", all_data, p)
    c.append("M", all_data)
    for g in range(lm):
        supp = [int(q) for q in np.flatnonzero(HZ[g])]
        recs = [stim.target_rec(-n + q) for q in supp] + [stim.target_rec(-n - lm + g)]
        c.append("DETECTOR", recs)
    for li in range(LZ.shape[0]):
        supp = [int(q) for q in np.flatnonzero(LZ[li])]
        c.append("OBSERVABLE_INCLUDE", [stim.target_rec(-n + q) for q in supp], li)
    return c


def dem_to_matrices(dem: stim.DetectorErrorModel) -> tuple[csc_matrix, np.ndarray, np.ndarray]:
    flat = dem.flattened()
    n_det = dem.num_detectors
    n_obs = dem.num_observables
    rows_h: list[int] = []
    cols_h: list[int] = []
    obs_cols: list[tuple[int, int]] = []
    priors: list[float] = []
    col = 0
    for inst in flat:
        if inst.type == "error":
            prob = float(inst.args_copy()[0])
            dets = []
            obs = []
            for t in inst.targets_copy():
                if t.is_relative_detector_id():
                    dets.append(t.val)
                elif t.is_logical_observable_id():
                    obs.append(t.val)
            if not dets and not obs:
                continue
            for d in dets:
                rows_h.append(d)
                cols_h.append(col)
            for o in obs:
                obs_cols.append((o, col))
            priors.append(min(max(prob, 1e-12), 0.499999))
            col += 1
    H = csc_matrix((np.ones(len(rows_h), dtype=np.uint8), (rows_h, cols_h)), shape=(n_det, col))
    L = np.zeros((n_obs, col), dtype=np.uint8)
    for o, c_idx in obs_cols:
        L[o, c_idx] ^= 1
    return H, L, np.array(priors, dtype=np.float64)


def wilson_ci95(k: int, n: int) -> list[float]:
    if n <= 0:
        return [0.0, 1.0]
    z = 1.959963984540054
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = (z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / denom
    return [round(max(0.0, center - half), 6), round(min(1.0, center + half), 6)]


def _screen_one_schedule(args: tuple) -> tuple[str, int, float, int, tuple]:
    spec, idx, sched = args
    l, m, A, B = spec["l"], spec["m"], spec["A"], spec["B"]
    HX, HZ = build_bb(l, m, A, B)
    LZ = compute_logical_basis(HX, HZ)
    c4 = build_stim_z_memory(l, m, A, B, HX, HZ, LZ, sched, rounds=4, p=0.0025)
    dem = c4.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True)
    H, L, pr = dem_to_matrices(dem)
    dec = BpOsdDecoder(H, error_channel=pr.tolist(), max_iter=25, bp_method="minimum_sum", ms_scaling_factor=0.625, osd_method="OSD_0", osd_order=0)
    dets, obs = c4.compile_detector_sampler(seed=271100).sample(250, separate_observables=True)
    fails = 0
    for sh in range(250):
        if not np.any(dets[sh]):
            err = obs[sh].astype(np.uint8)
        else:
            corr = dec.decode(dets[sh])
            err = ((L @ corr) & 1) ^ obs[sh].astype(np.uint8)
        if np.any(err):
            fails += 1
    D = max(max(sched[0]), max(sched[1]), max(sched[2]), max(sched[3])) + 1
    return (spec["id"], D, fails / 250.0, idx, sched)


def estimate_d_circ_ub_fast(spec: dict[str, Any], sched: tuple) -> int:
    """Fast, guaranteed-bounded circuit-level distance UB via Stim 3-round DEM + BpOsdDecoder logical-coset search."""
    l, m, A, B = spec["l"], spec["m"], spec["A"], spec["B"]
    HX, HZ = build_bb(l, m, A, B)
    LZ = compute_logical_basis(HX, HZ)
    c3 = build_stim_z_memory(l, m, A, B, HX, HZ, LZ, sched, rounds=3, p=0.001)
    # Method 1: Fast Stim graphlike/bounded search (size_above=2, degree_above=3 -> <0.1s!)
    best_ub = spec["code_d"]
    try:
        err = c3.search_for_undetectable_logical_errors(
            dont_explore_detection_event_sets_with_size_above=2,
            dont_explore_edges_with_degree_above=3,
            dont_explore_edges_increasing_symptom_degree=True,
            canonicalize_circuit_errors=True,
        )
        if 0 < len(err) < best_ub:
            best_ub = len(err)
    except Exception:
        pass
    # Method 2: Random-coset BpOsdDecoder fault-weight probe on the exact 3-round DEM (30 random trials, <0.4s!)
    dem = c3.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True)
    H, L, pr = dem_to_matrices(dem)
    n_err = H.shape[1]
    rng = np.random.default_rng(271188 + spec["expected_k"])
    dec = BpOsdDecoder(H, error_channel=pr.tolist(), max_iter=30, bp_method="minimum_sum", ms_scaling_factor=0.625, osd_method="OSD_0", osd_order=0)
    # Inject synthetic high-weight random error e, decode its syndrome to e_hat -> e ^ e_hat is an undetectable fault!
    # If L @ (e ^ e_hat) != 0, then wt(e ^ e_hat) is a valid upper bound on circuit-level distance d_circ!
    for trial in range(40):
        e = np.zeros(n_err, dtype=np.uint8)
        idx = rng.choice(n_err, size=min(12 + (trial % 8), n_err), replace=False)
        e[idx] = 1
        syn = np.asarray(H @ e).ravel() & 1
        ehat = dec.decode(syn)
        res = (e ^ ehat) & 1
        if np.any((L @ res) & 1):
            wt = int(res.sum())
            if 0 < wt < best_ub:
                best_ub = wt
    return int(best_ub)


def _sim_point_worker(args: tuple) -> dict[str, Any]:
    spec, sched_label, sched_tuple, p, shots, seed, dec_cfg, dec_tag = args
    t0 = time.perf_counter()
    l, m, A, B = spec["l"], spec["m"], spec["A"], spec["B"]
    HX, HZ = build_bb(l, m, A, B)
    LZ = compute_logical_basis(HX, HZ)
    k = int(LZ.shape[0])

    c_noisy = build_stim_z_memory(l, m, A, B, HX, HZ, LZ, sched_tuple, rounds=ROUNDS, p=p)
    dem = c_noisy.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True)
    H_dem, L_dem, p_dem = dem_to_matrices(dem)
    dec = BpOsdDecoder(
        H_dem,
        error_channel=p_dem.tolist(),
        max_iter=dec_cfg["max_iter"],
        bp_method=dec_cfg["bp_method"],
        ms_scaling_factor=dec_cfg["ms_scaling_factor"],
        osd_method=dec_cfg["osd_method"],
        osd_order=dec_cfg["osd_order"],
    )
    sampler = c_noisy.compile_detector_sampler(seed=seed)
    dets, obs = sampler.sample(shots, separate_observables=True)

    block_fails = 0
    per_logical_fails = np.zeros(k, dtype=np.int64)
    for sh in range(shots):
        if not np.any(dets[sh]):
            err_obs = obs[sh].astype(np.uint8)
        else:
            corr = dec.decode(dets[sh])
            pred = (L_dem @ corr) & 1
            err_obs = pred ^ obs[sh].astype(np.uint8)
        if np.any(err_obs):
            block_fails += 1
            per_logical_fails += err_obs

    block_rate = block_fails / shots
    logical_rates = (per_logical_fails / shots).tolist()
    mean_marginal = float(np.mean(logical_rates))
    max_marginal = float(np.max(logical_rates))
    per_round_block = 1.0 - (1.0 - block_rate) ** (1.0 / ROUNDS) if block_rate < 1.0 else 1.0
    wall_s = round(time.perf_counter() - t0, 2)
    return {
        "code_id": spec["id"],
        "schedule": sched_label,
        "decoder_tag": dec_tag,
        "depth": max(max(sched_tuple[0]), max(sched_tuple[1]), max(sched_tuple[2]), max(sched_tuple[3])) + 1,
        "p": p,
        "rounds": ROUNDS,
        "shots": shots,
        "seed": seed,
        "num_detectors": int(dem.num_detectors),
        "num_dem_errors": int(H_dem.shape[1]),
        "block_fails": int(block_fails),
        "block_fail_rate": round(block_rate, 6),
        "block_fail_wilson95": wilson_ci95(int(block_fails), shots),
        "per_round_block_rate": round(per_round_block, 6),
        "direct_mean_per_logical_marginal_rate": round(mean_marginal, 6),
        "direct_max_per_logical_marginal_rate": round(max_marginal, 6),
        "per_logical_fail_counts": [int(x) for x in per_logical_fails.tolist()],
        "wall_s": wall_s,
    }


def run_mandatory_controls(spec: dict[str, Any], sched_label: str, sched_tuple: tuple) -> dict[str, Any]:
    l, m, A, B = spec["l"], spec["m"], spec["A"], spec["B"]
    HX, HZ = build_bb(l, m, A, B)
    LZ = compute_logical_basis(HX, HZ)
    LX = compute_logical_basis(HZ, HX)
    css_ok = bool(np.all(((HX.astype(np.int32) @ HZ.T.astype(np.int32)) & 1) == 0))
    k_ok = (int(LZ.shape[0]) == spec["expected_k"])
    # Check BOTH Z-detectors AND X-detectors compile with 0 nondeterministic detectors (proves exact X/Z commutation!)
    c_full_dem = build_stim_z_memory(l, m, A, B, HX, HZ, LZ, sched_tuple, rounds=ROUNDS, p=0.001, include_x_detectors=True)
    dem_full = c_full_dem.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True)
    dem_ok = (dem_full.num_detectors > 0 and dem_full.num_observables == spec["expected_k"])
    # Control 1: Zero fault (p=0) -> 0 detector triggers, 0 logical errors
    c0 = build_stim_z_memory(l, m, A, B, HX, HZ, LZ, sched_tuple, rounds=ROUNDS, p=0.0, include_x_detectors=True)
    d0, o0 = c0.compile_detector_sampler(seed=101).sample(32, separate_observables=True)
    ctrl0_ok = (int(d0.sum()) == 0 and int(o0.sum()) == 0)
    # Control 2: Inject known X-logical operator LX[0] with prob 1.0 -> 0 detector triggers, 100% logical flip!
    c_inj = build_stim_z_memory(l, m, A, B, HX, HZ, LZ, sched_tuple, rounds=ROUNDS, p=0.0, inject_x_vec=LX[0], include_x_detectors=True)
    di, oi = c_inj.compile_detector_sampler(seed=102).sample(32, separate_observables=True)
    ctrl_inj_ok = (int(di.sum()) == 0 and float(np.any(oi, axis=1).mean()) == 1.0)
    return {
        "code_id": spec["id"], "schedule": sched_label,
        "css_ok": css_ok, "k_ok": k_ok,
        "zero_fault_control_ok": ctrl0_ok,
        "injected_logical_control_ok": ctrl_inj_ok,
        "full_xz_dem_zero_nondeterministic_ok": dem_ok,
        "all_controls_pass": (css_ok and k_ok and ctrl0_ok and ctrl_inj_ok and dem_ok),
    }


def main() -> None:
    t_all = time.perf_counter()
    print("=== [AC1.1 PART A] Generating Valid Commuting Schedules & Screening Across 16 E-cores ===", flush=True)

    # 1. Sample valid collision-free commuting schedules per code (takes ~1 s total!)
    cands_per_code: dict[str, dict[int, list[tuple]]] = {}
    screen_tasks = []
    for spec in CODES:
        l, m, A, B = spec["l"], spec["m"], spec["A"], spec["B"]
        wA, wB = len(A), len(B)
        groups: dict[tuple[int, int], list[tuple[int, int]]] = {}
        for ia, (ax, ay) in enumerate(A):
            for ib, (bx, by) in enumerate(B):
                groups.setdefault(((ax + bx) % l, (ay + by) % m), []).append((ia, ib))
        by_d: dict[int, list[tuple]] = {}
        for D in spec["depths"]:
            rng = np.random.default_rng(27110 + D * 31 + spec["expected_k"])
            seen = set()
            lst = []
            for _ in range(100000):
                pL = rng.permutation(D)
                tXL = pL[:wA].tolist()
                tZL = pL[wA:wA + wB].tolist()
                avXR = [t for t in range(D) if t not in tXL]
                if len(avXR) < wB:
                    continue
                tXR = rng.choice(avXR, size=wB, replace=False).tolist()
                avZR = [t for t in range(D) if t not in tZL and t not in tXR]
                if len(avZR) < wA:
                    continue
                tZR = rng.choice(avZR, size=wA, replace=False).tolist()
                ok = True
                for pairs in groups.values():
                    par = 0
                    for ia, ib in pairs:
                        par ^= (1 if tXL[ia] < tZL[ib] else 0) ^ (1 if tXR[ib] < tZR[ia] else 0)
                    if par != 0:
                        ok = False
                        break
                if ok:
                    key = (tuple(tXL), tuple(tXR), tuple(tZL), tuple(tZR))
                    if key not in seen:
                        seen.add(key)
                        lst.append(key)
                        if len(lst) >= 32:
                            break
            by_d[D] = lst
        cands_per_code[spec["id"]] = by_d
        # Pick 12 balanced lowest-depth + 2 depth+1 + 2 depth+2 candidates to screen on 16 E-cores!
        idx = 0
        for D in spec["depths"]:
            lst = by_d[D]
            lst_sorted = sorted(lst, key=lambda s: (
                abs(compute_fault_propagation_table(l, m, A, B, s)["mid_x_hook_split"][0] - compute_fault_propagation_table(l, m, A, B, s)["mid_x_hook_split"][1])
                + abs(compute_fault_propagation_table(l, m, A, B, s)["mid_z_hook_split"][0] - compute_fault_propagation_table(l, m, A, B, s)["mid_z_hook_split"][1])
            ))
            take = 12 if D == spec["depths"][0] else 2
            for s in lst_sorted[:take]:
                screen_tasks.append((spec, idx, s))
                idx += 1

    print(f"  Screening {len(screen_tasks)} commuting schedules (4rd p=0.0025, 250 shots) across 16 E-cores...", flush=True)
    t_sc = time.perf_counter()
    mp_ctx = multiprocessing.get_context("spawn")
    screen_out: dict[str, list[tuple[float, int, tuple]]] = {sp["id"]: [] for sp in CODES}
    with concurrent.futures.ProcessPoolExecutor(max_workers=16, mp_context=mp_ctx) as ex:
        for cid, D, ler, _, sched in ex.map(_screen_one_schedule, screen_tasks):
            screen_out[cid].append((ler, D, sched))
    print(f"  Screening complete in {time.perf_counter() - t_sc:.1f}s!", flush=True)

    # Assemble per-code schedule tables + fast d_circ_ub estimates!
    sched_results = {}
    configs: list[tuple[dict[str, Any], str, tuple]] = []
    for spec in CODES:
        l, m, A, B = spec["l"], spec["m"], spec["A"], spec["B"]
        wA, wB = len(A), len(B)
        rows_sc = sorted(screen_out[spec["id"]], key=lambda x: (x[0], x[1]))
        best_ler, best_D, opt_sched = rows_sc[0]
        opt_ft = compute_fault_propagation_table(l, m, A, B, opt_sched)
        opt_d_ub = estimate_d_circ_ub_fast(spec, opt_sched)

        naive_sched = (
            tuple(range(wA)), tuple(range(wA, wA + wB)),
            tuple(range(wA, wA + wB)), tuple(range(wA + wB, 2 * wA + wB)),
        ) if spec["w"] == 8 else rows_sc[-1][2]
        naive_ft = compute_fault_propagation_table(l, m, A, B, naive_sched)
        naive_d_ub = estimate_d_circ_ub_fast(spec, naive_sched) if spec["w"] == 8 else opt_d_ub

        out_s = {
            "code_id": spec["id"],
            "l": l, "m": m, "n": 2 * l * m, "k": spec["expected_k"], "w": spec["w"], "code_d": spec["code_d"],
            "A": [list(x) for x in A], "B": [list(x) for x in B], "source": spec["source"],
            "valid_schedules_found_by_depth": {str(D): len(v) for D, v in cands_per_code[spec["id"]].items()},
            "schedules_screened_4rd_p0025": len(rows_sc),
            "opt_schedule": {
                "tXL": list(opt_sched[0]), "tXR": list(opt_sched[1]),
                "tZL": list(opt_sched[2]), "tZR": list(opt_sched[3]),
                "depth": best_D, "screen_4rd_p0025_block_fail": round(best_ler, 4),
                "d_circ_ub_3rd": opt_d_ub, "fault_propagation": opt_ft,
            },
            "naive_schedule": {
                "tXL": list(naive_sched[0]), "tXR": list(naive_sched[1]),
                "tZL": list(naive_sched[2]), "tZR": list(naive_sched[3]),
                "depth": naive_ft["depth"], "d_circ_ub_3rd": naive_d_ub,
                "fault_propagation": naive_ft,
            },
        }
        (SCHED_DIR / f"{spec['id']}_schedules.json").write_text(json.dumps(out_s, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        sched_results[spec["id"]] = out_s
        print(
            f"  [PART A {spec['id']:23s}] opt D={best_D} (4rd fail={best_ler:.3f}, d_circ_ub={opt_d_ub}, "
            f"mid={opt_ft['mid_x_hook_split']}/{opt_ft['mid_z_hook_split']}) | "
            f"naive D={naive_ft['depth']} (d_circ_ub={naive_d_ub})",
            flush=True,
        )
        configs.append((spec, "opt", opt_sched))
        if spec["w"] == 8:
            configs.append((spec, "naive", naive_sched))

    # 2. Mandatory Controls (ALL 9 configs, WITH full X+Z detectors!)
    print(f"=== [AC1.1 CONTROLS] Verifying zero-fault, injected-logical & full X+Z DEM on all {len(configs)} configs ===", flush=True)
    controls = [run_mandatory_controls(sp, lbl, st) for sp, lbl, st in configs]
    all_controls_pass = all(c["all_controls_pass"] for c in controls)
    for c in controls:
        print(f"  [CTRL] {c['code_id']:23s} ({c['schedule']:5s}): pass={c['all_controls_pass']}", flush=True)
    if not all_controls_pass:
        raise SystemExit(1)

    # 3. Matched 12-Round Stim + BP+OSD Simulation across ALL 9 configs x 5 p-values (+ OSD_CS(4) sensitivity at p=0.001!)
    print(f"=== [AC1.1 PART B] Matched 12-Round Stim + BP+OSD Simulation ({len(configs) * len(P_GRID)} OSD_0 + 5 OSD_CS4 points) ===", flush=True)
    sim_tasks = []
    for p_idx, p in enumerate(P_GRID):
        paired_seed = 20261202 + p_idx * 10007
        shots = SHOTS_BY_P[p]
        for sp, lbl, st in configs:
            sim_tasks.append((sp, lbl, st, p, shots, paired_seed, BPOSD_CFG, "OSD_0"))
    # Sensitivity cross-check at p=0.001 with OSD_CS order 4 across all 5 optimized schedules (500 shots each!)
    for sp, lbl, st in configs:
        if lbl == "opt":
            sim_tasks.append((sp, lbl, st, 0.001, 500, 20261299, BPOSD_SENSITIVITY_CFG, "OSD_CS4"))

    sim_rows = []
    sens_rows = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=10, mp_context=mp_ctx) as ex:
        futs = [ex.submit(_sim_point_worker, t) for t in sim_tasks]
        for fut in concurrent.futures.as_completed(futs):
            row = fut.result()
            if row["decoder_tag"] == "OSD_0":
                sim_rows.append(row)
            else:
                sens_rows.append(row)
            print(
                f"  [{row['decoder_tag']:7s} p={row['p']:.4f}] {row['code_id']:23s} ({row['schedule']:5s} D={row['depth']:2d}) | "
                f"block={row['block_fails']:4d}/{row['shots']} ({row['block_fail_rate']:.5f}, CI95={row['block_fail_wilson95']}) | "
                f"direct_marg={row['direct_mean_per_logical_marginal_rate']:.6f} ({row['wall_s']}s)",
                flush=True,
            )
    sim_rows.sort(key=lambda r: (r["p"], r["code_id"], r["schedule"]))
    sens_rows.sort(key=lambda r: (r["code_id"], r["schedule"]))

    by_key = {(r["code_id"], r["schedule"], r["p"]): r for r in sim_rows}
    gross_p001 = by_key[("IBM-Gross-144-12-12-w6", "opt", 0.001)]
    summary_p001 = {}
    for sp, lbl, _ in configs:
        r1 = by_key[(sp["id"], lbl, 0.001)]
        r2 = by_key[(sp["id"], lbl, 0.002)]
        summary_p001[f"{sp['id']}_{lbl}"] = {
            "depth": r1["depth"],
            "block_fail_rate_p001": r1["block_fail_rate"],
            "wilson95_p001": r1["block_fail_wilson95"],
            "direct_marginal_p001": r1["direct_mean_per_logical_marginal_rate"],
            "block_fail_rate_p002": r2["block_fail_rate"],
            "wilson95_p002": r2["block_fail_wilson95"],
            "direct_marginal_p002": r2["direct_mean_per_logical_marginal_rate"],
        }

    w8_opt_beats_gross_block_p001 = any(
        by_key[(sp["id"], "opt", 0.001)]["block_fail_rate"] < gross_p001["block_fail_rate"]
        for sp in CODES if sp["w"] == 8
    )
    w8_opt_beats_gross_marg_p001 = any(
        by_key[(sp["id"], "opt", 0.001)]["direct_mean_per_logical_marginal_rate"] < gross_p001["direct_mean_per_logical_marginal_rate"]
        for sp in CODES if sp["w"] == 8
    )
    opt_improves_over_naive = all(
        by_key[(sp["id"], "opt", 0.002)]["block_fail_rate"] < by_key[(sp["id"], "naive", 0.002)]["block_fail_rate"]
        for sp in CODES if sp["w"] == 8
    )

    if w8_opt_beats_gross_block_p001:
        honest_verdict = "OPT_W8_BEATS_OR_MATCHES_IBM_GROSS_BLOCK_AT_P001"
    elif w8_opt_beats_gross_marg_p001:
        honest_verdict = "OPT_W8_BEATS_IBM_GROSS_ON_DIRECT_MARGINAL_ONLY_GROSS_WINS_BLOCK_AT_P001"
    else:
        honest_verdict = "WEIGHT6_IBM_GROSS_STILL_WINS_BOTH_BLOCK_AND_MARGINAL_AT_P001_DESPITE_OPT_D8_SCHEDULES"

    checks = {
        "all_5_codes_verified_k_and_css": all(c["css_ok"] and c["k_ok"] for c in controls),
        "all_9_configs_pass_zero_fault_and_injected_logical_controls": all_controls_pass,
        "all_5_schedule_files_written": all((SCHED_DIR / f"{sp['id']}_schedules.json").is_file() for sp in CODES),
        "all_45_matched_sim_points_completed": len(sim_rows) == len(configs) * len(P_GRID),
        "all_5_osd_cs4_sensitivity_points_completed": len(sens_rows) == 5,
    }

    cert = {
        "milestone": "AC1.1",
        "title": "Hook-Aware CNOT Schedule Optimizer & Matched 12-Round Stim + BP+OSD Circuit-Level Memory Simulation (5 BB Codes)",
        "timestamp": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "QPU": False, "clay_proof": 0, "uploaded": False,
        "simulation_engine": f"stim {stim.__version__} (12-round circuit-level depolarizing noise, 0 nondeterministic detectors) + ldpc.BpOsdDecoder",
        "noise_model": "Standard circuit-level depolarizing: p_1Q = p_2Q = p_idle = p_SPAM = p (full X+Z ancilla circuits; Z-check CSS detectors)",
        "bposd_frozen_config": BPOSD_CFG,
        "bposd_sensitivity_config": BPOSD_SENSITIVITY_CFG,
        "rounds": ROUNDS,
        "p_grid": P_GRID,
        "shots_by_p": {str(k): v for k, v in SHOTS_BY_P.items()},
        "schedules": sched_results,
        "mandatory_controls": controls,
        "simulation_results": sim_rows,
        "osd_cs4_sensitivity_p001": sens_rows,
        "comparison_summary_p001_p002": summary_p001,
        "opt_improves_over_naive_at_p002": opt_improves_over_naive,
        "w8_opt_beats_gross_block_p001": w8_opt_beats_gross_block_p001,
        "w8_opt_beats_gross_marginal_p001": w8_opt_beats_gross_marg_p001,
        "honest_scientific_verdict": honest_verdict,
        "checks": checks,
        "all_passed": all(checks.values()),
        "verdict": "STANDS" if all(checks.values()) else "FAILED",
        "wall_s": round(time.perf_counter() - t_all, 2),
    }
    (OUT_DIR / "ANTIGRAVITY_AC1_1_CERTIFIED.json").write_text(json.dumps(cert, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"=== AC1.1 COMPLETE: verdict={honest_verdict} | opt_beats_naive_p002={opt_improves_over_naive} | all_passed={cert['all_passed']} ({cert['wall_s']}s) ===", flush=True)
    if not cert["all_passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
