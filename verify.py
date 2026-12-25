#!/usr/bin/env python3
"""Pure Python 3 stdlib verifier for PC-1112 (PC-001112).

Independently recomputes all archive-audit statistics, barrier classifications,
persistence-window counts, coupling-regime metrics for the archived ensemble,
selected full discrete birth-death chains (including truncated i* > 800 cases),
and exact analytical theorems (3:2 elasticity, envelope theorem, overflow
stress test, and discrete-to-continuum Kramers/Zeldovich convergence) from
submission/raw_metrics.json.gz, cross-checking submission/summary.json.

Compatible with Python 3.6+ and produces byte-identical output across runs.
"""
import gzip
import json
import math
import os
import random
import sys


def logaddexp(a, b):
    if not math.isfinite(a):
        return b
    if not math.isfinite(b):
        return a
    if a < b:
        a, b = b, a
    d = b - a
    if d < -745.0:
        return a
    return a + math.log1p(math.exp(d))


def cbrt(x):
    if x >= 0.0:
        return x ** (1.0 / 3.0)
    return -((-x) ** (1.0 / 3.0))


def v_pot(cost, bend, dg, i):
    x = cbrt(float(i))
    return cost * x * x + bend * x - dg * float(i)


def analyze_barrier(cost, bend, dg, D, n0=800, n_max=100000):
    I_to = (cost ** 1.5) / dg if (dg > 0.0 and cost > 0.0) else math.inf
    if dg <= 0.0:
        return 4, 0.0, 0.0, -math.inf, math.inf, I_to, n0
    disc = cost * cost + 3.0 * dg * bend
    if disc < 0.0:
        logA = math.log(D)
        return 3, 0.0, 0.0, logA, -logA, I_to, n0
    sqd = math.sqrt(disc)
    xp = (cost + sqd) / (3.0 * dg)
    istar = xp * xp * xp
    wstar = cost * xp * xp + bend * xp - dg * istar
    fr = max(disc, 1e-300) ** 0.25
    wz = (3.0 * xp * xp) / fr
    pref = D * fr / (3.0 * math.sqrt(math.pi))
    logA = math.log(max(pref, 1e-300))
    logJ = logA - wstar
    I_cnt = wstar - logA
    if istar < 1.0:
        reg = 2
        n_ad = n0
    else:
        reg = 1 if istar > float(n0) else 0
        target = math.ceil(istar + 8.0 * wz + 16.0)
        n_ad = max(n0, min(n_max, int(target)))
    return reg, istar, wstar, logJ, I_cnt, I_to, n_ad


def eval_chain(cost, bend, dg, D, n, mode):
    logD = math.log(D)
    logS = -math.inf
    logtau = -math.inf
    loginvJ = -math.inf
    v = 0.0
    for i in range(n):
        vn = v_pot(cost, bend, dg, i + 1)
        dv = vn - v
        area = (float(i + 1)) ** (2.0 / 3.0)
        logk = logD + math.log(area)
        if mode == "sym":
            logk -= 0.5 * dv
        elif mode == "met":
            logk -= max(0.0, dv)
        logS = logaddexp(logS, -v)
        jt = v - logk
        loginvJ = logaddexp(loginvJ, jt)
        logtau = logaddexp(logtau, logS + jt)
        v = vn
    return logtau, -loginvJ


def ranks_avg(vals):
    m = len(vals)
    idx = sorted(range(m), key=lambda i: vals[i])
    r = [0.0] * m
    i = 0
    while i < m:
        j = i
        while j + 1 < m and vals[idx[j + 1]] == vals[idx[i]]:
            j += 1
        avg = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            r[idx[k]] = avg
        i = j + 1
    return r


def spearman(a, b):
    ra = ranks_avg(a)
    rb = ranks_avg(b)
    m = len(a)
    ma = sum(ra) / m
    mb = sum(rb) / m
    num = 0.0
    da = 0.0
    db = 0.0
    for i in range(m):
        xa = ra[i] - ma
        xb = rb[i] - mb
        num += xa * xb
        da += xa * xa
        db += xb * xb
    if da <= 0.0 or db <= 0.0:
        return 0.0
    return num / math.sqrt(da * db)


def auroc(scores, labels):
    wins = 0.0
    pairs = 0.0
    pos = [scores[i] for i in range(len(scores)) if labels[i] == 1]
    neg = [scores[i] for i in range(len(scores)) if labels[i] == 0]
    for p in pos:
        for q in neg:
            pairs += 1.0
            if p > q:
                wins += 1.0
            elif p == q:
                wins += 0.5
    return wins / pairs if pairs > 0.0 else 0.5


def argmax_idx(seq):
    bi = 0
    bv = seq[0]
    for i in range(1, len(seq)):
        if seq[i] > bv:
            bv = seq[i]
            bi = i
    return bi


def close(a, b, tol):
    return math.isfinite(a) and math.isfinite(b) and abs(a - b) <= tol


def run_checks(raw_path, summary_path):
    with gzip.open(raw_path, "rb") as gf:
        raw = json.loads(gf.read().decode("utf-8"))
    with open(summary_path, "r") as sf:
        summ = json.load(sf)

    checks = []

    def check(name, cond, detail):
        checks.append((name, bool(cond), detail))
        if not cond:
            print("FAIL: {0} ({1})".format(name, detail))

    # 1. Schema and completeness
    rows = raw["candidates"]
    expected_cols = [
        "sh", "rep", "j", "g", "delta", "bend", "dg", "dist",
        "log_mfpt_800", "log_mfpt_adapt", "log_jss_800", "log_jss_adapt",
        "log_jss_sym", "log_jss_met", "log_j_cnt", "I_cnt", "I_to",
        "i_star", "w_star", "regime", "n_adapt",
    ]
    check("schema_problem_id", raw.get("problem_id") == "PC-1112" and raw.get("fam32_branch") == "cluster_else",
          "problem_id={0} branch={1}".format(raw.get("problem_id"), raw.get("fam32_branch")))
    check("schema_columns", raw.get("columns") == expected_cols, "n_cols={0}".format(len(raw.get("columns", []))))
    check("schema_row_count", len(rows) == 40960, "rows={0}".format(len(rows)))
    all_finite = all(len(r) == 21 and all(isinstance(v, (int, float)) and math.isfinite(v) for v in r) for r in rows)
    check("all_values_finite", all_finite, "40960x21 finite check")
    if not all_finite or len(rows) != 40960:
        return checks

    # 2. Exact analytical barrier check across ALL 40,960 candidates
    max_istar_err = 0.0
    max_wstar_err = 0.0
    max_logj_cnt_err = 0.0
    max_icnt_err = 0.0
    max_ito_err = 0.0
    reg_mismatch = 0
    nad_mismatch = 0
    v800_min = math.inf
    v800_max = -math.inf
    max_i_star = 0.0

    for c in rows:
        g, bend, dg, dist = c[3], c[5], c[6], c[7]
        cost = g * (0.5 + dist)
        D = math.exp(-3.0 * dist)
        reg, istar, wstar, logJ_c, I_cnt, I_to, n_ad = analyze_barrier(cost, bend, dg, D)
        if reg != c[19]:
            reg_mismatch += 1
        if n_ad != c[20]:
            nad_mismatch += 1
        max_istar_err = max(max_istar_err, abs(istar - c[17]))
        max_wstar_err = max(max_wstar_err, abs(wstar - c[18]))
        max_logj_cnt_err = max(max_logj_cnt_err, abs(logJ_c - c[14]))
        max_icnt_err = max(max_icnt_err, abs(I_cnt - c[15]))
        max_ito_err = max(max_ito_err, abs(I_to - c[16]))
        v800 = v_pot(cost, bend, dg, 800)
        if v800 < v800_min:
            v800_min = v800
        if v800 > v800_max:
            v800_max = v800
        if istar > max_i_star:
            max_i_star = istar

    check("barrier_regime_exact_40960", reg_mismatch == 0 and nad_mismatch == 0,
          "reg_mm={0} nad_mm={1}".format(reg_mismatch, nad_mismatch))
    check("barrier_analytics_40960",
          max(max_istar_err, max_wstar_err, max_logj_cnt_err, max_icnt_err, max_ito_err) < 1e-10,
          "max_errs=({0:.2e},{1:.2e},{2:.2e},{3:.2e},{4:.2e})".format(
              max_istar_err, max_wstar_err, max_logj_cnt_err, max_icnt_err, max_ito_err))

    # 3. Full discrete birth-death chain replay on 12 diverse candidates (incl. 4 truncated gt800)
    picked = []
    for sh in range(4):
        picked.append(sh * 256 * 40 + 0)       # first candidate per shard
        picked.append(sh * 256 * 40 + 40 + 17) # interior/misc candidate
    trunc_indices = [idx for idx, c in enumerate(rows) if c[19] == 1]
    for k in [0, len(trunc_indices) // 3, (2 * len(trunc_indices)) // 3, len(trunc_indices) - 1]:
        picked.append(trunc_indices[k])
    max_chain_err = 0.0
    for idx in picked:
        c = rows[idx]
        g, bend, dg, dist, n_ad = c[3], c[5], c[6], c[7], c[20]
        cost = g * (0.5 + dist)
        D = math.exp(-3.0 * dist)
        m8, j8 = eval_chain(cost, bend, dg, D, 800, "bd")
        ma, ja = eval_chain(cost, bend, dg, D, n_ad, "bd")
        _, js = eval_chain(cost, bend, dg, D, n_ad, "sym")
        _, jm = eval_chain(cost, bend, dg, D, n_ad, "met")
        errs = [abs(m8 - c[8]), abs(ma - c[9]), abs(j8 - c[10]), abs(ja - c[11]), abs(js - c[12]), abs(jm - c[13])]
        max_chain_err = max(max_chain_err, max(errs))
    check("discrete_chain_replay_12", max_chain_err < 1e-10,
          "n_checked={0} (incl 4 gt800) max_err={1:.2e}".format(len(picked), max_chain_err))

    # 4. Recompute all archive_audit counts and summary statistics
    au = summ["archive_audit"]
    reg_names = {0: "interior", 1: "gt800", 2: "sub1", 3: "neg_disc"}
    rc_all = {"interior": 0, "gt800": 0, "sub1": 0, "neg_disc": 0}
    trunc_sh = [0, 0, 0, 0]
    rc_fo = {"interior": 0, "gt800": 0, "sub1": 0, "neg_disc": 0}
    rc_fj = {"interior": 0, "gt800": 0, "sub1": 0, "neg_disc": 0}
    rc_lo = {"interior": 0, "gt800": 0, "sub1": 0, "neg_disc": 0}
    max_jo = [0.0] * 4
    max_jj = [0.0] * 4
    max_dj_all = 0.0
    max_dj_tr = 0.0
    max_dm_all = 0.0
    eq_lo_fo = eq_lo_fj = eq_lo_cn = eq_lo_to = 0
    ch_fo_j8 = ch_fo_ja = ch_fj_sy = ch_fj_me = ch_fj_cn = ch_fj_to = 0

    # Also recompute archive_uncorrelated row of coupling_regimes
    t_eh = t_d = t_to = t_cnt = t_mf = inv = wb = 0
    tb_eh = tb_d = tb_to = tb_cnt = inv_b = 0
    sp_eh = sp_d = sp_to = sp_cnt = 0.0
    aw_eh = aw_d = aw_to = aw_cnt = 0.0
    ah_eh = ah_d = ah_to = ah_cnt = 0.0
    dom_sum = 0.0

    for r in range(1024):
        sh = r // 256
        ch = rows[r * 40:(r + 1) * 40]
        for c in ch:
            rc_all[reg_names[c[19]]] += 1
            if c[19] == 1:
                trunc_sh[sh] += 1
            jo = math.exp(-c[8])
            jj = math.exp(c[11])
            if jo > max_jo[sh]:
                max_jo[sh] = jo
            if jj > max_jj[sh]:
                max_jj[sh] = jj
            dj = abs(c[11] - c[10])
            dm = abs(c[9] - c[8])
            if dj > max_dj_all:
                max_dj_all = dj
            if dm > max_dm_all:
                max_dm_all = dm
            if c[19] == 1 and dj > max_dj_tr:
                max_dj_tr = dj

        s_eh = [c[6] for c in ch]
        s_d = [-c[7] for c in ch]
        s_fo = [-c[8] for c in ch]
        s_ma = [-c[9] for c in ch]
        s_j8 = [c[10] for c in ch]
        s_ja = [c[11] for c in ch]
        s_sy = [c[12] for c in ch]
        s_me = [c[13] for c in ch]
        s_cn = [-c[15] for c in ch]
        s_to = [-c[16] for c in ch]

        lo = argmax_idx(s_eh)
        fo = argmax_idx(s_fo)
        ma = argmax_idx(s_ma)
        j8 = argmax_idx(s_j8)
        ja = argmax_idx(s_ja)
        sy = argmax_idx(s_sy)
        me = argmax_idx(s_me)
        cn = argmax_idx(s_cn)
        to = argmax_idx(s_to)
        di = argmax_idx(s_d)

        rc_fo[reg_names[ch[fo][19]]] += 1
        rc_fj[reg_names[ch[ja][19]]] += 1
        rc_lo[reg_names[ch[lo][19]]] += 1
        if lo == fo: eq_lo_fo += 1
        if lo == ja: eq_lo_fj += 1
        if lo == cn: eq_lo_cn += 1
        if lo == to: eq_lo_to += 1
        if fo != j8: ch_fo_j8 += 1
        if fo != ja: ch_fo_ja += 1
        if ja != sy: ch_fj_sy += 1
        if ja != me: ch_fj_me += 1
        if ja != cn: ch_fj_cn += 1
        if ja != to: ch_fj_to += 1

        if lo == ja: t_eh += 1
        if di == ja: t_d += 1
        if to == ja: t_to += 1
        if cn == ja: t_cnt += 1
        if ma == ja: t_mf += 1
        if lo != ja: inv += 1
        if ch[ja][19] in (2, 3): wb += 1

        bidx = [k for k in range(40) if ch[k][19] in (0, 1)]
        bw = max(bidx, key=lambda k: s_ja[k])
        if max(bidx, key=lambda k: s_eh[k]) == bw: tb_eh += 1
        if max(bidx, key=lambda k: s_d[k]) == bw: tb_d += 1
        if max(bidx, key=lambda k: s_to[k]) == bw: tb_to += 1
        if max(bidx, key=lambda k: s_cn[k]) == bw: tb_cnt += 1
        if max(bidx, key=lambda k: s_eh[k]) != bw: inv_b += 1

        logtot = -math.inf
        for v in s_ja:
            logtot = logaddexp(logtot, v)
        dom_sum += math.exp(s_ja[ja] - logtot)

        sp_eh += spearman(s_eh, s_ja)
        sp_d += spearman(s_d, s_ja)
        sp_to += spearman(s_to, s_ja)
        sp_cnt += spearman(s_cn, s_ja)

        yw = [1 if k == ja else 0 for k in range(40)]
        aw_eh += auroc(s_eh, yw)
        aw_d += auroc(s_d, yw)
        aw_to += auroc(s_to, yw)
        aw_cnt += auroc(s_cn, yw)

        sj = sorted(s_ja)
        med = 0.5 * (sj[19] + sj[20])
        yh = [1 if s_ja[k] > med else 0 for k in range(40)]
        ah_eh += auroc(s_eh, yh)
        ah_d += auroc(s_d, yh)
        ah_to += auroc(s_to, yh)
        ah_cnt += auroc(s_cn, yh)

    check("audit_regime_counts_all", rc_all == au["regime_counts_all"], str(rc_all))
    check("audit_truncated_by_shard", trunc_sh == au["truncated_by_shard"], str(trunc_sh))
    check("audit_regime_counts_fastest_orig", rc_fo == au["regime_counts_fastest_orig"], str(rc_fo))
    check("audit_regime_counts_fastest_jss", rc_fj == au["regime_counts_fastest_jss"], str(rc_fj))
    check("audit_regime_counts_lowest", rc_lo == au["regime_counts_lowest"], str(rc_lo))
    check("audit_extrema",
          close(v800_min, au["v800_min"], 1e-8) and close(v800_max, au["v800_max"], 1e-8) and close(max_i_star, au["max_i_star"], 1e-8),
          "v800=[{0:.3f},{1:.3f}] max_i*={2:.3f}".format(v800_min, v800_max, max_i_star))
    check("audit_max_J_by_shard",
          all(close(max_jo[s], au["max_J_orig_by_shard"][s], 1e-12) and close(max_jj[s], au["max_J_jss_by_shard"][s], 1e-12) for s in range(4)),
          "orig={0} jss={1}".format([round(x, 5) for x in max_jo], [round(x, 4) for x in max_jj]))
    check("audit_tail_trunc_shift",
          close(max_dj_all, au["max_abs_dlogJ_800_vs_adapt_all"], 1e-9)
          and close(max_dj_tr, au["max_abs_dlogJ_800_vs_adapt_gt800"], 1e-9)
          and close(max_dm_all, au["max_abs_dlogMFPT_800_vs_adapt_all"], 1e-9),
          "max_dlog={0:.4f}".format(max_dj_all))
    check("audit_lowest_eq_fastest",
          eq_lo_fo == au["lowest_eq_fastest_orig"] and eq_lo_fj == au["lowest_eq_fastest_jss"]
          and eq_lo_cn == au["lowest_eq_fastest_cnt"] and eq_lo_to == au["lowest_eq_fastest_to"],
          "({0},{1},{2},{3})".format(eq_lo_fo, eq_lo_fj, eq_lo_cn, eq_lo_to))
    fc = au["fastest_changes"]
    check("audit_fastest_changes",
          ch_fo_j8 == fc["mfpt800_to_jss800"] and ch_fo_ja == fc["mfpt800_to_jss_adapt"]
          and ch_fj_sy == fc["jss_bd_to_sym"] and ch_fj_me == fc["jss_bd_to_met"]
          and ch_fj_cn == fc["jss_adapt_to_Icnt"] and ch_fj_to == fc["jss_adapt_to_Ito"],
          "j8={0} ja={1} sy={2} me={3} cn={4} to={5}".format(ch_fo_j8, ch_fo_ja, ch_fj_sy, ch_fj_me, ch_fj_cn, ch_fj_to))

    # Compare archive_uncorrelated row of coupling_regimes
    ar_row = [x for x in summ["coupling_regimes"] if x["label"] == "archive_uncorrelated"][0]
    invN = 1.0 / 1024.0
    check("archive_regime_top1",
          close(t_eh * invN, ar_row["top1_ehull"], 1e-12) and close(t_d * invN, ar_row["top1_dist"], 1e-12)
          and close(t_to * invN, ar_row["top1_Ito"], 1e-12) and close(t_cnt * invN, ar_row["top1_Icnt"], 1e-12)
          and close(t_mf * invN, ar_row["top1_mfpt"], 1e-12) and close(inv * invN, ar_row["inversion_rate"], 1e-12)
          and close(wb * invN, ar_row["winner_barrierless_frac"], 1e-12)
          and close(dom_sum * invN, ar_row["dom_frac_mean"], 1e-11),
          "eh={0:.4f} to={1:.4f} cnt={2:.4f}".format(t_eh * invN, t_to * invN, t_cnt * invN))
    check("archive_regime_barrier_top1",
          close(tb_eh * invN, ar_row["top1_b_ehull"], 1e-12) and close(tb_d * invN, ar_row["top1_b_dist"], 1e-12)
          and close(tb_to * invN, ar_row["top1_b_Ito"], 1e-12) and close(tb_cnt * invN, ar_row["top1_b_Icnt"], 1e-12)
          and close(inv_b * invN, ar_row["inversion_b_rate"], 1e-12),
          "b_eh={0:.4f} b_cnt={1:.4f}".format(tb_eh * invN, tb_cnt * invN))
    check("archive_regime_spearman_auroc",
          close(sp_eh * invN, ar_row["spearman_ehull"], 1e-10) and close(sp_d * invN, ar_row["spearman_dist"], 1e-10)
          and close(sp_to * invN, ar_row["spearman_Ito"], 1e-10) and close(sp_cnt * invN, ar_row["spearman_Icnt"], 1e-10)
          and close(aw_eh * invN, ar_row["auroc_win_ehull"], 1e-10) and close(aw_cnt * invN, ar_row["auroc_win_Icnt"], 1e-10)
          and close(ah_eh * invN, ar_row["auroc_tophalf_ehull"], 1e-10) and close(ah_cnt * invN, ar_row["auroc_tophalf_Icnt"], 1e-10),
          "sp_eh={0:.4f} sp_cnt={1:.4f} aw_cnt={2:.4f}".format(sp_eh * invN, sp_cnt * invN, aw_cnt * invN))

    # 5. Recompute persistence window exactly
    pw = summ["persistence_window"]
    p_acc = p_pers = p_both = p_hl = p_hla = p_hlp = p_mb = p_mbh = 0
    max_eh_iso = 0.0
    g_ss = pw["gamma_ss"]
    D_ss = pw["D_ss"]
    logA_dec = math.log(D_ss * math.sqrt(g_ss) / (3.0 * math.sqrt(math.pi)))
    for r in range(1024):
        ch = rows[r * 40:(r + 1) * 40]
        dg_max = max(c[6] for c in ch)
        for c in ch:
            eh = dg_max - c[6]
            acc = c[11] >= pw["log_J_min"]
            if eh <= 1e-12:
                pers = True
            else:
                W_dec = (4.0 * g_ss ** 3) / (27.0 * eh * eh)
                pers = (logA_dec - W_dec) <= pw["log_J_decay_max"]
            if acc: p_acc += 1
            if pers: p_pers += 1
            if acc and pers: p_both += 1
            if eh <= pw["ehull_cut"]:
                p_hl += 1
                if acc: p_hla += 1
                if pers: p_hlp += 1
            if eh > 1e-12 and acc and pers:
                p_mb += 1
                if eh > pw["ehull_cut"]: p_mbh += 1
                if eh > max_eh_iso: max_eh_iso = eh
    check("persistence_window_exact",
          p_acc == pw["accessible"] and p_pers == pw["persistent"] and p_both == pw["both_synthesizable"]
          and p_hl == pw["hull_low_count"] and p_hla == pw["hull_low_accessible"] and p_hlp == pw["hull_low_persistent"]
          and p_mb == pw["metastable_isolated"] and p_mbh == pw["metastable_isolated_above_0p05"]
          and close(max_eh_iso, pw["max_ehull_isolated"], 1e-10),
          "both={0} meta_gt005={1} max_eh={2:.5f}".format(p_both, p_mbh, max_eh_iso))

    # 6. Analytic checks recomputed from scratch in pure Python
    ac = summ["analytic_checks"]
    ov = ac["overflow_test"]
    naive_overflow = False
    try:
        math.exp(-v_pot(ov["cost"], ov["bend"], ov["dg"], ov["n"]))
    except OverflowError:
        naive_overflow = True
    om, oj = eval_chain(ov["cost"], ov["bend"], ov["dg"], 1.0, ov["n"], "bd")
    check("overflow_stress_test",
          naive_overflow and (not ov["orig_is_finite"]) and ov["orig_status"] == "nan"
          and close(v_pot(ov["cost"], ov["bend"], ov["dg"], ov["n"]), ov["v_end"], 1e-8)
          and close(om, ov["fixed_log_mfpt"], 1e-10) and close(oj, ov["fixed_log_jss"], 1e-10),
          "naive_overflow={0} v_end={1:.2f} log_mfpt={2:.5f}".format(naive_overflow, ov["v_end"], om))

    el = ac["elasticity_and_envelope"]
    eps = 1e-6
    def W_fn(c, b, d):
        return analyze_barrier(c, b, d, 1.0)[2]
    el_g = (math.log(W_fn(el["cost"] * (1 + eps), 0.0, el["dg"])) - math.log(W_fn(el["cost"] * (1 - eps), 0.0, el["dg"]))) / (2 * eps)
    el_d = (math.log(W_fn(el["cost"], 0.0, el["dg"] * (1 + eps))) - math.log(W_fn(el["cost"], 0.0, el["dg"] * (1 - eps)))) / (2 * eps)
    xs = analyze_barrier(el["cost"], el["bend"], el["dg"], 1.0)[1] ** (1.0 / 3.0)
    dW_db = (W_fn(el["cost"], el["bend"] + eps, el["dg"]) - W_fn(el["cost"], el["bend"] - eps, el["dg"])) / (2 * eps)
    dW_dc = (W_fn(el["cost"] + eps, el["bend"], el["dg"]) - W_fn(el["cost"] - eps, el["bend"], el["dg"])) / (2 * eps)
    dW_dd = (W_fn(el["cost"], el["bend"], el["dg"] + eps) - W_fn(el["cost"], el["bend"], el["dg"] - eps)) / (2 * eps)
    check("elasticity_3_to_2_exact",
          close(el_g, 3.0, 1e-7) and close(el_d, -2.0, 1e-7)
          and close(el["dlnW_dlnGamma_fd"], 3.0, 1e-7) and close(el["dlnW_dlnDmu_fd"], -2.0, 1e-7),
          "el_gamma={0:.9f} el_dmu={1:.9f}".format(el_g, el_d))
    check("envelope_theorem_exact",
          close(dW_db, xs, 1e-6) and close(dW_dc, xs * xs, 1e-5) and close(dW_dd, -xs ** 3, 1e-4)
          and close(el["x_star"], xs, 1e-10),
          "x*={0:.8f} dW/dk={1:.8f}".format(xs, dW_db))

    kc = ac["kramers_convergence"]
    kc_ok = True
    prev_abs = math.inf
    for item in kc:
        _, ist, wst, ljc, _, _, nad = analyze_barrier(item["cost"], 0.0, 0.15, 1.0)
        _, ljs = eval_chain(item["cost"], 0.0, 0.15, 1.0, nad, "bd")
        diff = ljs - ljc
        if not (close(ist, item["i_star"], 1e-8) and close(wst, item["W_star"], 1e-8)
                and close(ljs, item["log_jss"], 1e-9) and close(ljc, item["log_j_cnt"], 1e-9)
                and abs(diff) < prev_abs):
            kc_ok = False
        prev_abs = abs(diff)
    check("kramers_discrete_continuum_conv", kc_ok and prev_abs < 3e-4,
          "final_diff={0:.2e}".format(prev_abs))

    # 6b. Finite-barrier inversion bound (Theorem 1, item 3) vs direct I_k < I_0
    def inv_bound_k0(g0, gk, dm0, D0, Dk):
        W0 = 4.0 * g0 ** 3 / (27.0 * dm0 ** 2)
        B = 1.0 + math.log((Dk / D0) * math.sqrt(gk / g0)) / W0
        if B <= 0.0:
            return W0, B, None
        dE_inv = dm0 * (1.0 - (gk / g0) ** 1.5 * (B ** -0.5))
        return W0, B, dE_inv

    def I_cnt_k0(g, dm, D):
        W = 4.0 * g ** 3 / (27.0 * dm ** 2)
        A = D * math.sqrt(g) / (3.0 * math.sqrt(math.pi))
        return W - math.log(A)

    fb = ac["finite_barrier_inversion_bound"]
    ce = fb["counterexample"]
    ce_W0, ce_B, ce_dE_inv = inv_bound_k0(ce["gamma_0"], ce["gamma_k"], ce["dmu_0"], ce["D_0"], ce["D_k"])
    ce_I0 = I_cnt_k0(ce["gamma_0"], ce["dmu_0"], ce["D_0"])
    ce_Ik = I_cnt_k0(ce["gamma_k"], ce["dmu_0"] - ce["dE_k"], ce["D_k"])
    ce_B_old = 1.0 + math.log((ce["D_0"] / ce["D_k"]) * math.sqrt(ce["gamma_0"] / ce["gamma_k"])) / ce_W0
    ce_dE_old = ce["dmu_0"] * (1.0 - (ce["gamma_k"] / ce["gamma_0"]) ** 1.5 * (ce_B_old ** -0.5))
    ce_direct = (ce_Ik < ce_I0)
    ce_bound = (ce_B > 0.0 and ce["dE_k"] < ce_dE_inv)
    ce_old = (ce["dE_k"] < ce_dE_old)

    # Non-positive bracket tests (B < 0 and exact B == 0)
    np_cfg = fb["nonpositive_bracket"]
    np_W0, np_B, np_dE_inv = inv_bound_k0(np_cfg["gamma_0"], np_cfg["gamma_k"], np_cfg["dmu_0"], np_cfg["D_0"], np_cfg["D_k"])
    np_I0 = I_cnt_k0(np_cfg["gamma_0"], np_cfg["dmu_0"], np_cfg["D_0"])
    probe_dE = [-0.5, -0.1, 0.0, 0.01, 0.1, 0.25, 0.299, 0.299999]
    np_any_inv = any(I_cnt_k0(np_cfg["gamma_k"], np_cfg["dmu_0"] - e, np_cfg["D_k"]) < np_I0 for e in probe_dE)
    Dk_b0 = np_cfg["D_0"] * math.sqrt(np_cfg["gamma_0"] / np_cfg["gamma_k"]) * math.exp(-np_W0)
    _, bz_B, bz_dE_inv = inv_bound_k0(np_cfg["gamma_0"], np_cfg["gamma_k"], np_cfg["dmu_0"], np_cfg["D_0"], Dk_b0)
    bz_any_inv = any(I_cnt_k0(np_cfg["gamma_k"], np_cfg["dmu_0"] - e, Dk_b0) < np_I0 for e in probe_dE)

    # Deterministic random sweep comparing bound with direct I_k < I_0
    rng = random.Random(fb["sweep_seed"])
    n_trials = fb["sweep_trials"]
    n_b_pos = 0
    n_b_nonpos = 0
    n_straddle = 0
    n_mismatch = 0
    max_eq_err = 0.0
    for t in range(n_trials):
        g0 = rng.uniform(0.5, 4.0)
        gk = rng.uniform(0.3, 4.0)
        dm0 = rng.uniform(0.05, 1.5)
        D0 = math.exp(rng.uniform(-4.0, 4.0))
        Dk = D0 * math.exp(rng.uniform(-25.0, 15.0))
        _, B, dE_inv = inv_bound_k0(g0, gk, dm0, D0, Dk)
        I0 = I_cnt_k0(g0, dm0, D0)
        if B > 0.0:
            n_b_pos += 1
            dmk_eq = dm0 - dE_inv
            if dmk_eq > 1e-12:
                max_eq_err = max(max_eq_err, abs(I_cnt_k0(gk, dmk_eq, Dk) - I0))
            if t % 2 == 0 and -0.5 < dE_inv < dm0 - 1e-4:
                delta = rng.choice([-1.0, 1.0]) * (10.0 ** rng.uniform(-6.0, -2.0))
                dE = dE_inv + delta
                if dE >= dm0:
                    dE = dE_inv - abs(delta)
                n_straddle += 1
            else:
                dE = rng.uniform(0.0, dm0 * 0.999)
            pred = (dE < dE_inv)
        else:
            n_b_nonpos += 1
            dE = rng.uniform(0.0, dm0 * 0.999)
            pred = False
        Ik = I_cnt_k0(gk, dm0 - dE, Dk)
        if abs(Ik - I0) < 1e-10 * max(1.0, abs(I0), abs(Ik)):
            continue
        if (Ik < I0) != pred:
            n_mismatch += 1

    check("finite_barrier_inversion_bound_exact",
          ce_B > 0.0 and (not ce_direct) and (not ce_bound) and ce_old
          and close(ce_W0, ce["W_0"], 1e-10) and close(ce_B, ce["bracket_B"], 1e-10)
          and close(ce_dE_inv, ce["dE_inv"], 1e-10) and close(ce_dE_old, ce["dE_old_buggy"], 1e-10)
          and close(ce_I0, ce["I_0"], 1e-10) and close(ce_Ik, ce["I_k"], 1e-10)
          and np_B < 0.0 and np_dE_inv is None and (not np_any_inv)
          and close(np_B, np_cfg["bracket_B"], 1e-10)
          and bz_B == 0.0 and bz_dE_inv is None and (not bz_any_inv)
          and n_b_pos == fb["sweep_b_pos"] and n_b_nonpos == fb["sweep_b_nonpos"]
          and n_straddle == fb["sweep_straddle"] and n_mismatch == 0 and max_eq_err < 1e-10,
          "dE_inv={0:.6f} old={1:.6f} B_neg={2:.4f} sweep={3} mm={4} eq_err={5:.2e}".format(
              ce_dE_inv, ce_dE_old, np_B, n_trials, n_mismatch, max_eq_err))

    # Equal-prefactor / infinite-barrier limit matches Zeng et al. (arXiv:2309.05800) Eq. S4
    zeng_max_err = 0.0
    for g0, gk, dm0 in [(2.0, 1.5, 0.3), (1.8, 1.2, 0.25), (3.0, 2.1, 0.5), (1.2, 1.2, 0.4), (1.2, 1.5, 0.4)]:
        Dk_eq = math.sqrt(g0 / gk)
        _, B_eq, dE_eq = inv_bound_k0(g0, gk, dm0, 1.0, Dk_eq)
        dE_zeng = dm0 * (1.0 - (gk / g0) ** 1.5)
        if not close(B_eq, 1.0, 1e-14):
            zeng_max_err = math.inf
        else:
            zeng_max_err = max(zeng_max_err, abs(dE_eq - dE_zeng))
        if gk < g0:
            dm0_zeng_s4 = dE_zeng / (1.0 - (gk / g0) ** 1.5)
            zeng_max_err = max(zeng_max_err, abs(dm0_zeng_s4 - dm0))
    check("finite_barrier_inversion_zeng_limit",
          zeng_max_err < 1e-13 and close(zeng_max_err, fb["zeng_s4_max_err"], 1e-14),
          "max_err={0:.2e}".format(zeng_max_err))

    # 7. Sweep & coupling regime structural invariants
    all_rows = summ["gamma0_sweep"] + summ["coupling_regimes"]
    check("all_regimes_Icnt_beats_Ehull",
          all(r["spearman_Icnt"] > r["spearman_ehull"] and r["auroc_win_Icnt"] > r["auroc_win_ehull"]
              and r["auroc_tophalf_Icnt"] > r["auroc_tophalf_ehull"] for r in all_rows),
          "n_regimes={0}".format(len(all_rows)))
    check("regime_top1_plus_inv_eq_1",
          all(close(r["top1_ehull"] + r["inversion_rate"], 1.0, 1e-12) for r in all_rows),
          "conservation identity")
    ost = [r for r in summ["coupling_regimes"] if "ostwald" in r["label"]]
    check("ostwald_ehull_worse_than_random",
          len(ost) == 2 and all(r["auroc_win_ehull"] < 0.5 and r["spearman_ehull"] < 0.0 and r["auroc_win_Icnt"] > 0.99 for r in ost),
          "n_ostwald={0}".format(len(ost)))
    bdom = [r for r in summ["coupling_regimes"] if r["label"].startswith("barrier_dom")]
    check("barrier_dom_Icnt_gt_99pct",
          len(bdom) == 2 and all(r["top1_Icnt"] > 0.99 for r in bdom),
          "top1={0}".format([round(r["top1_Icnt"], 4) for r in bdom]))
    mob = [r for r in summ["coupling_regimes"] if r["label"] == "mobility_dom_g1.2"][0]
    check("mobility_dom_Icnt_beats_Ito",
          mob["top1_Icnt"] > mob["top1_Ito"] + 0.2 and mob["spearman_Icnt"] > mob["spearman_Ito"] + 0.2,
          "Icnt={0:.4f} Ito={1:.4f}".format(mob["top1_Icnt"], mob["top1_Ito"]))

    # 7b. Exact I_CNT vs I_TO comparison across all 13 regimes (incl. archive & gamma0=1.45)
    iv = summ["icnt_vs_ito_summary"]
    trails_top1 = [r["label"] for r in all_rows if r["top1_Icnt"] < r["top1_Ito"]]
    beats_b_top1 = [r["label"] for r in all_rows if r["top1_b_Icnt"] > r["top1_b_Ito"]]
    beats_sp = [r["label"] for r in all_rows if r["spearman_Icnt"] > r["spearman_Ito"]]
    trails_aw = [r["label"] for r in all_rows if r["auroc_win_Icnt"] < r["auroc_win_Ito"]]
    g145 = [r for r in summ["gamma0_sweep"] if r["label"] == "gamma0_1.45"][0]
    check("icnt_vs_ito_top1_summary",
          iv["n_regimes"] == len(all_rows) == 13
          and iv["icnt_trails_ito_top1_count"] == len(trails_top1) == 7
          and iv["icnt_trails_ito_top1_labels"] == trails_top1
          and iv["icnt_beats_ito_barrier_top1_count"] == len(beats_b_top1) == 13
          and iv["icnt_beats_ito_spearman_count"] == len(beats_sp) == 13
          and iv["icnt_trails_ito_auroc_win_count"] == len(trails_aw) == 7
          and iv["icnt_beats_ito_auroc_win_count"] == len(all_rows) - len(trails_aw) == 6
          and close(iv["archive_uncorrelated_top1_Icnt"], t_cnt * invN, 1e-12)
          and close(iv["archive_uncorrelated_top1_Ito"], t_to * invN, 1e-12)
          and close(iv["gamma0_1p45_top1_Icnt"], g145["top1_Icnt"], 1e-12)
          and close(iv["gamma0_1p45_top1_Ito"], g145["top1_Ito"], 1e-12)
          and g145["top1_Icnt"] < g145["top1_Ito"]
          and (t_cnt * invN) < (t_to * invN),
          "trails={0}/13 arch=({1:.4f} vs {2:.4f}) g1.45=({3:.4f} vs {4:.4f})".format(
              len(trails_top1), t_cnt * invN, t_to * invN, g145["top1_Icnt"], g145["top1_Ito"]))

    # 8. Archive replay check metadata
    rc = summ["archive_replay_check"]
    check("archive_replay_zero_winner_mismatch",
          rc["verified_candidates"] == 40960 and rc["lowest_mismatch"] == 0 and rc["fastest_mismatch"] == 0
          and rc["max_rel_J"] < 1e-8,
          "max_rel_J={0:.3e}".format(rc["max_rel_J"]))

    return checks


def main():
    base = os.path.dirname(os.path.abspath(__file__))
    raw_path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(base, "submission", "raw_metrics.json.gz")
    summary_path = sys.argv[2] if len(sys.argv) > 2 else os.path.join(base, "submission", "summary.json")
    checks = run_checks(raw_path, summary_path)
    passed = sum(1 for _, ok, _ in checks if ok)
    total = len(checks)
    verdict = {
        "problem": "PC-1112",
        "verifier": "verify.py (pure Python 3 stdlib)",
        "passed": passed,
        "total": total,
        "status": "PASS" if passed == total else "FAIL",
    }
    print(json.dumps(verdict, sort_keys=True))
    for name, ok, detail in checks:
        print("{0} | {1} | {2}".format("PASS" if ok else "FAIL", name, detail))
    sys.exit(0 if passed == total else 1)


if __name__ == "__main__":
    main()
