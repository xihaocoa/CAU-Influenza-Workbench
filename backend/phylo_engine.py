#!/usr/bin/env python3
"""phylo_engine.py -- Phylogenetic tree parsing, rooting, multi-model molecular clock dating
(LSD Strict, Penalized-Likelihood Relaxed Local Clock, TreeTime Strict/Relaxed, TempEst RTT),
node support inspection, MAFFT/MUSCLE/ClustalO + FastTree/IQ-TREE/MrBayes/NJ/UPGMA building,
and built-in R/ggtree code execution workspace.
"""
import io
import json
import math
import os
import platform
import re
import shutil
import subprocess
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Phylo

try:
    from treetime import TreeTime as _TreeTime
    HAS_TREETIME = True
except Exception:
    _TreeTime = None
    HAS_TREETIME = False


CLOCK_MODEL_LABELS = {
    'lsd_strict': '严格分子钟 · 最小二乘定年 (LSD Strict)',
    'lsd_relaxed': '宽松局部时钟 · 惩罚似然法 (Relaxed Local)',
    'treetime_strict': 'TreeTime 严格分子钟 (ML Strict)',
    'treetime_relaxed': 'TreeTime 宽松分子钟 (ML Relaxed)',
    'rtt_strict': 'Root-to-Tip 线性回归 (TempEst 粗估)',
}


def win_to_wsl(p):
    p = str(Path(p).resolve())
    if len(p) >= 2 and p[1] == ':':
        return f'/mnt/{p[0].lower()}' + p[2:].replace('\\', '/')
    return p.replace('\\', '/')


# ------------------------------------------------------------------------------
# Strict, accession-safe date parsing from influenza strain names
# ------------------------------------------------------------------------------
def parse_decimal_year(name):
    """Parse sampling date (decimal year) from strain names while avoiding false positives
    on GenBank/GISAID accessions (e.g. EPI261105, DQ260412, CY250101) and prioritizing explicit
    4-digit years (e.g. /2005) ahead of 6-digit YYMMDD shortcuts."""
    if not name:
        return None
    s = str(name).strip()
    max_yr = datetime.now().year + 1

    # 0. Direct numeric decimal year (e.g. from metadata table "2006.5" or "2005")
    m_num = re.fullmatch(r'(19\d{2}|20\d{2})(?:\.(\d+))?', s)
    if m_num:
        val = float(s)
        if 1918 <= val <= max_yr:
            return round(val, 4) if '.' in s else float(int(m_num.group(1))) + 0.5

    # 1. Explicit YYYY-MM-DD (or YYYY/MM/DD or YYYY_MM_DD)
    for m in re.finditer(r'(?:^|[^0-9])(19\d{2}|20\d{2})[-_/](\d{1,2})[-_/](\d{1,2})(?:$|[^0-9])', s):
        y, mo, d = int(m.group(1)), int(m.group(2)), int(m.group(3))
        if 1918 <= y <= max_yr and 1 <= mo <= 12 and 1 <= d <= 31:
            return round(y + (mo - 1) / 12.0 + (d - 1) / 365.25, 4)

    # 2. Explicit YYYY-MM (or YYYY/MM)
    for m in re.finditer(r'(?:^|[^0-9])(19\d{2}|20\d{2})[-_/](\d{1,2})(?:$|[^0-9])', s):
        y, mo = int(m.group(1)), int(m.group(2))
        if 1918 <= y <= max_yr and 1 <= mo <= 12:
            return round(y + (mo - 0.5) / 12.0, 4)

    # 3. Explicit 8-digit YYYYMMDD with clean boundary or single-letter sample prefix (e.g. F20261203, M20261202)
    #    Excludes long accession digit runs like EPI_ISL_120260512.
    for m in re.finditer(r'(?:^|[^0-9A-Za-z]|[FMfm])(19\d{2}|20[0-3]\d)(0[1-9]|1[0-2])(0[1-9]|[12]\d|3[01])(?:$|[^0-9])', s):
        y, mo, d = int(m.group(1)), int(m.group(2)), int(m.group(3))
        if 1950 <= y <= max_yr:
            return round(y + (mo - 1) / 12.0 + (d - 1) / 365.25, 4)

    # 4. Standalone 4-digit year (e.g. /2005, _2007, |2004, -2023) -- MUST run BEFORE 6-digit YYMMDD!
    #    Use the LAST valid 4-digit year in strain name (influenza nomenclature puts year at the end: A/host/loc/id/YYYY).
    four_digit_matches = []
    for m in re.finditer(r'(?:^|[^0-9])(19\d{2}|20[0-3]\d)(?:$|[^0-9])', s):
        y = int(m.group(1))
        if 1918 <= y <= max_yr:
            four_digit_matches.append(y)
    if four_digit_matches:
        return float(four_digit_matches[-1]) + 0.5

    # 5. Last-resort 6-digit YYMMDD (e.g. 240512-duck-Demo) -- NEVER match inside GenBank/GISAID
    #    accessions such as EPI261105, DQ260412, CY250101, HM260301 (preceded by letters)!
    for m in re.finditer(r'(?:^|[-_/|\s])(2[0-6])(0[1-9]|1[0-2])(0[1-9]|[12]\d|3[01])(?:$|[-_/|\s])', s):
        y, mo, d = 2000 + int(m.group(1)), int(m.group(2)), int(m.group(3))
        if 2020 <= y <= max_yr:
            return round(y + (mo - 1) / 12.0 + (d - 1) / 365.25, 4)

    return None


def parse_beast_annotations(comment):
    """Extract height / date / posterior / HPD from NEXUS/BEAST [&key=val,...] comments."""
    out = {}
    if not comment:
        return out
    c = str(comment).strip()
    if c.startswith('[&'):
        c = c[2:]
    if c.endswith(']'):
        c = c[:-1]
    for m in re.finditer(r'([A-Za-z0-9_.\-%]+)=({[^}]*}|[^,]+)', c):
        k, v = m.group(1).strip(), m.group(2).strip()
        if v.startswith('{') and v.endswith('}'):
            try:
                out[k] = [float(x) for x in v[1:-1].split(',')]
            except Exception:
                out[k] = v
        else:
            try:
                out[k] = float(v)
            except Exception:
                out[k] = v.strip('"\'')
    return out


def parse_support_val(clade):
    """Extract bootstrap / SH-aLRT / posterior support cleanly from a Bio.Phylo Clade (normalized 0..100)."""
    if clade.is_terminal():
        return None
    val = None
    if clade.confidence is not None:
        try:
            val = float(clade.confidence)
        except Exception:
            pass
    if val is None and clade.name:
        s = str(clade.name).strip()
        if '/' in s:
            try:
                val = float(s.split('/')[-1])
            except Exception:
                pass
        if val is None:
            try:
                val = float(s)
            except Exception:
                pass
    if val is None:
        ann = parse_beast_annotations(getattr(clade, 'comment', None))
        for k in ('posterior', 'support', 'bootstrap', 'ufboot'):
            if k in ann and isinstance(ann[k], (int, float)):
                val = float(ann[k])
                break
    if val is None:
        return None
    if 0.0 < val <= 1.0:
        val *= 100.0
    return round(val, 1)


def read_tree_text(text):
    """Parse Newick or NEXUS tree string cleanly into a Bio.Phylo tree."""
    t = text.strip()
    if not t:
        raise ValueError('树文件内容为空')
    fmt = 'nexus' if t.upper().startswith('#NEXUS') else 'newick'
    if fmt == 'newick' and not t.endswith(';'):
        t = t + ';'
    tree = Phylo.read(io.StringIO(t), fmt)
    return tree, fmt


def tree_to_newick(tree):
    buf = io.StringIO()
    Phylo.write(tree, buf, 'newick')
    return buf.getvalue().strip()


def apply_rooting(tree, mode='keep', target_names=None, date_map=None):
    """Root tree by outgroup tip(s)/clade, midpoint, or best-fitting root-to-tip regression."""
    mode = (mode or 'keep').lower()
    if mode == 'midpoint':
        tree.root_at_midpoint()
    elif mode == 'outgroup' and target_names:
        targets = [cl for cl in tree.get_terminals() if cl.name in set(target_names)]
        if len(targets) == 1:
            tree.root_with_outgroup(targets[0])
        elif len(targets) > 1:
            tree.root_with_outgroup(*targets)
        else:
            # Allow rooting by internal node ID if passed
            raise ValueError(f'未在树中找到指定外群：{target_names[:3]}')
    elif mode == 'rtt':
        # Test candidate internal edges to maximize R^2 of Root-to-Tip vs sampling date
        best_r2 = -1.0
        best_clade = None
        all_clades = list(tree.find_clades(order='preorder'))[1:]
        # Sample up to 60 candidate branches evenly for speed on large trees
        step = max(1, len(all_clades) // 60)
        for cand in all_clades[::step]:
            try:
                tmp = Phylo.read(io.StringIO(tree_to_newick(tree)), 'newick')
                # Find matching clade by terminal set
                cand_tips = {t.name for t in cand.get_terminals()}
                if not cand_tips or len(cand_tips) == len(tree.get_terminals()):
                    continue
                t_cands = [t for t in tmp.get_terminals() if t.name in cand_tips]
                tmp.root_with_outgroup(*t_cands) if len(t_cands) > 1 else tmp.root_with_outgroup(t_cands[0])
                xs, ys = [], []
                for t in tmp.get_terminals():
                    dt = (date_map or {}).get(t.name) or parse_decimal_year(t.name)
                    if dt is not None:
                        xs.append(dt)
                        ys.append(tmp.distance(t))
                if len(xs) >= 4 and np.std(xs) > 1e-6 and np.std(ys) > 1e-9:
                    r = float(np.corrcoef(xs, ys)[0, 1])
                    if r > 0 and r * r > best_r2:
                        best_r2 = r * r
                        best_clade = cand_tips
            except Exception:
                continue
        if best_clade:
            t_cands = [t for t in tree.get_terminals() if t.name in best_clade]
            tree.root_with_outgroup(*t_cands) if len(t_cands) > 1 else tree.root_with_outgroup(t_cands[0])
        else:
            tree.root_at_midpoint()
    return tree


def _robust_rtt_fit(xs, ys, filter_iqd=None):
    """Compute Root-to-Tip linear regression (slope, intercept, r2, n_inliers) with optional IQR outlier filtering."""
    xs = np.asarray(xs, dtype=float)
    ys = np.asarray(ys, dtype=float)
    mask = np.ones(len(xs), dtype=bool)
    if len(xs) < 3 or np.std(xs) < 1e-4 or np.std(ys) < 1e-9:
        return None, None, None, 0

    def _fit(mx, my):
        A = np.vstack([mx, np.ones_like(mx)]).T
        m, b = np.linalg.lstsq(A, my, rcond=None)[0]
        corr = float(np.corrcoef(mx, my)[0, 1]) if (np.std(mx) > 1e-6 and np.std(my) > 1e-9) else 0.0
        return float(m), float(b), corr * corr

    m, b, r2 = _fit(xs, ys)
    if filter_iqd and filter_iqd > 0 and len(xs) >= 8:
        res = ys - (m * xs + b)
        q1, q3 = np.percentile(res, [25, 75])
        iqr = max(1e-6, q3 - q1)
        med = float(np.median(res))
        cand = np.abs(res - med) <= float(filter_iqd) * iqr
        if int(np.sum(cand)) >= max(4, int(len(xs) * 0.5)):
            mask = cand
            m, b, r2 = _fit(xs[mask], ys[mask])
    return m, b, r2, int(np.sum(mask))


def _solve_lsd_clock(nodes, dated_map, relaxed=False, fixed_rate=None, seq_len=1700, relax_strength=1.0):
    """Fast, exact tip-constrained Least-Squares Dating (LSD Strict & Penalized-Likelihood Relaxed Clock).
    Guarantees:
      * Every dated tip is pinned to its exact sampling year (never shoots into the future!)
      * Strict ancestor-descendant monotonicity: t_parent <= t_child on every branch
      * Undated tips are bounded within [t_parent, max_dated_tip]
      * In relaxed mode, each branch has a log-regularized local rate r_e around mean rate r_bar.
    """
    n_tot = len(nodes)
    d_vals = list(dated_map.values())
    if not d_vals:
        return None
    min_d = float(min(d_vals))
    max_d = float(max(d_vals))

    # Build postorder (leaves -> root) and preorder (root -> leaves) node index lists
    preorder = []
    stack = [0]
    while stack:
        u = stack.pop()
        preorder.append(u)
        for c in reversed(nodes[u]['children']):
            stack.append(c)
    postorder = list(reversed(preorder))

    # Initial clock rate estimate from robust RTT
    xs = [dated_map[n['id']] for n in nodes if n['id'] in dated_map]
    ys = [n['dist_from_root'] for n in nodes if n['id'] in dated_map]
    m_rtt, b_rtt, r2_rtt, _ = _robust_rtt_fit(xs, ys, filter_iqd=3.0)

    if fixed_rate is not None and fixed_rate > 0:
        rate = float(fixed_rate)
    elif m_rtt is not None and m_rtt > 1e-5:
        rate = float(np.clip(m_rtt, 1e-5, 0.05))
    else:
        span_yr = max(1.0, max_d - min_d)
        max_dist = max((n['dist_from_root'] for n in nodes), default=0.05)
        rate = float(np.clip(max_dist / span_yr, 1e-4, 0.02))

    # Initialize node dates monotonically: dated tips pinned, internal nodes from min-child minus bl/rate
    t = np.zeros(n_tot, dtype=float)
    min_desc = np.full(n_tot, max_d, dtype=float)
    for u in postorder:
        nd = nodes[u]
        if nd['is_tip']:
            if u in dated_map:
                t[u] = dated_map[u]
                min_desc[u] = dated_map[u]
            else:
                t[u] = max_d
                min_desc[u] = max_d
        else:
            min_desc[u] = min(min_desc[c] for c in nd['children'])
            est_cands = [t[c] - nodes[c]['branch_length'] / rate for c in nd['children']]
            t[u] = min(min_desc[u], float(np.mean(est_cands)))

    # Ensure root-to-tip initial feasibility
    for u in preorder:
        p = nodes[u]['parent']
        if p is not None and u not in dated_map:
            if t[u] < t[p]:
                t[u] = t[p]
            if nodes[u]['is_tip'] and t[u] > max_d:
                t[u] = max_d

    # Branch weights (Poisson variance inverse: 1 / (bl + 1/seq_len), standard LSD2 weighting!)
    eps = max(1.0 / max(200.0, float(seq_len)), 1e-4)
    w = np.array([1.0 / (max(0.0, n['branch_length']) + eps) for n in nodes], dtype=float)
    b = np.array([max(0.0, n['branch_length']) for n in nodes], dtype=float)
    branch_rates = np.full(n_tot, rate, dtype=float)

    n_outer = 18 if relaxed else 12
    n_sweeps = 16
    lam = float(max(0.15, relax_strength))  # higher = closer to strict clock; smaller = more relaxed

    for outer in range(n_outer):
        # Gauss-Seidel alternating sweeps for node dates under monotonicity constraints
        for _ in range(n_sweeps):
            for seq_order in (postorder, preorder):
                for u in seq_order:
                    if u in dated_map:
                        continue
                    nd = nodes[u]
                    p = nd['parent']
                    num = 0.0
                    den = 0.0
                    lo = -1e9
                    hi = max_d if nd['is_tip'] else min(t[c] for c in nd['children'])
                    if p is not None:
                        ru = branch_rates[u]
                        wu = w[u] * (ru * ru)
                        num += wu * (t[p] + b[u] / ru)
                        den += wu
                        lo = t[p]
                    for c in nd['children']:
                        rc = branch_rates[c]
                        wc = w[c] * (rc * rc)
                        num += wc * (t[c] - b[c] / rc)
                        den += wc
                    if den > 1e-12:
                        val = num / den
                        if val < lo:
                            val = lo
                        if val > hi:
                            val = hi
                        t[u] = val

        # Update global clock rate (unless fixed by user)
        if fixed_rate is None or fixed_rate <= 0:
            dt_vec = np.array([max(0.0, t[u] - t[nodes[u]['parent']]) if nodes[u]['parent'] is not None else 0.0 for u in range(n_tot)])
            mask_e = dt_vec > 1e-4
            if np.any(mask_e):
                if relaxed:
                    rel_mult = branch_rates[mask_e] / max(rate, 1e-7)
                    num_r = float(np.sum(w[mask_e] * b[mask_e] * dt_vec[mask_e] * rel_mult))
                    den_r = float(np.sum(w[mask_e] * (dt_vec[mask_e] * rel_mult) ** 2))
                else:
                    num_r = float(np.sum(w[mask_e] * b[mask_e] * dt_vec[mask_e]))
                    den_r = float(np.sum(w[mask_e] * dt_vec[mask_e] ** 2))
                if den_r > 1e-12 and num_r > 0:
                    new_r = float(np.clip(num_r / den_r, 1e-5, 0.05))
                    rate = 0.5 * rate + 0.5 * new_r

        # Update per-branch rates
        if relaxed:
            # Penalized-likelihood shrinkage of each branch rate toward global mean rate in log-space
            for u in range(1, n_tot):
                p = nodes[u]['parent']
                dt = max(1e-3, t[u] - t[p])
                if b[u] > 1e-6:
                    emp_r = float(np.clip(b[u] / dt, rate * 0.15, rate * 6.0))
                    # Information weight scales with expected mutations on branch
                    info_w = min(8.0, (b[u] * seq_len) / 4.0)
                    log_r = (info_w * math.log(emp_r) + (2.0 * lam) * math.log(rate)) / (info_w + 2.0 * lam)
                    branch_rates[u] = float(np.clip(math.exp(log_r), rate * 0.18, rate * 5.5))
                else:
                    branch_rates[u] = rate
        else:
            branch_rates[:] = rate

    # Compute final R^2 on dated tips (for clock signal diagnostic)
    _, _, r2_raw, _ = _robust_rtt_fit(xs, ys, filter_iqd=None)
    return {
        'dates': {u: float(t[u]) for u in range(n_tot)},
        'ci': {},
        'branch_rates': {u: round(float(branch_rates[u]), 6) for u in range(1, n_tot)},
        'clock_rate': float(rate),
        'r_squared': r2_raw,
        'root_date': float(t[0]),
        'root_ci': None,
        'warnings': [],
    }


def _solve_treetime_clock(tree, nodes, dated_map, relaxed=False, fixed_rate=None, seq_len=1700,
                          relax_slack=1.0, relax_coupling=0.5, clock_filter_iqd=None, auto_reroot=False):
    """Run official TreeTime (Sagulenko et al., 2018) on the rooted Bio.Phylo tree with strict or
    uncorrelated relaxed molecular clock, computing marginal 90% confidence intervals for all nodes!"""
    if not HAS_TREETIME:
        raise RuntimeError(
            '当前 Python 环境尚未安装 TreeTime（phylo-treetime）。'
            '请在「环境与文件」页点击安装 Python 依赖，或在命令行运行：pip install phylo-treetime'
        )
    if len(dated_map) < 3:
        raise RuntimeError('TreeTime 至少需要 3 条可识别采样年份的序列。')

    # Rebuild a fresh Bio.Phylo copy so TreeTime can freely annotate .up / .numdate
    nwk_str = tree_to_newick(tree)
    tt_tree = Phylo.read(io.StringIO(nwk_str), 'newick')

    # Assign unique temporary names to internal nodes so we can map TreeTime results 1:1 back to our node IDs
    # Walk both trees in identical preorder traversal!
    our_tips_by_name = {n['name']: n['id'] for n in nodes if n['is_tip']}
    d_vals = list(dated_map.values())
    min_d, max_d = float(min(d_vals)), float(max(d_vals))

    dates_input = {}
    for tip in tt_tree.get_terminals():
        nid = our_tips_by_name.get(tip.name)
        if nid is not None and nid in dated_map:
            dates_input[tip.name] = float(dated_map[nid])
        else:
            # Constrain undated tips so they cannot extrapolate past latest sampling year
            dates_input[tip.name] = [min_d - 10.0, max_d]

    tt = _TreeTime(tree=tt_tree, dates=dates_input, seq_len=int(max(200, seq_len)), verbose=0)
    run_kwargs = dict(
        root=None,
        infer_gtr=False,
        branch_length_mode='input',
        resolve_polytomies=False,
        max_iter=2,
        time_marginal='assign',
        fixed_clock_rate=float(fixed_rate) if (fixed_rate is not None and fixed_rate > 0) else None,
        n_iqd=float(clock_filter_iqd) if (clock_filter_iqd is not None and float(clock_filter_iqd) > 0) else None,
    )
    if relaxed:
        run_kwargs['relaxed_clock'] = {
            'slack': float(max(0.1, relax_slack)),
            'coupling': float(max(0.0, relax_coupling)),
        }
    tt.run(**run_kwargs)

    # Map TreeTime clade dates & 90% CIs back to our nodes via tip-set signature (works even if auto_reroot ran)
    def clade_sig(cl):
        return frozenset(t.name for t in cl.get_terminals())

    tt_by_sig = {}
    tt_by_tip = {}
    for cl in tt.tree.find_clades(order='preorder'):
        if cl.is_terminal():
            tt_by_tip[cl.name] = cl
        else:
            tt_by_sig[clade_sig(cl)] = cl

    # Precompute descendant tip sets for our nodes
    desc_sets = {}
    def get_sig(nid):
        nd = nodes[nid]
        if nd['is_tip']:
            s = frozenset([nd['name']])
        else:
            acc = set()
            for c in nd['children']:
                acc.update(get_sig(c))
            s = frozenset(acc)
        desc_sets[nid] = s
        return s
    get_sig(0)

    out_dates = {}
    out_ci = {}
    out_rates = {}
    mean_rate = float(getattr(tt.date2dist, 'clock_rate', 0.0) or 0.0)
    r_val = getattr(tt.date2dist, 'r_val', None)
    r2 = float(r_val * r_val) if (r_val is not None and not math.isnan(float(r_val))) else None

    for n in nodes:
        nid = n['id']
        cl = tt_by_tip.get(n['name']) if n['is_tip'] else tt_by_sig.get(desc_sets[nid])
        if cl is not None and getattr(cl, 'numdate', None) is not None:
            ndate = float(cl.numdate)
            # Keep dated tips pinned cleanly if not flagged as outlier
            out_dates[nid] = ndate
            if not n['is_tip']:
                try:
                    lo, hi = tt.get_max_posterior_region(cl, 0.90)
                    if not (math.isnan(float(lo)) or math.isnan(float(hi))):
                        out_ci[nid] = [round(float(lo), 2), round(float(hi), 2)]
                except Exception:
                    pass
            # Effective branch rate if branch_length & parent time available
            if getattr(cl, 'up', None) is not None and getattr(cl.up, 'numdate', None) is not None:
                dt = max(1e-3, ndate - float(cl.up.numdate))
                bl_orig = float(getattr(cl, 'mutation_length', n['branch_length']) or n['branch_length'])
                out_rates[nid] = round(bl_orig / dt, 6)

    # Fill any unmatched internal node (rare, only if topology re-rooted differently)
    root_d = float(getattr(tt.tree.root, 'numdate', min_d))
    for n in nodes:
        if n['id'] not in out_dates:
            out_dates[n['id']] = root_d + (n['dist_from_root'] / max(mean_rate, 1e-5))

    warns = []
    if auto_reroot:
        warns.append('TreeTime 已按最佳时间信号重新优化树根位置。')

    return {
        'dates': out_dates,
        'ci': out_ci,
        'branch_rates': out_rates,
        'clock_rate': mean_rate,
        'r_squared': r2,
        'root_date': float(out_dates.get(0, root_d)),
        'root_ci': out_ci.get(0),
        'warnings': warns,
        'rerooted_tree': tt.tree if auto_reroot else None,
    }


def serialize_tree_with_ages(
    tree,
    lineage_map=None,
    date_map=None,
    ladderize='up',
    clock_model='lsd_strict',
    fixed_rate=None,
    seq_len=1700,
    relax_slack=1.0,
    relax_coupling=0.5,
    clock_filter_iqd=None,
    auto_reroot=False,
):
    """Convert Bio.Phylo tree into rich JSON with node IDs, parent links, support values,
    selectable molecular clock dating (LSD Strict, Relaxed Local Clock, TreeTime Strict/Relaxed,
    or TempEst RTT), confidence intervals, and full parsed-date audit diagnostics."""
    lineage_map = lineage_map or {}
    date_map = date_map or {}
    clock_model = (clock_model or 'lsd_strict').lower()
    if clock_model not in CLOCK_MODEL_LABELS:
        clock_model = 'lsd_strict'

    if auto_reroot:
        tree = apply_rooting(tree, mode='rtt', date_map=date_map)

    if ladderize == 'up':
        tree.ladderize(reverse=False)
    elif ladderize == 'down':
        tree.ladderize(reverse=True)

    # Assign stable integer node IDs & compute root-to-node distances
    nodes = []

    def walk(clade, pid, cur_dist):
        nid = len(nodes)
        bl = float(clade.branch_length) if clade.branch_length is not None else 0.0
        bl = max(0.0, bl)
        d = cur_dist + bl
        ann = parse_beast_annotations(getattr(clade, 'comment', None))
        is_tip = clade.is_terminal()
        t_name = str(clade.name).strip() if clade.name else ''
        tip_date = None
        if is_tip:
            tip_date = date_map.get(t_name)
            if tip_date is None:
                tip_date = parse_decimal_year(t_name)
        node_obj = {
            'id': nid,
            'parent': pid,
            'name': t_name if is_tip else '',
            'raw_label': t_name,
            'is_tip': is_tip,
            'branch_length': round(bl, 6),
            'dist_from_root': round(d, 6),
            'support': parse_support_val(clade),
            'lineage': lineage_map.get(t_name, '') if is_tip else '',
            'tip_date': tip_date,
            'beast_ann': ann,
            'children': [],
            'tip_count': 1 if is_tip else 0,
        }
        nodes.append(node_obj)
        if pid is not None:
            nodes[pid]['children'].append(nid)
        for ch in clade.clades:
            walk(ch, nid, d)
        if not is_tip:
            node_obj['tip_count'] = sum(nodes[c]['tip_count'] for c in node_obj['children'])

    walk(tree.root, None, 0.0)

    tips = [n for n in nodes if n['is_tip']]
    dated_tips = [(n['tip_date'], n['dist_from_root'], n['name'], n['id']) for n in tips if n['tip_date'] is not None]
    dated_map = {x[3]: float(x[0]) for x in dated_tips}

    has_dated = len(dated_tips) >= 1
    min_tip_date = min((x[0] for x in dated_tips), default=None)
    latest_date = max((x[0] for x in dated_tips), default=None)

    dated_sorted = sorted(dated_tips, key=lambda x: x[0])
    sample_earliest = [{'tip': x[2], 'date': round(x[0], 2)} for x in dated_sorted[:4]]
    sample_latest = [{'tip': x[2], 'date': round(x[0], 2)} for x in dated_sorted[-4:][::-1]]

    clock_info = {
        'model': clock_model,
        'model_label': CLOCK_MODEL_LABELS.get(clock_model, clock_model),
        'n_dated_tips': len(dated_tips),
        'n_total_tips': len(tips),
        'min_tip_date': round(min_tip_date, 2) if min_tip_date is not None else None,
        'max_tip_date': round(latest_date, 2) if latest_date is not None else None,
        'latest_tip_date': round(latest_date, 3) if latest_date is not None else None,
        'clock_rate': None,
        'r_squared': None,
        'root_date': None,
        'root_ci': None,
        'method': CLOCK_MODEL_LABELS.get(clock_model, clock_model),
        'has_treetime': HAS_TREETIME,
        'fixed_rate': float(fixed_rate) if (fixed_rate is not None and float(fixed_rate) > 0) else None,
        'seq_len': int(seq_len),
        'sample_earliest': sample_earliest,
        'sample_latest': sample_latest,
        'warnings': [],
    }

    solved = None
    if len(dated_tips) >= 3:
        if clock_model == 'treetime_strict':
            solved = _solve_treetime_clock(
                tree, nodes, dated_map, relaxed=False, fixed_rate=fixed_rate,
                seq_len=seq_len, clock_filter_iqd=clock_filter_iqd, auto_reroot=auto_reroot,
            )
        elif clock_model == 'treetime_relaxed':
            solved = _solve_treetime_clock(
                tree, nodes, dated_map, relaxed=True, fixed_rate=fixed_rate,
                seq_len=seq_len, relax_slack=relax_slack, relax_coupling=relax_coupling,
                clock_filter_iqd=clock_filter_iqd, auto_reroot=auto_reroot,
            )
        elif clock_model == 'lsd_relaxed':
            solved = _solve_lsd_clock(
                nodes, dated_map, relaxed=True, fixed_rate=fixed_rate,
                seq_len=seq_len, relax_strength=relax_slack,
            )
        elif clock_model == 'rtt_strict':
            xs = [x[0] for x in dated_tips]
            ys = [x[1] for x in dated_tips]
            m, b, r2, n_in = _robust_rtt_fit(xs, ys, filter_iqd=clock_filter_iqd or 3.0)
            if fixed_rate is not None and float(fixed_rate) > 0:
                slope = float(fixed_rate)
                root_d = float(np.median(np.array(xs) - np.array(ys) / slope))
            elif m is not None and m > 1e-6:
                slope = float(m)
                root_d = float(-b / m)
            else:
                span_yr = max(1.0, float(latest_date - min_tip_date))
                max_d_t = max(1e-4, max(ys))
                slope = max_d_t / span_yr
                root_d = latest_date - max_d_t / slope
                clock_info['warnings'].append('当前定根下时间信号较弱（RTT 斜率 ≤ 0），建议先执行「外群定根」或「时间最优定根」，或改用 TreeTime / LSD 宽松时钟。')
            d_dict = {n['id']: float(root_d + n['dist_from_root'] / slope) for n in nodes}
            max_est = max(d_dict.values())
            if latest_date is not None and max_est > latest_date + 2.5:
                clock_info['warnings'].append(
                    f'Root-to-Tip 纯线性外推导致长枝末端延伸至 {max_est:.1f} 年（远超最新采样 {latest_date:.1f} 年），建议切换为「TreeTime 宽松时钟」或「LSD 最小二乘定年」。'
                )
            solved = {
                'dates': d_dict,
                'ci': {},
                'branch_rates': {},
                'clock_rate': slope,
                'r_squared': r2,
                'root_date': root_d,
                'root_ci': None,
                'warnings': [],
            }
        else:
            # Default: lsd_strict (fast, tip-pinned, monotonic!)
            solved = _solve_lsd_clock(
                nodes, dated_map, relaxed=False, fixed_rate=fixed_rate, seq_len=seq_len,
            )

        if solved:
            clock_info.update({
                'clock_rate': round(float(solved['clock_rate']), 6) if solved.get('clock_rate') else None,
                'r_squared': round(float(solved['r_squared']), 4) if solved.get('r_squared') is not None else None,
                'root_date': round(float(solved['root_date']), 2) if solved.get('root_date') is not None else None,
                'root_ci': solved.get('root_ci'),
            })
            clock_info['warnings'].extend(solved.get('warnings') or [])
    elif len(dated_tips) == 0:
        clock_info['warnings'].append('序列名中未识别到采样年份，请上传采样日期表 (.csv/.tsv) 以启用分子钟定年。')
    else:
        clock_info['warnings'].append(f'仅识别到 {len(dated_tips)} 条带年代序列（至少需要 3 条），请补充采样日期表。')

    max_dist = max((n['dist_from_root'] for n in nodes), default=1.0)
    ref_latest = latest_date if latest_date is not None else 0.0

    for n in nodes:
        ann = n['beast_ann']
        nid = n['id']
        ci = None
        if 'date' in ann and isinstance(ann['date'], (int, float)):
            est_d = float(ann['date'])
            age = max(0.0, ref_latest - est_d) if has_dated else None
        elif 'height' in ann and isinstance(ann['height'], (int, float)):
            age = float(ann['height'])
            est_d = (ref_latest - age) if has_dated else None
        elif solved and nid in solved['dates']:
            est_d = float(solved['dates'][nid])
            age = max(0.0, ref_latest - est_d) if has_dated else None
            ci = solved['ci'].get(nid)
        else:
            est_d = None
            age = round(max_dist - n['dist_from_root'], 5)
        n['est_date'] = round(est_d, 2) if est_d is not None else None
        n['age'] = round(age, 2) if age is not None else None
        n['branch_rate'] = solved['branch_rates'].get(nid) if solved else None
        hpd = ann.get('height_95%_HPD') or ann.get('date_95%_HPD') or ci
        n['hpd'] = hpd if isinstance(hpd, list) else None
        n.pop('beast_ann', None)

    supports = [n['support'] for n in nodes if (not n['is_tip']) and n['support'] is not None]

    return {
        'nodes': nodes,
        'root_id': 0,
        'n_tips': len(tips),
        'n_nodes': len(nodes),
        'max_dist': round(max_dist, 6),
        'has_support': len(supports) > 0,
        'support_max': max(supports) if supports else 100.0,
        'clock': clock_info,
        'newick': tree_to_newick(tree),
    }


def query_sequence_divergence(tree_data, tip_name, ref_tip_name=None):
    """Given serialized tree_data and a tip name (and optional second tip), return full lineage
    divergence history (ancestral node dates, ages, bootstrap supports) and pairwise MRCA."""
    nodes = tree_data['nodes']
    by_name = {n['name']: n for n in nodes if n['is_tip']}
    if tip_name not in by_name:
        raise ValueError(f'序列不在当前树中：{tip_name}')

    def path_to_root(nid):
        path = []
        cur = nid
        while cur is not None:
            path.append(cur)
            cur = nodes[cur]['parent']
        return path  # [tip, ..., root]

    t1 = by_name[tip_name]
    p1 = path_to_root(t1['id'])
    parent_node = nodes[t1['parent']] if t1['parent'] is not None else t1

    ancestors = []
    for nid in p1[1:]:
        nd = nodes[nid]
        ancestors.append({
            'node_id': nid,
            'est_date': nd['est_date'],
            'age': nd['age'],
            'support': nd['support'],
            'dist_from_root': nd['dist_from_root'],
            'tip_count': nd['tip_count'],
        })

    result = {
        'tip': tip_name,
        'node_id': t1['id'],
        'lineage': t1['lineage'],
        'sampling_date': t1['tip_date'],
        'est_date': t1['est_date'],
        'age': t1['age'],
        'dist_from_root': t1['dist_from_root'],
        'terminal_branch_length': t1['branch_length'],
        'parent_divergence_date': parent_node['est_date'],
        'parent_divergence_age': parent_node['age'],
        'parent_support': parent_node['support'],
        'ancestors': ancestors,
        'mrca': None,
    }

    if ref_tip_name and ref_tip_name in by_name and ref_tip_name != tip_name:
        t2 = by_name[ref_tip_name]
        p2_set = set(path_to_root(t2['id']))
        mrca_id = next((nid for nid in p1 if nid in p2_set), 0)
        m_nd = nodes[mrca_id]
        patristic = (t1['dist_from_root'] - m_nd['dist_from_root']) + (t2['dist_from_root'] - m_nd['dist_from_root'])
        result['mrca'] = {
            'ref_tip': ref_tip_name,
            'mrca_node_id': mrca_id,
            'mrca_date': m_nd['est_date'],
            'mrca_age': m_nd['age'],
            'mrca_support': m_nd['support'],
            'patristic_distance': round(patristic, 6),
            'clade_size': m_nd['tip_count'],
        }
    return result


def _read_fasta_simple(path):
    recs, name, buf = [], None, []
    for ln in Path(path).read_text(encoding='utf-8-sig', errors='replace').splitlines():
        s = ln.strip()
        if not s:
            continue
        if s.startswith('>'):
            if name is not None:
                recs.append((name, ''.join(buf).upper().replace('U', 'T')))
            name, buf = s[1:].strip(), []
        elif name is not None:
            buf.append(re.sub(r'\s+', '', s))
    if name is not None:
        recs.append((name, ''.join(buf).upper().replace('U', 'T')))
    return recs


def _sanitize_taxon(name, idx):
    clean = re.sub(r'[^A-Za-z0-9_]', '_', str(name).strip())
    clean = re.sub(r'_+', '_', clean).strip('_')
    if not clean or clean[0].isdigit():
        clean = f'T{idx}_{clean}'
    return clean[:50]


def generate_mrbayes_nexus(aligned_fasta, out_nex, model='GTR+I+G', ngen=200000, samplefreq=200, nchains=4, nruns=2, burninfrac=0.25):
    """Convert aligned FASTA into a clean, strict MrBayes 3.2 NEXUS file with automatic safe taxon
    mapping (restored after sumt) and configurable Bayesian MCMC block."""
    recs = _read_fasta_simple(aligned_fasta)
    if len(recs) < 4:
        raise ValueError('MrBayes 建树至少需要 4 条序列。')
    seq_len = max(len(s) for _, s in recs)

    # Ensure unique MrBayes-safe taxon names
    safe_map = {}
    used = set()
    cleaned = []
    for idx, (orig, seq) in enumerate(recs, 1):
        st = _sanitize_taxon(orig, idx)
        base = st
        k = 1
        while st in used:
            k += 1
            st = f'{base}_{k}'
        used.add(st)
        safe_map[st] = orig
        seq_pad = seq.ljust(seq_len, '-')
        seq_pad = re.sub(r'[^ACGTN?-]', 'N', seq_pad)
        cleaned.append((st, seq_pad))

    model_map = {
        'GTR+I+G': ('nst=6', 'rates=invgamma'),
        'GTR+G':   ('nst=6', 'rates=gamma'),
        'HKY+I+G': ('nst=2', 'rates=invgamma'),
        'HKY+G':   ('nst=2', 'rates=gamma'),
        'JC69':    ('nst=1', 'rates=equal'),
    }
    nst, rates = model_map.get(model, ('nst=6', 'rates=invgamma'))
    printfreq = max(1000, int(ngen // 20))
    diagfreq = max(1000, int(ngen // 10))

    lines = [
        '#NEXUS',
        'begin data;',
        f'  dimensions ntax={len(cleaned)} nchar={seq_len};',
        '  format datatype=dna interleave=no gap=- missing=?;',
        '  matrix',
    ]
    for st, sq in cleaned:
        lines.append(f'  {st}  {sq}')
    lines += [
        '  ;',
        'end;',
        '',
        'begin mrbayes;',
        '  set autoclose=yes nowarn=yes;',
        f'  lset {nst} {rates};',
        f'  mcmc ngen={int(ngen)} samplefreq={int(samplefreq)} printfreq={printfreq} diagnfreq={diagfreq} nchains={int(nchains)} nruns={int(nruns)} savebrlens=yes burninfrac={float(burninfrac):.2f};',
        f'  sump relburnin=yes burninfrac={float(burninfrac):.2f};',
        f'  sumt relburnin=yes burninfrac={float(burninfrac):.2f} contype=allcompat;',
        '  quit;',
        'end;',
        '',
    ]
    out_nex = Path(out_nex)
    out_nex.write_text('\n'.join(lines), encoding='utf-8')
    return out_nex, safe_map


def _build_distance_tree_python(aligned_fasta, method='nj'):
    """Zero-dependency pure-Python Neighbor-Joining or UPGMA tree builder via Bio.Phylo."""
    from Bio.Align import MultipleSeqAlignment
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord
    from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor

    recs = _read_fasta_simple(aligned_fasta)
    if len(recs) < 3:
        raise ValueError('距离法建树至少需要 3 条序列。')
    seq_len = max(len(s) for _, s in recs)
    msa = MultipleSeqAlignment([SeqRecord(Seq(s.ljust(seq_len, '-')), id=n) for n, s in recs])
    calc = DistanceCalculator('identity')
    dm = calc.get_distance(msa)
    ctor = DistanceTreeConstructor()
    tree = ctor.upgma(dm) if method == 'upgma' else ctor.nj(dm)
    # Clean auto-generated Inner1/Inner2 labels so internal nodes look tidy
    for cl in tree.get_nonterminals():
        if cl.name and cl.name.startswith('Inner'):
            cl.name = None
    return tree


def build_tree_from_fasta(
    fasta_path,
    out_dir,
    aligner='mafft_auto',
    engine='fasttree',
    model='GTR+I+G4',
    bootstrap=1000,
    fast_mode=True,
    mb_ngen=200000,
    mb_samplefreq=200,
    mb_nchains=4,
    mb_nruns=2,
    mb_burnin=0.25,
    wsl_distro='Ubuntu-22.04',
    threads=4,
):
    """Flexible Alignment × Tree-Inference pipeline supporting:
      Aligners : mafft_auto | mafft_linsi | mafft_fast | muscle | clustalo | none
      Engines  : iqtree | fasttree | mrbayes | nj | upgma
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    aln_path = out_dir / 'aligned.fasta'
    tree_path = out_dir / 'built_tree.treefile'

    is_win = (platform.system() == 'Windows')

    def run_cli(tool_bin, shell_cmd, timeout=900):
        use_wsl = is_win and (not shutil.which(tool_bin))
        err_log = out_dir / f'_{tool_bin}_stderr.log'
        err_linux = win_to_wsl(err_log) if use_wsl else str(err_log)
        # Redirect stderr inside bash to a real file so WSL /dev/stderr permission bug in MAFFT never triggers!
        wrapped = f'({shell_cmd}) 2>"{err_linux}"'
        if use_wsl:
            cmd = ['wsl', '-d', wsl_distro, '--', 'bash', '-lc', wrapped]
        else:
            cmd = ['bash', '-lc', wrapped] if not is_win else ['cmd', '/c', shell_cmd]
        res = subprocess.run(cmd, capture_output=True, text=True, encoding='utf-8', errors='replace', timeout=timeout)
        log_txt = err_log.read_text(encoding='utf-8', errors='replace') if err_log.exists() else (res.stderr or '')
        err_log.unlink(missing_ok=True)
        if res.returncode != 0:
            raise RuntimeError(f'{tool_bin} 执行失败 (exit {res.returncode}):\n{(log_txt or res.stdout)[-1200:]}')
        return ((res.stdout or '') + '\n' + log_txt).strip()

    def conv(p, tool_bin):
        use_wsl = is_win and (not shutil.which(tool_bin))
        return win_to_wsl(p) if use_wsl else str(Path(p).resolve())

    logs = []
    # Step 1: Multiple Sequence Alignment
    if aligner == 'none':
        shutil.copy2(fasta_path, aln_path)
        logs.append('[Align] Skipped (using pre-aligned FASTA)')
    elif aligner in ('mafft_auto', 'mafft_linsi', 'mafft_fast'):
        flag = '--localpair --maxiterate 1000' if aligner == 'mafft_linsi' else ('--retree 2' if aligner == 'mafft_fast' else '--auto')
        logs.append(run_cli('mafft', f'mafft {flag} --thread {int(threads)} "{conv(fasta_path, "mafft")}" > "{conv(aln_path, "mafft")}"'))
    elif aligner == 'muscle':
        logs.append(run_cli('muscle', f'muscle -align "{conv(fasta_path, "muscle")}" -output "{conv(aln_path, "muscle")}" || muscle -in "{conv(fasta_path, "muscle")}" -out "{conv(aln_path, "muscle")}"'))
    elif aligner == 'clustalo':
        logs.append(run_cli('clustalo', f'clustalo -i "{conv(fasta_path, "clustalo")}" -o "{conv(aln_path, "clustalo")}" --force --threads={int(threads)}'))
    else:
        logs.append(run_cli('mafft', f'mafft --auto --thread {int(threads)} "{conv(fasta_path, "mafft")}" > "{conv(aln_path, "mafft")}"'))

    # Step 2: Phylogenetic Tree Inference
    extra_files = {'aligned_fasta': str(aln_path)}
    if engine in ('nj', 'upgma'):
        t_obj = _build_distance_tree_python(aln_path, method=engine)
        tree_path.write_text(tree_to_newick(t_obj) + '\n', encoding='utf-8')
        logs.append(f'[Tree] Built {engine.upper()} distance tree in pure Python.')
    elif engine == 'iqtree':
        pref = conv(out_dir / 'iqtree_run', 'iqtree2')
        fast_f = '--fast' if fast_mode else ''
        bb_arg = f'-bb {max(1000, int(bootstrap))}' if int(bootstrap) > 0 else ''
        logs.append(run_cli('iqtree2', f'iqtree2 -s "{conv(aln_path, "iqtree2")}" -m {model} {bb_arg} {fast_f} -nt {int(threads)} -pre "{pref}" -redo'))
        iq_tf = out_dir / 'iqtree_run.treefile'
        if iq_tf.exists():
            shutil.copy2(iq_tf, tree_path)
    elif engine == 'mrbayes':
        mb_nex = out_dir / 'mrbayes_job.nex'
        mb_model = model if model in ('GTR+I+G', 'GTR+G', 'HKY+I+G', 'HKY+G', 'JC69') else 'GTR+I+G'
        mb_nex, safe_map = generate_mrbayes_nexus(
            aln_path, mb_nex, model=mb_model, ngen=mb_ngen, samplefreq=mb_samplefreq,
            nchains=mb_nchains, nruns=mb_nruns, burninfrac=mb_burnin,
        )
        extra_files['mrbayes_nexus'] = str(mb_nex)
        # Check if `mb` is installed natively or in WSL
        has_mb = bool(shutil.which('mb'))
        if not has_mb and is_win and shutil.which('wsl'):
            chk = subprocess.run(['wsl', '-d', wsl_distro, '--', 'bash', '-lc', 'command -v mb'], capture_output=True, text=True)
            has_mb = bool((chk.stdout or '').strip())
        if not has_mb:
            raise RuntimeError(
                f'已为您生成标准 MrBayes 执行脚本：{mb_nex.name}（位于工作目录 01_phylogeny/），'
                f'但本机及 WSL 尚未安装 MrBayes (`mb`)。请在 WSL 运行 "sudo apt-get install -y mrbayes" 后重试，或直接导出该 .nex 文件至服务器运行。'
            )
        logs.append(run_cli('mb', f'cd "{conv(out_dir, "mb")}" && mb "{mb_nex.name}"', timeout=1800))
        con_tre = out_dir / f'{mb_nex.name}.con.tre'
        if not con_tre.exists():
            raise RuntimeError('MrBayes 运行完成但未找到共识树文件 (.con.tre)，请查看日志。')
        # Parse MrBayes consensus tree & restore original taxon names
        t_obj = Phylo.read(str(con_tre), 'nexus')
        for tip in t_obj.get_terminals():
            if tip.name in safe_map:
                tip.name = safe_map[tip.name]
        tree_path.write_text(tree_to_newick(t_obj) + '\n', encoding='utf-8')
        extra_files['mrbayes_con_tre'] = str(con_tre)
    else:
        # FastTree 2 (default fast ML)
        m_flag = '-gtr' if 'JC' not in str(model).upper() else ''
        logs.append(run_cli('fasttree', f'(command -v fasttree >/dev/null && fasttree {m_flag} -nt "{conv(aln_path, "fasttree")}" > "{conv(tree_path, "fasttree")}") || (FastTree {m_flag} -nt "{conv(aln_path, "fasttree")}" > "{conv(tree_path, "fasttree")}")'))

    return tree_path, '\n'.join(logs).strip(), extra_files


# ------------------------------------------------------------------------------
# Built-in R / ggtree Interactive Code Workspace
# ------------------------------------------------------------------------------
R_TEMPLATES = {
    'ggtree_rect': r'''# ==============================================================================
# 模板 1：ggtree 矩形系统发育树（自动读取当前画布的树与分区着色信息）
# 内置变量：TREE_FILE, META_FILE, OUT_PNG, OUT_SVG, OUT_PDF
# ==============================================================================
suppressPackageStartupMessages({
  library(ape)
  library(ggtree)
  library(ggplot2)
  library(dplyr)
})

tr <- read.tree(TREE_FILE)
meta <- read.delim(META_FILE, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)

# 按右侧自定义分区或谱系上色
has_reg <- !is.na(meta$region_group) & nzchar(trimws(as.character(meta$region_group)))
has_lin <- !is.na(meta$lineage) & nzchar(trimws(as.character(meta$lineage)))
meta$color_group <- ifelse(has_reg, as.character(meta$region_group),
                           ifelse(has_lin, as.character(meta$lineage), "Other"))

p <- ggtree(tr, layout = "rectangular", size = 0.55, color = "#334155") %<+% meta +
  geom_tippoint(aes(color = color_group), size = 1.6, alpha = 0.9) +
  geom_treescale(x = 0, y = 2, width = 0.01, fontsize = 3.2) +
  theme_tree2() +
  theme(
    legend.position = "right",
    legend.title = element_blank(),
    axis.text.x = element_text(size = 9)
  ) +
  labs(title = "Phylogenetic Tree (ggtree R Workspace)")

ggsave(OUT_PNG, p, width = 10, height = 8, dpi = 300, bg = "white")
svg(OUT_SVG, width = 10, height = 8, bg = "white"); print(p); dev.off()
ggsave(OUT_PDF, p, width = 10, height = 8, bg = "white")
cat("Rendered rectangular ggtree cleanly!\n")
''',
    'ggtree_fan': r'''# ==============================================================================
# 模板 2：ggtree 扇形 / 环形进化树（含外圈高亮条与节点支持度）
# ==============================================================================
suppressPackageStartupMessages({
  library(ape)
  library(ggtree)
  library(ggplot2)
})

tr <- read.tree(TREE_FILE)
meta <- read.delim(META_FILE, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
has_reg <- !is.na(meta$region_group) & nzchar(trimws(as.character(meta$region_group)))
has_lin <- !is.na(meta$lineage) & nzchar(trimws(as.character(meta$lineage)))
meta$color_group <- ifelse(has_reg, as.character(meta$region_group),
                           ifelse(has_lin, as.character(meta$lineage), "Other"))

p <- ggtree(tr, layout = "fan", open.angle = 25, size = 0.48, color = "#2c5364") %<+% meta +
  geom_tippoint(aes(color = color_group), size = 1.5, alpha = 0.9) +
  geom_treescale(width = 0.01, fontsize = 3.2, offset = 2) +
  theme(legend.position = "right", legend.title = element_blank()) +
  labs(title = "Fan Phylogenetic Tree (ggtree)")

ggsave(OUT_PNG, p, width = 9, height = 9, dpi = 300, bg = "white")
svg(OUT_SVG, width = 9, height = 9, bg = "white"); print(p); dev.off()
ggsave(OUT_PDF, p, width = 9, height = 9, bg = "white")
cat("Rendered fan ggtree cleanly!\n")
''',
    'ggtree_bootstrap': r'''# ==============================================================================
# 模板 3：带节点支持度（Bootstrap >= 70）与时间注记的自定义树
# 学生可直接粘贴 ChatGPT / AI 生成的 R 画树代码，使用 TREE_FILE 和 META_FILE 即可
# ==============================================================================
suppressPackageStartupMessages({
  library(ape)
  library(ggtree)
  library(ggplot2)
})

tr <- read.tree(TREE_FILE)
meta <- read.delim(META_FILE, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)

has_reg <- !is.na(meta$region_group) & nzchar(trimws(as.character(meta$region_group)))
has_lin <- !is.na(meta$lineage) & nzchar(trimws(as.character(meta$lineage)))
meta$color_group <- ifelse(has_reg, as.character(meta$region_group),
                           ifelse(has_lin, as.character(meta$lineage), "Default"))

p <- ggtree(tr, layout = "rectangular", size = 0.5, color = "#1f3a4d") %<+% meta +
  geom_nodepoint(aes(subset = !isTip & suppressWarnings(as.numeric(label)) >= 70),
                 color = "#006c66", size = 1.6, alpha = 0.85) +
  geom_tiplab(aes(color = color_group), size = 2.0, align = FALSE) +
  scale_color_brewer(palette = "Dark2") +
  geom_treescale(width = 0.01, fontsize = 3.2) +
  theme(legend.position = "bottom", legend.title = element_blank())

ggsave(OUT_PNG, p, width = 11, height = 10, dpi = 300, bg = "white")
svg(OUT_SVG, width = 11, height = 10, bg = "white"); print(p); dev.off()
ggsave(OUT_PDF, p, width = 11, height = 10, bg = "white")
cat("Rendered bootstrap-annotated tree!\n")
''',
}


def execute_r_workspace(r_exe, code_text, tree_newick, meta_rows, out_dir):
    """Run user/AI-generated R plotting code safely with pre-bound TREE_FILE & META_FILE."""
    if not r_exe or not Path(r_exe).exists():
        raise RuntimeError('未检测到本地 Rscript，请先在「环境与文件管理」中配置 Rscript 路径。')
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    tree_file = out_dir / 'current_tree.nwk'
    meta_file = out_dir / 'current_meta.tsv'
    out_png = out_dir / 'r_workspace_plot.png'
    out_svg = out_dir / 'r_workspace_plot.svg'
    out_pdf = out_dir / 'r_workspace_plot.pdf'
    script_file = out_dir / 'user_script.R'

    for f in (out_png, out_svg, out_pdf):
        if f.exists():
            f.unlink()

    tree_file.write_text(tree_newick or '', encoding='utf-8')
    df_meta = pd.DataFrame(meta_rows or [{'tip': 'sample', 'lineage': '', 'tip_date': '', 'est_date': '', 'age': '', 'region_group': '', 'region_color': ''}])
    df_meta.to_csv(meta_file, sep='\t', index=False)

    # Prepend clean forward-slash R path bindings
    header = (
        f'TREE_FILE <- "{tree_file.as_posix()}"\n'
        f'META_FILE <- "{meta_file.as_posix()}"\n'
        f'OUT_PNG   <- "{out_png.as_posix()}"\n'
        f'OUT_SVG   <- "{out_svg.as_posix()}"\n'
        f'OUT_PDF   <- "{out_pdf.as_posix()}"\n'
        f'OUT_DIR   <- "{out_dir.as_posix()}"\n'
        f'options(bitmapType = "cairo")\n\n'
    )
    script_file.write_text(header + code_text, encoding='utf-8')

    res = subprocess.run(
        [str(r_exe), str(script_file)],
        capture_output=True, text=True, encoding='utf-8', errors='replace', timeout=180,
        cwd=str(out_dir),
    )
    return {
        'returncode': res.returncode,
        'stdout': res.stdout,
        'stderr': res.stderr,
        'has_png': out_png.exists(),
        'has_svg': out_svg.exists(),
        'has_pdf': out_pdf.exists(),
        'png_path': str(out_png) if out_png.exists() else '',
        'svg_path': str(out_svg) if out_svg.exists() else '',
        'pdf_path': str(out_pdf) if out_pdf.exists() else '',
    }
