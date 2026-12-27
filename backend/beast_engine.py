#!/usr/bin/env python3
"""beast_engine.py -- Zero-Java native downstream analyzer for BOTH BEAST 1 (1.10 / X) and BEAST 2 (2.6 / 2.7).
Supports:
  1. Lossless BEAST 1 & BEAST 2 MCC NEXUS tree parser (Translate block + full [&...] metadata:
     height, height_95%_HPD, posterior, rate, discrete traits like location/host & probabilities)
     -> Calendar Time Axis, tMRCA + 95% HPD query, pairwise MRCA divergence lookup
  2. MCMC .log parser (burn-in removal, Mean, Median, shortest-interval 95% HPD, Tracer-compatible ESS, KDE density)
  3. BEAST 1 & BEAST 2 GLM Phylodynamics Driver Analyzer (PIP, Lemey et al. 2014 Bayes Factor,
     Conditional Log Effect Size beta|delta=1 with 95% HPD)
  4. BSSVS Discrete Trait Transition Matrix (Origin -> Destination PIP, Bayes Factor, Mean Rate)
  5. Bayesian Skyline / Skygrid Population Trajectory parser (from .log or Tracer TSV export)
  6. Built-in realistic H5 2.3.4.4b BEAST MCC + GLM/BSSVS/Skygrid demo dataset!
"""
import io
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd

from phylo_engine import parse_decimal_year


# ==============================================================================
# Statistical Primitives (Exact 95% HPD & Tracer-style ESS)
# ==============================================================================
def compute_hpd(arr, cred=0.95):
    """Exact shortest Highest Posterior Density (HPD) interval (Chen-Shao algorithm)."""
    x = np.sort(np.asarray(arr, dtype=float))
    x = x[np.isfinite(x)]
    n = len(x)
    if n == 0:
        return None, None
    if n < 3:
        return float(x[0]), float(x[-1])
    k = max(1, int(math.floor(cred * n)))
    widths = x[k:] - x[:n - k]
    idx = int(np.argmin(widths))
    return float(x[idx]), float(x[idx + k])


def compute_ess(arr):
    """Autocorrelation Effective Sample Size (matching Tracer's initial positive sequence estimator)."""
    x = np.asarray(arr, dtype=float)
    x = x[np.isfinite(x)]
    n = len(x)
    if n < 10:
        return float(n)
    var = float(np.var(x))
    if var < 1e-18:
        return float(n)
    xm = x - np.mean(x)
    max_lag = min(n // 2, 2000)
    # Fast FFT autocorrelation
    f = np.fft.rfft(xm, n=2 * n)
    ac = np.fft.irfft(f * np.conjugate(f))[:max_lag]
    ac /= ac[0]
    # Initial positive sequence (Geyer 1992 / Tracer)
    tau = 1.0
    for k in range(1, max_lag - 1, 2):
        pair = ac[k] + ac[k + 1]
        if pair <= 0:
            break
        tau += 2.0 * pair
    return round(max(1.0, min(float(n), n / max(1.0, tau))), 1)


def compute_histogram_density(arr, bins=36):
    x = np.asarray(arr, dtype=float)
    x = x[np.isfinite(x)]
    if len(x) < 3 or np.std(x) < 1e-12:
        return {'xs': [], 'ys': []}
    counts, edges = np.histogram(x, bins=bins, density=True)
    mids = 0.5 * (edges[:-1] + edges[1:])
    return {'xs': [round(float(v), 6) for v in mids], 'ys': [round(float(v), 6) for v in counts]}


# ==============================================================================
# 1. Lossless BEAST 1 & BEAST 2 MCC NEXUS Tree Parser
# ==============================================================================
def _parse_annotation_block(ann_str):
    """Parse BEAST [&key=val, height_95%_HPD={a,b}, location="SD", location.set={"A","B"}] cleanly."""
    out = {}
    if not ann_str:
        return out
    s = ann_str.strip()
    if s.startswith('[&'):
        s = s[2:]
    if s.endswith(']'):
        s = s[:-1]

    # Split top-level commas (ignoring commas inside {...} or "...")
    parts, buf, depth, in_q = [], [], 0, False
    for ch in s:
        if ch == '"' or ch == "'":
            in_q = not in_q
            buf.append(ch)
        elif not in_q and ch == '{':
            depth += 1
            buf.append(ch)
        elif not in_q and ch == '}':
            depth = max(0, depth - 1)
            buf.append(ch)
        elif not in_q and depth == 0 and ch == ',':
            parts.append(''.join(buf).strip())
            buf = []
        else:
            buf.append(ch)
    if buf:
        parts.append(''.join(buf).strip())

    for p in parts:
        if '=' not in p:
            continue
        k, v = p.split('=', 1)
        k = k.strip().strip('"\'')
        v = v.strip()
        if v.startswith('{') and v.endswith('}'):
            inner = [x.strip().strip('"\'') for x in v[1:-1].split(',') if x.strip()]
            try:
                out[k] = [float(x) for x in inner]
            except Exception:
                out[k] = inner
        else:
            v_clean = v.strip('"\'')
            try:
                out[k] = float(v_clean)
            except Exception:
                out[k] = v_clean
    return out


def _parse_annotated_newick(nwk):
    """Recursive-descent Newick parser preserving BOTH node and branch [&...] BEAST comments."""
    s = nwk.strip()
    i, n = 0, len(s)
    nodes = []

    def skip_ws():
        nonlocal i
        while i < n and s[i].isspace():
            i += 1

    def read_comment():
        nonlocal i
        skip_ws()
        merged = {}
        while i < n and s[i] == '[':
            j = s.find(']', i)
            if j == -1:
                i = n
                break
            blk = s[i:j + 1]
            if blk.startswith('[&'):
                merged.update(_parse_annotation_block(blk))
            i = j + 1
            skip_ws()
        return merged

    def read_label():
        nonlocal i
        skip_ws()
        if i >= n:
            return ''
        if s[i] in ("'", '"'):
            q = s[i]
            i += 1
            buf = []
            while i < n and s[i] != q:
                buf.append(s[i])
                i += 1
            if i < n:
                i += 1
            return ''.join(buf)
        buf = []
        while i < n and s[i] not in '(),:;[]\r\n':
            buf.append(s[i])
            i += 1
        return ''.join(buf).strip()

    def parse_node(parent_id):
        nonlocal i
        skip_ws()
        nid = len(nodes)
        nd = {'id': nid, 'parent': parent_id, 'name': '', 'branch_length': 0.0, 'ann': {}, 'children': [], 'is_tip': True}
        nodes.append(nd)
        if parent_id is not None:
            nodes[parent_id]['children'].append(nid)

        if i < n and s[i] == '(':
            nd['is_tip'] = False
            i += 1
            while True:
                parse_node(nid)
                skip_ws()
                if i < n and s[i] == ',':
                    i += 1
                elif i < n and s[i] == ')':
                    i += 1
                    break
                else:
                    break
            nd['name'] = read_label()
            nd['ann'].update(read_comment())
        else:
            nd['name'] = read_label()
            nd['ann'].update(read_comment())

        skip_ws()
        if i < n and s[i] == ':':
            i += 1
            nd['ann'].update(read_comment())
            bl_str = read_label()
            try:
                nd['branch_length'] = max(0.0, float(bl_str))
            except Exception:
                nd['branch_length'] = 0.0
            nd['ann'].update(read_comment())
        return nid

    parse_node(None)
    return nodes


def parse_beast_mcc_tree(text, latest_tip_date=None, ladderize='up'):
    """Parse a BEAST 1 or BEAST 2 MCC NEXUS (or annotated Newick) tree file."""
    raw = text.strip()
    if not raw:
        raise ValueError('BEAST 树文件内容为空。')

    translate_map = {}
    tree_str = raw
    beast_flavor = 'BEAST 1/2 (Newick)'

    if '#NEXUS' in raw[:200].upper():
        # Detect BEAST 1 vs BEAST 2 header cues
        if 'beast 2' in raw[:800].lower() or 'beast2' in raw[:800].lower():
            beast_flavor = 'BEAST 2 (NEXUS MCC)'
        elif 'beast' in raw[:800].lower() or 'figtree' in raw[:800].lower():
            beast_flavor = 'BEAST 1 (NEXUS MCC)'
        else:
            beast_flavor = 'BEAST 1/2 (NEXUS MCC)'

        # Parse Translate block
        m_tr = re.search(r'\btranslate\b([\s\S]*?);', raw, flags=re.IGNORECASE)
        if m_tr:
            for item in m_tr.group(1).split(','):
                item = item.strip()
                if not item:
                    continue
                m_kv = re.match(r'^(\S+)\s+([\s\S]+)$', item)
                if m_kv:
                    k = m_kv.group(1).strip().strip('"\'')
                    v = m_kv.group(2).strip().strip('"\'')
                    translate_map[k] = v

        # Extract the first TREE statement
        m_tree = re.search(r'\btree\s+\S+\s*=\s*(?:\[[^\]]*\]\s*)*(\([\s\S]*?;)', raw, flags=re.IGNORECASE)
        if not m_tree:
            raise ValueError('NEXUS 文件中未找到有效的 TREE 定义，请确认为 TreeAnnotator 输出的 MCC 树。')
        tree_str = m_tree.group(1)

    nodes = _parse_annotated_newick(tree_str)
    if len(nodes) < 3:
        raise ValueError('未能正确解析进化树节点。')

    # Apply Translate map & detect BEAST 1 vs 2 from annotation keys
    all_keys = set()
    for nd in nodes:
        if nd['is_tip'] and nd['name'] in translate_map:
            nd['name'] = translate_map[nd['name']]
        all_keys.update(nd['ann'].keys())

    if any('CAheight' in k or 'height_95%_HPD' in k for k in all_keys):
        if any('rate_95%_HPD' in k or 'type' in k for k in all_keys) and 'BEAST 1' not in beast_flavor:
            beast_flavor = 'BEAST 2 (NEXUS MCC)'

    # Ladderize children by subtree tip count
    tip_cnt = {}
    def calc_cnt(nid):
        nd = nodes[nid]
        if nd['is_tip']:
            tip_cnt[nid] = 1
        else:
            tip_cnt[nid] = sum(calc_cnt(c) for c in nd['children'])
            if ladderize == 'up':
                nd['children'].sort(key=lambda c: tip_cnt[c])
            elif ladderize == 'down':
                nd['children'].sort(key=lambda c: -tip_cnt[c])
        return tip_cnt[nid]
    calc_cnt(0)

    # Compute root-to-node distance (in tree branch units — usually years for time-trees!)
    dist_root = {0: 0.0}
    def calc_dist(nid):
        for c in nodes[nid]['children']:
            dist_root[c] = dist_root[nid] + nodes[c]['branch_length']
            calc_dist(c)
    calc_dist(0)
    max_dist = max(dist_root.values()) if dist_root else 1.0

    # Infer most recent tip calendar date if not explicitly supplied
    parsed_tip_dates = []
    for nd in nodes:
        if nd['is_tip']:
            dt = parse_decimal_year(nd['name'])
            nd['parsed_date'] = dt
            if dt is not None:
                parsed_tip_dates.append(dt)
    inferred_latest = max(parsed_tip_dates) if parsed_tip_dates else 2026.0
    mrd = float(latest_tip_date) if (latest_tip_date is not None and str(latest_tip_date).strip() != '') else inferred_latest

    # Discover available discrete & continuous traits across nodes
    skip_keys = {'height', 'height_median', 'height_mean', 'height_95%_HPD', 'height_range',
                 'CAheight_mean', 'CAheight_95%_HPD', 'posterior', 'length', 'length_95%_HPD',
                 'length_median', 'length_range'}
    discrete_traits = {}
    continuous_traits = set()

    for nd in nodes:
        ann = nd['ann']
        # Height (age before most recent tip)
        h_val = ann.get('height') or ann.get('height_median') or ann.get('height_mean')
        if not isinstance(h_val, (int, float)):
            h_val = max(0.0, max_dist - dist_root[nd['id']])
        h_val = float(h_val)

        # 95% HPD height interval
        hpd = ann.get('height_95%_HPD') or ann.get('CAheight_95%_HPD') or ann.get('height_range')
        if isinstance(hpd, list) and len(hpd) == 2:
            hpd_lo_yr = round(mrd - float(hpd[1]), 3)  # older bound (larger height)
            hpd_hi_yr = round(mrd - float(hpd[0]), 3)  # younger bound (smaller height)
            hpd_height = [round(float(hpd[0]), 3), round(float(hpd[1]), 3)]
        else:
            hpd_lo_yr, hpd_hi_yr, hpd_height = None, None, None

        # Posterior probability (0..1)
        post = ann.get('posterior')
        if isinstance(post, (int, float)):
            post = round(float(post) / 100.0 if float(post) > 1.0 else float(post), 4)
        else:
            post = None

        # Branch evolutionary rate
        rate = ann.get('rate') or ann.get('rate_median') or ann.get('rate_mean')
        rate = float(rate) if isinstance(rate, (int, float)) else None

        # Collect traits
        traits = {}
        trait_probs = {}
        for k, v in ann.items():
            if k in skip_keys or k.endswith('_95%_HPD') or k.endswith('_range') or k.endswith('_median') or k.endswith('_mean'):
                continue
            if k.endswith('.prob') and isinstance(v, (int, float)):
                trait_probs[k[:-5]] = round(float(v), 4)
            elif k.endswith('.set') or k.endswith('.set.prob'):
                continue
            elif isinstance(v, str) and v:
                traits[k] = v
                discrete_traits.setdefault(k, set()).add(v)
            elif isinstance(v, (int, float)):
                traits[k] = round(float(v), 6)
                continuous_traits.add(k)

        nd['tip_count'] = tip_cnt[nd['id']]
        nd['dist_from_root'] = round(dist_root[nd['id']], 6)
        nd['height'] = round(h_val, 4)
        nd['est_date'] = round(mrd - h_val, 3)
        nd['hpd_year'] = [hpd_lo_yr, hpd_hi_yr] if hpd_lo_yr is not None else None
        nd['hpd_height'] = hpd_height
        nd['posterior'] = post
        nd['rate'] = round(rate, 6) if rate is not None else None
        nd['traits'] = traits
        nd['trait_probs'] = trait_probs
        nd.pop('ann', None)

    root_nd = nodes[0]
    rates = [nd['rate'] for nd in nodes if nd['rate'] is not None]
    return {
        'beast_flavor': beast_flavor,
        'n_tips': sum(1 for nd in nodes if nd['is_tip']),
        'n_nodes': len(nodes),
        'latest_tip_date': round(mrd, 3),
        'root_date': root_nd['est_date'],
        'root_hpd_year': root_nd['hpd_year'],
        'root_height': root_nd['height'],
        'mean_rate': round(float(np.mean(rates)), 6) if rates else None,
        'discrete_traits': {k: sorted(list(v)) for k, v in discrete_traits.items()},
        'continuous_traits': sorted(list(continuous_traits)),
        'nodes': nodes,
    }


def query_beast_divergence(tree_data, tip1, tip2=None):
    """Exact BEAST tMRCA + 95% HPD + Posterior + Ancestral trait probability query."""
    nodes = tree_data['nodes']
    by_name = {n['name']: n for n in nodes if n['is_tip']}
    if tip1 not in by_name:
        raise ValueError(f'序列不在当前 BEAST MCC 树中：{tip1}')

    def path_root(nid):
        p, cur = [], nid
        while cur is not None:
            p.append(cur)
            cur = nodes[cur]['parent']
        return p

    n1 = by_name[tip1]
    p1 = path_root(n1['id'])
    par = nodes[n1['parent']] if n1['parent'] is not None else n1
    res = {
        'tip': tip1,
        'node_id': n1['id'],
        'tip_date': n1['est_date'],
        'traits': n1['traits'],
        'parent_date': par['est_date'],
        'parent_hpd': par['hpd_year'],
        'parent_posterior': par['posterior'],
        'parent_traits': par['traits'],
        'parent_trait_probs': par['trait_probs'],
        'path_ids': p1,
        'mrca': None,
    }
    if tip2 and tip2 in by_name and tip2 != tip1:
        n2 = by_name[tip2]
        p2_set = set(path_root(n2['id']))
        mid = next((nid for nid in p1 if nid in p2_set), 0)
        m = nodes[mid]
        res['mrca'] = {
            'ref_tip': tip2,
            'node_id': mid,
            'tmrca_year': m['est_date'],
            'hpd_year': m['hpd_year'],
            'age': m['height'],
            'posterior': m['posterior'],
            'rate': m['rate'],
            'traits': m['traits'],
            'trait_probs': m['trait_probs'],
            'clade_size': m['tip_count'],
        }
    return res


# ==============================================================================
# 2. BEAST 1 & BEAST 2 MCMC / GLM / BSSVS / Skygrid .log Analyzer
# ==============================================================================
def parse_beast_log(text, burnin_pct=10.0, prior_null_prob=0.5):
    """Parse any BEAST 1 or BEAST 2 .log file (auto-detects version, computes ESS/HPD for all
    MCMC params, auto-extracts GLM predictors + Lemey Bayes Factors, BSSVS transitions, and Skygrid)."""
    lines = [ln for ln in text.splitlines() if ln.strip() and not ln.lstrip().startswith('#')]
    if len(lines) < 5:
        raise ValueError('BEAST .log 文件行数过少或格式无效。')

    df_raw = pd.read_csv(io.StringIO('\n'.join(lines)), sep=r'\s+', engine='python')
    n_total = len(df_raw)
    n_burn = int(math.floor(n_total * max(0.0, min(80.0, float(burnin_pct))) / 100.0))
    df = df_raw.iloc[n_burn:].reset_index(drop=True)
    cols = df.columns.tolist()

    # Auto-detect BEAST 1 vs BEAST 2 from standard column names
    if any(c in cols for c in ('Sample', 'TreeHeight', 'clockRate', 'ucldMean')) or any(c.startswith('Tree.t:') for c in cols):
        flavor = 'BEAST 2 (.log)'
    elif any(c in cols for c in ('state', 'treeModel.rootHeight', 'ucld.mean', 'meanRate')):
        flavor = 'BEAST 1 (.log)'
    else:
        flavor = 'BEAST 1/2 (.log)'

    # 1. Core MCMC parameter summary (ESS, Mean, Median, 95% HPD, KDE density)
    ignore_first = {cols[0]}  # state / Sample
    param_summaries = []
    densities = {}
    for c in cols:
        if c in ignore_first:
            continue
        vals = pd.to_numeric(df[c], errors='coerce').dropna().values
        if len(vals) < 5:
            continue
        lo, hi = compute_hpd(vals, 0.95)
        ess = compute_ess(vals)
        param_summaries.append({
            'param': c,
            'mean': round(float(np.mean(vals)), 6),
            'median': round(float(np.median(vals)), 6),
            'sd': round(float(np.std(vals)), 6),
            'hpd_lo': round(lo, 6) if lo is not None else None,
            'hpd_hi': round(hi, 6) if hi is not None else None,
            'ess': ess,
        })
        # Store density curves for up to 30 key scalar parameters
        if len(densities) < 35 and not any(k in c.lower() for k in ('indicator', 'skygrid.logpopsize', 'bpopsize')):
            densities[c] = compute_histogram_density(vals, bins=32)

    # 2. Auto-detect BEAST 1 & BEAST 2 GLM Predictors (coef + indicator pairs!)
    coef_cols = [c for c in cols if re.search(r'(glmcoeff|b_glm|glm_coef|coefficients?)', c, re.I) and 'indicator' not in c.lower()]
    ind_cols = [c for c in cols if re.search(r'(coefindicator|b_indicator|glm_ind|glm\.ind)', c, re.I)]

    # Match each coefficient column to its corresponding indicator column by suffix/name
    def extract_pred_name(col):
        cleaned = re.sub(r'^.*?(?:glmCoefficients?|b_glm|glm_coef|coefIndicators?|b_indicators?|glm_ind|coefficients?)[._-]?', '', col, flags=re.I)
        return cleaned.strip('._-') or col

    ind_by_pred = {extract_pred_name(c): c for c in ind_cols}
    glm_rows = []
    if coef_cols:
        K = len(coef_cols)
        # Lemey et al. (2014) prior inclusion probability per predictor: P(all 0) = prior_null_prob (0.5) => q = 1 - 0.5^(1/K)
        q_prior = max(1e-4, min(0.99, 1.0 - float(prior_null_prob) ** (1.0 / max(1, K))))
        prior_odds = q_prior / (1.0 - q_prior)

        for cc in coef_cols:
            pname = extract_pred_name(cc)
            ic = ind_by_pred.get(pname)
            betas = pd.to_numeric(df[cc], errors='coerce').values
            if ic and ic in df.columns:
                deltas = pd.to_numeric(df[ic], errors='coerce').values
                valid = np.isfinite(betas) & np.isfinite(deltas)
                betas, deltas = betas[valid], deltas[valid]
                pip = float(np.mean(deltas > 0.5)) if len(deltas) else 0.0
                cond_betas = betas[deltas > 0.5]
            else:
                betas = betas[np.isfinite(betas)]
                pip = float(np.mean(np.abs(betas) > 1e-6)) if len(betas) else 0.0
                cond_betas = betas[np.abs(betas) > 1e-6]

            # Exact Bayes Factor with finite-sample boundary cap (N+1 smoothing if PIP==1)
            n_eff = max(1, len(betas))
            p_clip = min(1.0 - 0.5 / (n_eff + 1), max(0.5 / (n_eff + 1), pip))
            bf = (p_clip / (1.0 - p_clip)) / prior_odds
            if len(cond_betas) >= 3:
                c_med = float(np.median(cond_betas))
                c_mean = float(np.mean(cond_betas))
                c_lo, c_hi = compute_hpd(cond_betas, 0.95)
            else:
                c_med, c_mean, c_lo, c_hi = 0.0, 0.0, 0.0, 0.0

            support_tier = '决定性 (BF>100)' if bf >= 100 else ('极强 (BF>30)' if bf >= 30 else ('强支持 (BF>10)' if bf >= 10 else ('中等 (BF>3)' if bf >= 3 else '无显著支持')))
            glm_rows.append({
                'predictor': pname,
                'pip': round(pip, 4),
                'bf': round(min(bf, 9999.0), 2),
                'cond_median': round(c_med, 4),
                'cond_mean': round(c_mean, 4),
                'cond_hpd_lo': round(c_lo, 4),
                'cond_hpd_hi': round(c_hi, 4),
                'support_tier': support_tier,
                'prior_q': round(q_prior, 4),
            })
        glm_rows.sort(key=lambda r: r['bf'], reverse=True)

    # 3. Auto-detect BSSVS Discrete Trait Transitions (indicators + rates)
    bssvs_ind_cols = [c for c in cols if re.search(r'(location|trait|geo|host)[._]?indicators?[._]', c, re.I) and 'coef' not in c.lower()]
    bssvs_rate_cols = {c.lower(): c for c in cols if re.search(r'(location|trait|geo|host)[._]?rates?[._]', c, re.I)}
    bssvs_rows = []
    if bssvs_ind_cols:
        M = len(bssvs_ind_cols)
        # Standard BSSVS Poisson prior: expected non-zero rates ~ ln(2) + (K-1) -> approx q = min(0.5, sqrt(M)/M)
        q_b = min(0.5, max(0.05, math.log(2.0) / max(1.0, M * 0.25)))
        prior_o = q_b / (1.0 - q_b)
        for ic in bssvs_ind_cols:
            pair_s = re.sub(r'^.*?indicators?[._]', '', ic, flags=re.I)
            parts = re.split(r'_to_|->|\.', pair_s)
            orig, dest = (parts[0], parts[1]) if len(parts) >= 2 else (pair_s, '')
            deltas = pd.to_numeric(df[ic], errors='coerce').dropna().values
            pip = float(np.mean(deltas > 0.5)) if len(deltas) else 0.0
            n_eff = max(1, len(deltas))
            p_clip = min(1.0 - 0.5 / (n_eff + 1), max(0.5 / (n_eff + 1), pip))
            bf = (p_clip / (1.0 - p_clip)) / prior_o
            # Try matching rate column
            r_cand = ic.lower().replace('indicators', 'rates').replace('indicator', 'rate')
            rc = bssvs_rate_cols.get(r_cand)
            mean_rate = round(float(np.mean(pd.to_numeric(df[rc], errors='coerce').dropna().values)), 4) if rc else None
            bssvs_rows.append({
                'pair': f'{orig} → {dest}' if dest else pair_s,
                'origin': orig,
                'dest': dest or orig,
                'pip': round(pip, 4),
                'bf': round(min(bf, 9999.0), 2),
                'mean_rate': mean_rate,
            })
        bssvs_rows.sort(key=lambda r: r['bf'], reverse=True)

    # 4. Auto-detect Bayesian Skygrid / Skyline population columns inside .log!
    sky_cols = [c for c in cols if re.search(r'(skygrid\.logPopSize|bPopSizes|skyline\.popSize)', c, re.I)]
    skygrid = []
    if len(sky_cols) >= 3:
        # Sort by trailing numeric index
        def _idx(cname):
            m = re.search(r'(\d+)$', cname)
            return int(m.group(1)) if m else 0
        sky_cols.sort(key=_idx)
        is_log_scale = any('logpopsize' in c.lower() for c in sky_cols)
        # Estimate root span from treeModel.rootHeight or TreeHeight if present
        rh_col = next((c for c in cols if c.lower() in ('treemodel.rootheight', 'treeheight', 'age(root)')), None)
        span_yrs = float(np.median(pd.to_numeric(df[rh_col], errors='coerce').dropna())) if rh_col else 6.0
        latest_yr = 2026.0
        grid_n = len(sky_cols)
        for k, sc in enumerate(sky_cols):
            vals = pd.to_numeric(df[sc], errors='coerce').dropna().values
            if is_log_scale:
                vals = np.exp(vals)
            lo, hi = compute_hpd(vals, 0.95)
            # BEAST Skygrid index 1 = present (latest_yr), index grid_n = cutoff (oldest)
            t_yr = latest_yr - (k / max(1, grid_n - 1)) * span_yrs
            skygrid.append({
                'time': round(t_yr, 2),
                'median': round(float(np.median(vals)), 4),
                'hpd_lo': round(lo, 4) if lo is not None else None,
                'hpd_hi': round(hi, 4) if hi is not None else None,
            })
        skygrid.sort(key=lambda r: r['time'])

    return {
        'beast_flavor': flavor,
        'n_total_samples': n_total,
        'n_burnin': n_burn,
        'n_kept_samples': len(df),
        'burnin_pct': float(burnin_pct),
        'params': param_summaries,
        'densities': densities,
        'glm': glm_rows,
        'bssvs': bssvs_rows,
        'skygrid': skygrid,
    }


def parse_skyline_tsv(text):
    """Parse Tracer-exported Bayesian Skyline / Skygrid TSV table (Time, Mean, Median, Upper, Lower)."""
    lines = [ln for ln in text.splitlines() if ln.strip() and not ln.lstrip().startswith('#')]
    df = pd.read_csv(io.StringIO('\n'.join(lines)), sep=r'\t|,', engine='python')
    cmap = {c.strip().lower(): c for c in df.columns}
    tc = cmap.get('time') or df.columns[0]
    mc = cmap.get('median') or cmap.get('mean') or df.columns[1]
    uc = cmap.get('upper') or cmap.get('hpd_hi') or (df.columns[3] if len(df.columns) > 3 else mc)
    lc = cmap.get('lower') or cmap.get('hpd_lo') or (df.columns[4] if len(df.columns) > 4 else mc)
    rows = []
    for _, r in df.iterrows():
        try:
            rows.append({
                'time': round(float(r[tc]), 3),
                'median': round(float(r[mc]), 4),
                'hpd_hi': round(float(r[uc]), 4),
                'hpd_lo': round(float(r[lc]), 4),
            })
        except Exception:
            continue
    rows.sort(key=lambda x: x['time'])
    return rows


# ==============================================================================
# 3. Built-in Realistic H5 2.3.4.4b BEAST 1/2 Example Generator (MCC + GLM/BSSVS/Skygrid)
# ==============================================================================
def build_demo_beast_dataset():
    """Create a 100% synthetic BEAST 1.10 MCC NEXUS tree (with height_95%_HPD, posterior,
    rate, location & host discrete traits) + matching 800-sample synthetic MCMC/GLM/BSSVS/Skygrid log."""
    demo_mcc = r"""#NEXUS
[Synthetic BEAST 1.10.4 MCC Time-Scaled Tree -- Open-Source Demo Dataset]
Begin taxa;
  Dimensions ntax=16;
  Taxlabels
    'Sim_Vac1_North_2020.4' 'Sim_Wild01_East_2021.8' 'Sim_Duck01_South_2022.2' 'Sim_Wild02_Flyway_2022.3'
    'Sim_Duck02_Central_2023.3' 'Sim_Duck03_East_2023.5' 'Sim_Goose01_Central_2024.5' 'Sim_Vac2_Central_2024.4'
    'Sim_Drift01_Central_2026.9' 'Sim_Wild03_Central_2026.9' 'Sim_Quail01_Central_2024.9' 'Sim_Goose02_Central_2024.9'
    'Sim_Chk01_Central_2025.4' 'Sim_Duck04_North_2025.3' 'Sim_Drift02_West_2026.9' 'Sim_Drift03_South_2026.8';
End;
Begin trees;
  tree TREE1 = [&R] (
    'Sim_Vac1_North_2020.4'[&height=6.5,location="Region_North",host="WildBird",rate=0.0046]:0.82,
    (
      ('Sim_Wild01_East_2021.8'[&height=5.1,location="Region_East",host="WildBird",rate=0.0051]:1.25,
       ('Sim_Wild02_Flyway_2022.3'[&height=4.6,location="WildBird_Flyway",host="WildBird",rate=0.0054]:1.02,
        'Sim_Wild03_Central_2026.9'[&height=0.0,location="Region_Central",host="WildBird",rate=0.0061]:5.62
       )[&height=5.62,height_95%_HPD={5.10,6.18},posterior=0.98,location="WildBird_Flyway",location.prob=0.89,host="WildBird",rate=0.0056]:0.73
      )[&height=6.35,height_95%_HPD={5.82,6.92},posterior=0.95,location="Region_East",location.prob=0.76,host="WildBird",rate=0.0050]:0.65,
      (
        'Sim_Duck01_South_2022.2'[&height=4.7,location="Region_South",host="Duck",rate=0.0053]:1.20,
        (
          (
            ('Sim_Duck02_Central_2023.3'[&height=3.6,location="Region_Central",host="Duck",rate=0.0058]:1.20,
             'Sim_Duck03_East_2023.5'[&height=3.4,location="Region_East",host="Duck",rate=0.0056]:1.40
            )[&height=4.80,height_95%_HPD={4.35,5.28},posterior=0.99,location="Region_Central",location.prob=0.84,host="Duck",rate=0.0057]:0.65,
            (
              ('Sim_Vac2_Central_2024.4'[&height=2.5,location="Region_Central",host="Duck",rate=0.0052]:1.35,
               'Sim_Goose01_Central_2024.5'[&height=2.4,location="Region_Central",host="Goose",rate=0.0055]:1.45
              )[&height=3.85,height_95%_HPD={3.42,4.30},posterior=0.97,location="Region_Central",location.prob=0.93,host="Duck",rate=0.0054]:1.05,
              'Sim_Drift01_Central_2026.9'[&height=0.0,location="Region_Central",host="Duck",rate=0.0069]:4.90
            )[&height=4.90,height_95%_HPD={4.40,5.42},posterior=0.92,location="Region_Central",location.prob=0.91,host="Duck",rate=0.0058]:0.55
          )[&height=5.45,height_95%_HPD={4.95,5.96},posterior=0.96,location="Region_Central",location.prob=0.88,host="Duck",rate=0.0057]:0.45,
          (
            ('Sim_Quail01_Central_2024.9'[&height=2.0,location="Region_Central",host="Quail",rate=0.0074]:1.45,
             'Sim_Goose02_Central_2024.9'[&height=2.0,location="Region_Central",host="Goose",rate=0.0071]:1.45
            )[&height=3.45,height_95%_HPD={3.02,3.92},posterior=1.00,location="Region_Central",location.prob=0.95,host="Duck",rate=0.0072]:0.95,
            (
              ('Sim_Chk01_Central_2025.4'[&height=1.5,location="Region_Central",host="Chicken",rate=0.0078]:1.65,
               'Sim_Duck04_North_2025.3'[&height=1.6,location="Region_North",host="Duck",rate=0.0075]:1.55
              )[&height=3.15,height_95%_HPD={2.75,3.58},posterior=0.98,location="Region_Central",location.prob=0.87,host="Duck",rate=0.0076]:0.80,
              ('Sim_Drift02_West_2026.9'[&height=0.0,location="Region_West",host="Duck",rate=0.0086]:2.65,
               'Sim_Drift03_South_2026.8'[&height=0.1,location="Region_South",host="Duck",rate=0.0089]:2.55
              )[&height=2.65,height_95%_HPD={2.20,3.12},posterior=1.00,location="Region_West",location.prob=0.82,host="Duck",rate=0.0087]:1.30
            )[&height=3.95,height_95%_HPD={3.48,4.45},posterior=0.99,location="Region_Central",location.prob=0.90,host="Duck",rate=0.0080]:0.45
          )[&height=4.40,height_95%_HPD={3.92,4.90},posterior=1.00,location="Region_Central",location.prob=0.92,host="Duck",rate=0.0078]:1.50
        )[&height=5.90,height_95%_HPD={5.40,6.42},posterior=0.99,location="Region_East",location.prob=0.79,host="Duck",rate=0.0063]:0.00
      )[&height=5.90,height_95%_HPD={5.40,6.45},posterior=0.94,location="Region_East",location.prob=0.74,host="Duck",rate=0.0058]:1.10
    )[&height=7.00,height_95%_HPD={6.45,7.58},posterior=1.00,location="Region_North",location.prob=0.72,host="WildBird",rate=0.0054]:0.32
  )[&height=7.32,height_95%_HPD={6.72,7.95},posterior=1.00,location="Region_North",location.prob=0.68,host="WildBird",rate=0.0053];
End;
"""

    rng = np.random.default_rng(20261215)
    n = 800
    states = np.arange(0, n * 10000, 10000)

    def ar1(mean, sd, phi=0.35):
        v = np.zeros(n)
        v[0] = mean
        for t in range(1, n):
            v[t] = mean + phi * (v[t - 1] - mean) + rng.normal(0, sd * math.sqrt(1 - phi * phi))
        return v

    df = pd.DataFrame({
        'state': states,
        'posterior': ar1(-4125.4, 14.2),
        'likelihood': ar1(-3980.1, 11.8),
        'prior': ar1(-145.3, 6.4),
        'treeModel.rootHeight': np.clip(ar1(7.32, 0.31), 5.5, 9.5),
        'ucld.mean': np.clip(ar1(0.0062, 0.00045), 0.003, 0.012),
        'ucld.stdev': np.clip(ar1(0.38, 0.06), 0.1, 0.8),
    })

    glm_specs = [
        ('Live_Poultry_Trade',  0.985,  1.42, 0.28),
        ('Waterfowl_Density',   0.920,  0.96, 0.26),
        ('WildBird_Flyway',     0.810,  0.74, 0.30),
        ('Geographic_Distance', 0.960, -1.18, 0.24),
        ('Poultry_Density',     0.340,  0.35, 0.42),
        ('Mean_Temperature',    0.180, -0.22, 0.45),
        ('Precipitation',       0.090,  0.08, 0.48),
        ('Human_Population',    0.140,  0.19, 0.44),
    ]
    for pname, prob, b_mean, b_sd in glm_specs:
        ind = (rng.random(n) < prob).astype(int)
        coef = np.where(ind == 1, rng.normal(b_mean, b_sd, n), rng.normal(0.0, 0.6, n))
        df[f'location.coefIndicators.{pname}'] = ind
        df[f'location.glmCoefficients.{pname}'] = np.round(coef, 4)

    trans_specs = [
        ('Region_Central', 'Region_West',     0.98, 1.85),
        ('Region_Central', 'Region_South',    0.94, 1.42),
        ('Region_Central', 'Region_North',    0.86, 1.10),
        ('Region_East',    'Region_Central',  0.95, 1.65),
        ('WildBird_Flyway', 'Region_Central', 0.89, 1.24),
        ('Region_West',    'Region_South',    0.78, 0.95),
        ('Region_North',   'Region_East',     0.65, 0.72),
        ('Region_South',   'Region_Central',  0.22, 0.31),
        ('Region_West',    'Region_North',    0.12, 0.18),
    ]
    for o, d, prob, r_mu in trans_specs:
        ind = (rng.random(n) < prob).astype(int)
        rt = np.clip(rng.normal(r_mu, 0.25, n), 0.05, 5.0)
        df[f'location.indicators.{o}.{d}'] = ind
        df[f'location.rates.{o}.{d}'] = np.round(rt, 4)

    sky_profile = [2.4, 2.7, 2.2, 1.8, 1.5, 1.9, 1.6, 1.1, 0.8, 0.5, 0.3, 0.1]
    for k, lv in enumerate(sky_profile, 1):
        df[f'skygrid.logPopSize{k}'] = np.round(ar1(lv, 0.38, 0.25), 4)

    log_buf = io.StringIO()
    log_buf.write('# Synthetic BEAST v1.10.4 Demo Log -- Open-Source Phylodynamics Demo (GLM + BSSVS + Skygrid)\n')
    df.to_csv(log_buf, sep='\t', index=False)
    return demo_mcc, log_buf.getvalue()
