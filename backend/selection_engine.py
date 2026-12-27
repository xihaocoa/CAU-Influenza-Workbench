#!/usr/bin/env python3
"""selection_engine.py -- Dual-engine codon selection pressure analyzer for H5 / H3 / H9 / H1 / H7 / Custom:
  1. Fast tree-free screening (frame-safe kappa-weighted binomial approx, Nei-Gojobori, sliding window, staged)
  2. Publication-grade local HyPhy 2.5 engine (Datamonkey-equivalent):
       SLAC, FEL, MEME, FUBAR, BUSTED, and aBSREL with automated codon alignment, ML tree inference,
       mature-protein coordinate mapping, and multi-method consensus synthesis.
"""
import csv
import io
import json
import math
import os
import re
import shutil
import subprocess
import time
from collections import Counter
from pathlib import Path

import numpy as np
from Bio import Phylo
from scipy.stats import binomtest, norm

from phylo_engine import parse_decimal_year, read_tree_text, win_to_wsl
from variation_engine import (
    CODON_TABLE, SUBTYPE_PRESETS, detect_start_offset, is_nucleotide_seq,
    make_aligner, parse_fasta_text, parse_range_string, translate_best_frame,
)

BASES = ('A', 'C', 'G', 'T')
TRANSITIONS = {('A', 'G'), ('G', 'A'), ('C', 'T'), ('T', 'C')}


def _codon_ns_sites(codon, kappa=3.5):
    """Exact expected nonsynonymous (N) and synonymous (S) mutational opportunities of a sense
    codon under a transition/transversion rate ratio kappa (Nei-Gojobori / SLAC weighting)."""
    aa0 = CODON_TABLE.get(codon)
    if not aa0 or aa0 == '*':
        return 0.0, 0.0
    n_wt, s_wt = 0.0, 0.0
    for pos in range(3):
        b0 = codon[pos]
        p_n, p_s, p_tot = 0.0, 0.0, 0.0
        for b1 in BASES:
            if b1 == b0:
                continue
            w = kappa if (b0, b1) in TRANSITIONS else 1.0
            c1 = codon[:pos] + b1 + codon[pos + 1:]
            aa1 = CODON_TABLE.get(c1, '*')
            if aa1 == '*':
                continue
            p_tot += w
            if aa1 == aa0:
                p_s += w
            else:
                p_n += w
        if p_tot > 0:
            n_wt += p_n / p_tot
            s_wt += p_s / p_tot
    return n_wt, s_wt


def _codon_pair_diff(c1, c2):
    """Count nonsynonymous & synonymous nucleotide changes between two sense codons (averaged across
    all shortest single-step mutational pathways, Nei & Gojobori 1986)."""
    if c1 == c2:
        return 0.0, 0.0, 0, 0
    diffs = [i for i in range(3) if c1[i] != c2[i]]
    ts = sum(1 for i in diffs if (c1[i], c2[i]) in TRANSITIONS)
    tv = len(diffs) - ts
    if len(diffs) == 1:
        is_syn = (CODON_TABLE.get(c1) == CODON_TABLE.get(c2))
        return (0.0, 1.0, ts, tv) if is_syn else (1.0, 0.0, ts, tv)
    # 2 or 3 differences: average over valid sense-codon pathways
    import itertools
    n_sum, s_sum, valid_paths = 0.0, 0.0, 0
    for perm in itertools.permutations(diffs):
        cur = c1
        pn, ps, ok = 0.0, 0.0, True
        for idx in perm:
            nxt = cur[:idx] + c2[idx] + cur[idx + 1:]
            if CODON_TABLE.get(nxt, '*') == '*':
                ok = False
                break
            if CODON_TABLE.get(nxt) == CODON_TABLE.get(cur):
                ps += 1.0
            else:
                pn += 1.0
            cur = nxt
        if ok:
            n_sum += pn
            s_sum += ps
            valid_paths += 1
    if valid_paths == 0:
        return (0.0, float(len(diffs)), ts, tv) if CODON_TABLE.get(c1) == CODON_TABLE.get(c2) else (float(len(diffs)), 0.0, ts, tv)
    return n_sum / valid_paths, s_sum / valid_paths, ts, tv


def _project_codons_to_ref(ref_prot, nt_seq, aligner, trim_edges=True):
    """Frame-safe codon projection: translates nt_seq in best reading frame, aligns translated AA to
    ref_prot, maps each aligned AA back to its EXACT source nucleotide triplet (preserving frame!),
    and optionally trims 3 boundary codons on partial Sanger reads to eliminate frameshift noise."""
    s = re.sub(r'[^ACGTN]', '', nt_seq.upper().replace('U', 'T'))
    best_fr, best_prot, best_sc = 0, '', -1e9
    for fr in (0, 1, 2):
        aa = [CODON_TABLE.get(s[i:i + 3], 'X') for i in range(fr, len(s) - 2, 3)]
        p = ''.join(aa)
        stops = p[:-1].count('*') if len(p) > 1 else 0
        sc = len(p) - stops * 120 + (50 if p.startswith('M') else 0)
        if sc > best_sc:
            best_sc, best_fr, best_prot = sc, fr, p.rstrip('*')

    codons_src = [s[best_fr + 3 * k: best_fr + 3 * k + 3] for k in range(len(best_prot))]
    L = len(ref_prot)
    out = [None] * L
    if not best_prot:
        return out

    if len(best_prot) < L * 0.85:
        from Bio.Align import PairwiseAligner
        loc = PairwiseAligner()
        loc.mode = 'local'
        loc.match_score = 3.0
        loc.mismatch_score = -1.5
        loc.open_gap_score = -6.0
        loc.extend_gap_score = -0.6
        best_aln = loc.align(ref_prot, best_prot)[0]
    else:
        best_aln = aligner.align(ref_prot, best_prot)[0]

    tb, qb = best_aln.aligned
    for (ts, te), (qs, qe) in zip(tb, qb):
        for k in range(int(te) - int(ts)):
            ti, qi = int(ts) + k, int(qs) + k
            if ti < L and qi < len(codons_src):
                c = codons_src[qi]
                if len(c) == 3 and all(b in 'ACGT' for b in c) and CODON_TABLE.get(c, '*') != '*':
                    out[ti] = c

    if trim_edges and len(best_prot) < L * 0.90:
        cov = [i for i, c in enumerate(out) if c is not None]
        if len(cov) > 20:
            for i in cov[:3] + cov[-3:]:
                if CODON_TABLE.get(out[i]) != ref_prot[i]:
                    out[i] = None
    return out


def analyze_selection_pressure(
    fasta_text,
    subtype='H5',
    start_offset=None,
    ha1_end=None,
    alpha=0.10,
    window_size=15,
    window_step=3,
    trim_edges=True,
    regions=None,
):
    """Run complete codon selection pressure analysis:
      1. Frame-safe codon alignment & kappa (ts/tv) estimation
      2. Per-site kappa-SLAC dN, dS, dN-dS, omega, binomial p-value (Positive / Purifying / Neutral)
      3. Whole-gene & Epitope vs Non-Epitope Nei-Gojobori omega + Z-test
      4. Sliding-window dN/dS curve
      5. Year-staged selection trajectory (auto-grouped by year from headers)
    """
    raw_recs = parse_fasta_text(fasta_text)
    nt_recs = [(nm, sq) for nm, sq in raw_recs if is_nucleotide_seq(sq) and len(sq) >= 150]
    if len(nt_recs) < 4:
        raise ValueError('选择压力分析需要至少 4 条核酸编码区 (CDS) 序列，请上传核苷酸 FASTA。')

    preset = SUBTYPE_PRESETS.get(subtype, SUBTYPE_PRESETS['Custom'])
    # Use longest full sequence (or primary reference strain if present) as reference coordinate frame
    ref_rec = next((r for r in nt_recs if 'vac1' in r[0].lower() or 'ref' in r[0].lower()), max(nt_recs, key=lambda r: len(r[1])))
    ref_full_prot = translate_best_frame(ref_rec[1])
    auto_off = detect_start_offset(ref_full_prot, subtype)
    used_off = auto_off if (start_offset is None or str(start_offset).strip() == '') else max(0, int(start_offset))
    ref_mat = ref_full_prot[used_off:]
    if not ref_mat:
        used_off = 0
        ref_mat = ref_full_prot
    max_l = len(ref_mat)
    L = min(int(preset.get('ha1_len', max_l)), max_l) if (ha1_end is None or str(ha1_end).strip() == '') else max(15, min(int(ha1_end), max_l))
    ref_target = ref_mat[:L]

    # Project all sequences onto mature codon coordinates 0..L-1
    aligner = make_aligner()
    codon_matrix = []
    years = []
    for nm, sq in nt_recs:
        cm = _project_codons_to_ref(ref_target, sq, aligner, trim_edges=trim_edges)
        if sum(1 for c in cm if c is not None) >= max(20, int(L * 0.25)):
            codon_matrix.append((nm, cm))
            years.append(parse_decimal_year(nm))

    n_seq = len(codon_matrix)
    if n_seq < 4:
        raise ValueError('有效投影的编码序列不足 4 条，请检查序列亚型或长度。')

    # Estimate global transition/transversion ratio kappa from modal-vs-observed codon differences
    total_ts, total_tv = 0, 0
    modal_codons = []
    for i in range(L):
        obs = [cm[i] for _, cm in codon_matrix if cm[i] is not None]
        if not obs:
            modal_codons.append(None)
            continue
        mc = Counter(obs).most_common(1)[0][0]
        modal_codons.append(mc)
        for c in set(obs):
            if c != mc:
                _, _, ts, tv = _codon_pair_diff(mc, c)
                total_ts += ts
                total_tv += tv
    kappa = round(max(1.0, min(15.0, (2.0 * total_ts) / max(1, total_tv))), 2)

    # Active antigenic site set for Epitope vs Non-Epitope stratification
    active_regions = regions if regions else preset['regions']
    site_to_region = {}
    for reg in active_regions:
        for p in parse_range_string(reg.get('ranges', '')):
            if 1 <= p <= L:
                site_to_region[p] = reg.get('name', 'Epitope')

    # Per-site kappa-SLAC scan (comparing observed unique/weighted substitutions against modal ancestor)
    site_rows = []
    tot_N_obs, tot_S_obs, tot_N_opp, tot_S_opp = 0.0, 0.0, 0.0, 0.0
    ep_N_obs, ep_S_obs, ep_N_opp, ep_S_opp = 0.0, 0.0, 0.0, 0.0
    non_N_obs, non_S_obs, non_N_opp, non_S_opp = 0.0, 0.0, 0.0, 0.0

    for i in range(L):
        obs = [cm[i] for _, cm in codon_matrix if cm[i] is not None]
        n_cov = len(obs)
        pos = i + 1
        reg_nm = site_to_region.get(pos, '')
        if n_cov < 4:
            site_rows.append({
                'pos': pos, 'ref_aa': ref_target[i], 'modal_aa': ref_target[i], 'region': reg_nm,
                'n_obs': 0.0, 's_obs': 0.0, 'dN': 0.0, 'dS': 0.0, 'dN_minus_dS': 0.0, 'omega': None,
                'p_value': 1.0, 'selection': 'Neutral', 'alleles': '',
            })
            continue

        cnt = Counter(obs)
        mc = cnt.most_common(1)[0][0]
        # Count distinct derived codon changes + square-root frequency weight (reduces clonal oversampling bias!)
        n_obs, s_obs = 0.0, 0.0
        for c, k in cnt.items():
            if c == mc:
                continue
            dn_c, ds_c, _, _ = _codon_pair_diff(mc, c)
            wt = 1.0 + math.log2(k)  # approximates independent events without huge clonal inflation
            n_obs += dn_c * wt
            s_obs += ds_c * wt

        # Expected N and S mutational opportunities averaged over observed codons
        ns_list = [_codon_ns_sites(c, kappa) for c in cnt.keys()]
        mean_N = float(np.mean([x[0] for x in ns_list]))
        mean_S = float(np.mean([x[1] for x in ns_list]))

        tot_N_obs += n_obs; tot_S_obs += s_obs; tot_N_opp += mean_N; tot_S_opp += mean_S
        if reg_nm:
            ep_N_obs += n_obs; ep_S_obs += s_obs; ep_N_opp += mean_N; ep_S_opp += mean_S
        else:
            non_N_obs += n_obs; non_S_obs += s_obs; non_N_opp += mean_N; non_S_opp += mean_S

        dN = n_obs / mean_N if mean_N > 1e-6 else 0.0
        dS = s_obs / mean_S if mean_S > 1e-6 else 0.0
        diff_ns = dN - dS
        omega = round(dN / dS, 3) if dS > 1e-6 else (round(dN / 0.15, 2) if dN > 0 else 0.0)

        # Two-sided exact binomial test under neutral expectation p_N = mean_N / (mean_N + mean_S)
        tot_ev = int(round(n_obs + s_obs))
        if tot_ev >= 2 and mean_N > 0 and mean_S > 0:
            p_exp = mean_N / (mean_N + mean_S)
            pval = float(binomtest(int(round(n_obs)), tot_ev, p=p_exp, alternative='two-sided').pvalue)
        else:
            pval = 1.0

        if pval <= alpha and diff_ns > 0:
            sel = 'Positive'
        elif pval <= alpha and diff_ns < 0:
            sel = 'Purifying'
        else:
            sel = 'Neutral'

        aa_cnt = Counter(CODON_TABLE.get(c, '?') for c in obs)
        aa_str = ', '.join(f'{a}:{k}' for a, k in aa_cnt.most_common(4))
        site_rows.append({
            'pos': pos, 'ref_aa': ref_target[i], 'modal_aa': CODON_TABLE.get(mc, '?'), 'region': reg_nm,
            'n_obs': round(n_obs, 2), 's_obs': round(s_obs, 2),
            'dN': round(dN, 3), 'dS': round(dS, 3), 'dN_minus_dS': round(diff_ns, 3),
            'omega': omega, 'p_value': round(pval, 5), 'selection': sel, 'alleles': aa_str,
        })

    def calc_block_omega(no, so, nopp, sopp):
        dn = no / max(1e-6, nopp)
        ds = so / max(1e-6, sopp)
        om = round(dn / ds, 3) if ds > 1e-6 else None
        # Z-test for departure from neutrality
        tot = no + so
        if tot >= 2 and nopp > 0 and sopp > 0:
            p0 = nopp / (nopp + sopp)
            z = (no - tot * p0) / math.sqrt(max(1e-9, tot * p0 * (1 - p0)))
            pv = round(float(2 * (1 - norm.cdf(abs(z)))), 5)
        else:
            z, pv = 0.0, 1.0
        return {'dN': round(dn, 4), 'dS': round(ds, 4), 'omega': om, 'N_obs': round(no, 1), 'S_obs': round(so, 1), 'z_score': round(z, 2), 'p_value': pv}

    # Sliding-window dN/dS profile
    w_sz = max(5, min(50, int(window_size)))
    w_st = max(1, min(15, int(window_step)))
    windows = []
    for s0 in range(0, max(1, L - w_sz + 1), w_st):
        chunk = site_rows[s0: s0 + w_sz]
        w_dn = sum(r['dN'] for r in chunk)
        w_ds = sum(r['dS'] for r in chunk)
        w_om = round(w_dn / w_ds, 3) if w_ds > 0.2 else (round(w_dn / 0.2, 3) if w_dn > 0 else 0.0)
        windows.append({
            'center': round(s0 + 1 + (w_sz - 1) / 2.0, 1),
            'start': s0 + 1,
            'end': min(L, s0 + w_sz),
            'omega': min(w_om, 5.0),
            'dN': round(w_dn / len(chunk), 3),
            'dS': round(w_ds / len(chunk), 3),
        })

    # Time-staged dN/dS breakdown (if sampling years detected in headers)
    staged = []
    valid_yrs = [int(math.floor(y)) for y in years if y is not None]
    if len(valid_yrs) >= 8 and (max(valid_yrs) - min(valid_yrs)) >= 2:
        bins_yr = sorted(set(valid_yrs))
        # Group into <= 5 clean contiguous year eras
        if len(bins_yr) <= 5:
            eras = [(str(y), y, y) for y in bins_yr]
        else:
            y0, y1 = min(bins_yr), max(bins_yr)
            step_y = max(1, math.ceil((y1 - y0 + 1) / 4))
            eras = []
            cur = y0
            while cur <= y1:
                nxt = min(y1, cur + step_y - 1)
                lbl = f'{cur}' if cur == nxt else f'{cur}–{nxt}'
                eras.append((lbl, cur, nxt))
                cur = nxt + 1

        for lbl, y_lo, y_hi in eras:
            sub_cm = [cm for (nm, cm), yr in zip(codon_matrix, years) if yr is not None and y_lo <= math.floor(yr) <= y_hi]
            if len(sub_cm) < 4:
                continue
            s_no, s_so, s_nopp, s_sopp = 0.0, 0.0, 0.0, 0.0
            for i in range(L):
                obs = [cm[i] for cm in sub_cm if cm[i] is not None]
                if len(obs) < 3:
                    continue
                cnt = Counter(obs)
                mc = cnt.most_common(1)[0][0]
                for c, k in cnt.items():
                    if c != mc:
                        dn_c, ds_c, _, _ = _codon_pair_diff(mc, c)
                        wt = 1.0 + math.log2(k)
                        s_no += dn_c * wt; s_so += ds_c * wt
                ns_l = [_codon_ns_sites(c, kappa) for c in cnt.keys()]
                s_nopp += float(np.mean([x[0] for x in ns_l]))
                s_sopp += float(np.mean([x[1] for x in ns_l]))
            blk = calc_block_omega(s_no, s_so, s_nopp, s_sopp)
            blk.update({'stage': lbl, 'n_seqs': len(sub_cm)})
            staged.append(blk)

    pos_sites = [r for r in site_rows if r['selection'] == 'Positive']
    pur_sites = [r for r in site_rows if r['selection'] == 'Purifying']

    return {
        'subtype': subtype,
        'n_seqs': n_seq,
        'start_offset': used_off,
        'ha1_len': L,
        'kappa': kappa,
        'alpha': float(alpha),
        'global_stats': calc_block_omega(tot_N_obs, tot_S_obs, tot_N_opp, tot_S_opp),
        'epitope_stats': calc_block_omega(ep_N_obs, ep_S_obs, ep_N_opp, ep_S_opp),
        'non_epitope_stats': calc_block_omega(non_N_obs, non_S_obs, non_N_opp, non_S_opp),
        'n_positive': len(pos_sites),
        'n_purifying': len(pur_sites),
        'positive_sites': pos_sites,
        'sites': site_rows,
        'windows': windows,
        'staged': staged,
        'regions': active_regions,
    }


# ==============================================================================
# ENGINE 2: Local HyPhy 2.5 Multi-Method Suite (SLAC / FEL / MEME / FUBAR / BUSTED / aBSREL)
# ==============================================================================
HYPHY_METHOD_META = {
    'slac':   {'name': 'SLAC',   'type': 'site',   'mode': '持续性 (Pervasive)', 'desc': '基于进化树最大似然祖先重构的经典计数法，假阳性低'},
    'fubar':  {'name': 'FUBAR',  'type': 'site',   'mode': '持续性 (Pervasive)', 'desc': '贝叶斯后验概率 (PP) 推断，速度快且灵敏度高于 SLAC'},
    'fel':    {'name': 'FEL',    'type': 'site',   'mode': '持续性 (Pervasive)', 'desc': '固定效应最大似然 LRT 检验，统计严谨、经典稳健'},
    'meme':   {'name': 'MEME',   'type': 'site',   'mode': '偶发性 (Episodic)',  'desc': '混合效应模型，专抓特定分支/时期的抗原逃逸正选择爆发位点'},
    'busted': {'name': 'BUSTED', 'type': 'gene',   'mode': '基因整体偶发',       'desc': '检验整个基因在进化史上是否至少存在一个受正选择的位点/分支'},
    'absrel': {'name': 'aBSREL', 'type': 'branch', 'mode': '分支级偶发',         'desc': '自适应分支-位点模型，识别哪些特定谱系分支经历了正选择'},
}

HYPHY_EXEC_ORDER = ['slac', 'fubar', 'fel', 'meme', 'busted', 'absrel']


def _clean_wsl_text(txt):
    """Strip UTF-16LE WSL localhost-proxy warnings and ANSI escape codes from subprocess output."""
    if not txt:
        return ''
    s = txt.replace('\x00', '')
    s = re.sub(r'\x1b\[[0-9;]*[A-Za-z]', '', s)
    lines = []
    for ln in s.splitlines():
        low = ln.lower()
        if 'wsl:' in low and ('localhost' in low or 'nat' in low or 'proxy' in low or '镜像' in ln):
            continue
        lines.append(ln)
    return '\n'.join(lines)


def _safe_float(v, default=None):
    try:
        f = float(v)
        return None if (math.isnan(f) or math.isinf(f)) else f
    except Exception:
        return default


def probe_hyphy(wsl_distro='Ubuntu-22.04'):
    """Detect native or WSL HyPhy executable and return version info."""
    for cand in ('hyphy', 'HYPHYMP'):
        hit = shutil.which(cand)
        if hit:
            ver = ''
            try:
                r = subprocess.run([hit, '--version'], stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=6)
                ver = _clean_wsl_text(r.stdout + '\n' + r.stderr).strip().splitlines()[0] if (r.stdout or r.stderr) else ''
            except Exception:
                pass
            return {'available': True, 'mode': 'native', 'exe': hit, 'version': ver}

    if os.name == 'nt' and shutil.which('wsl'):
        script = (
            'export PATH="$HOME/miniconda3/bin:$HOME/anaconda3/bin:/usr/local/bin:/usr/bin:$PATH"\n'
            'H=$(command -v hyphy || command -v HYPHYMP || true)\n'
            'if [ -n "$H" ]; then\n'
            '  echo "EXE=$H"\n'
            '  "$H" --version 2>&1 | head -n 1\n'
            'fi\n'
        )
        try:
            r = subprocess.run(
                ['wsl', '-d', wsl_distro, '--', 'bash', '-s'],
                input=script.encode('utf-8'), capture_output=True, timeout=12,
            )
            cleaned = _clean_wsl_text(r.stdout.decode('utf-8', errors='replace')).strip().splitlines()
            exe = ''
            ver = ''
            for ln in cleaned:
                if ln.startswith('EXE='):
                    exe = ln.split('=', 1)[1].strip()
                elif ln.strip() and not ver:
                    ver = ln.strip()
            if exe:
                return {'available': True, 'mode': 'wsl', 'exe': exe, 'version': ver, 'wsl_distro': wsl_distro}
        except Exception:
            pass
    return {'available': False, 'mode': None, 'exe': '', 'version': ''}


def _build_fast_nj_tree(aln_records, out_tree_path):
    """Pure-Python fallback Neighbor-Joining tree when FastTree is unavailable."""
    from Bio.Align import MultipleSeqAlignment
    from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord

    msa = MultipleSeqAlignment([SeqRecord(Seq(seq), id=sid) for sid, seq in aln_records])
    calc = DistanceCalculator('identity')
    dm = calc.get_distance(msa)
    tree = DistanceTreeConstructor().nj(dm)
    for cl in tree.find_clades():
        if cl.branch_length is None or cl.branch_length <= 0:
            cl.branch_length = 1e-5
    Phylo.write(tree, str(out_tree_path), 'newick')
    return out_tree_path


def _build_tree_for_hyphy(aln_path, aln_records, out_tree_path, wsl_distro='Ubuntu-22.04', log_cb=None):
    """Infer an unrooted GTR ML tree via FastTree (native or WSL), falling back to pure-Python NJ."""
    ft_native = shutil.which('fasttree') or shutil.which('FastTree')
    if ft_native:
        if log_cb:
            log_cb(f'[建树] 调用本机 FastTree ({ft_native}) 构建 GTR 最大似然进化树...')
        r = subprocess.run(
            [ft_native, '-nt', '-gtr', '-quiet', str(aln_path)],
            stdin=subprocess.DEVNULL, capture_output=True, text=True, encoding='utf-8', errors='replace', timeout=300,
        )
        if r.returncode == 0 and '(' in r.stdout and ';' in r.stdout:
            out_tree_path.write_text(r.stdout.strip() + '\n', encoding='utf-8')
            return 'FastTree (Native)'

    if os.name == 'nt' and shutil.which('wsl'):
        w_aln = win_to_wsl(aln_path)
        w_tree = win_to_wsl(out_tree_path)
        cmd_str = (
            'export PATH="$HOME/miniconda3/bin:$HOME/anaconda3/bin:/usr/local/bin:/usr/bin:$PATH"\n'
            'FT=$(command -v fasttree || command -v FastTree || true)\n'
            f'if [ -n "$FT" ]; then "$FT" -nt -gtr -quiet "{w_aln}" > "{w_tree}"; else exit 127; fi\n'
        )
        if log_cb:
            log_cb('[建树] 调用 WSL FastTree 构建 GTR 最大似然进化树...')
        r = subprocess.run(
            ['wsl', '-d', wsl_distro, '--', 'bash', '-s'],
            input=cmd_str.encode('utf-8'), capture_output=True, timeout=300,
        )
        if r.returncode == 0 and out_tree_path.exists() and out_tree_path.stat().st_size > 10:
            return 'FastTree (WSL)'

    if log_cb:
        log_cb('[建树] 未检测到 FastTree，自动使用内置 Python Neighbor-Joining 建树...')
    _build_fast_nj_tree(aln_records, out_tree_path)
    return 'Neighbor-Joining (Python)'


def _adapt_user_tree_to_ids(tree_text, name_to_id, out_tree_path):
    """Map an uploaded/Module-1 tree onto HyPhy safe sequence IDs if tips overlap cleanly."""
    tree, _ = read_tree_text(tree_text)
    norm = lambda s: re.sub(r'[^A-Za-z0-9]+', '_', str(s or '').strip()).strip('_').lower()
    norm_map = {norm(k): v for k, v in name_to_id.items()}

    matched_ids = set()
    to_prune = []
    for tip in tree.get_terminals():
        nm = str(tip.name or '').strip()
        sid = name_to_id.get(nm) or norm_map.get(norm(nm))
        if sid and sid not in matched_ids:
            tip.name = sid
            matched_ids.add(sid)
        else:
            to_prune.append(tip)

    if len(matched_ids) < max(4, int(0.8 * len(name_to_id))):
        return None, matched_ids

    for tip in to_prune:
        try:
            tree.prune(tip)
        except Exception:
            pass
    for cl in tree.find_clades():
        if cl != tree.root and (cl.branch_length is None or cl.branch_length <= 0):
            cl.branch_length = 1e-6
    Phylo.write(tree, str(out_tree_path), 'newick')
    return out_tree_path, matched_ids


def _prepare_hyphy_inputs(
    fasta_text,
    out_dir,
    subtype='H5',
    start_offset=None,
    ha1_end=None,
    trim_edges=True,
    dedup=True,
    tree_text=None,
    wsl_distro='Ubuntu-22.04',
    log_cb=None,
):
    """Build frame-safe codon alignment + matched Newick tree + exact mature-coordinate map for HyPhy."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    raw_recs = parse_fasta_text(fasta_text)
    nt_recs = [(nm, sq) for nm, sq in raw_recs if is_nucleotide_seq(sq) and len(sq) >= 150]
    if len(nt_recs) < 4:
        raise ValueError('HyPhy 选择压力分析需要至少 4 条核酸编码区 (CDS) 序列，请上传核苷酸 FASTA。')

    preset = SUBTYPE_PRESETS.get(subtype, SUBTYPE_PRESETS['Custom'])
    ref_rec = next((r for r in nt_recs if 'vac1' in r[0].lower() or 'ref' in r[0].lower()), max(nt_recs, key=lambda r: len(r[1])))
    ref_full_prot = translate_best_frame(ref_rec[1])
    auto_off = detect_start_offset(ref_full_prot, subtype)
    used_off = auto_off if (start_offset is None or str(start_offset).strip() == '') else max(0, int(start_offset))
    ref_mat = ref_full_prot[used_off:]
    if not ref_mat:
        used_off = 0
        ref_mat = ref_full_prot
    max_l = len(ref_mat)
    L = min(int(preset.get('ha1_len', max_l)), max_l) if (ha1_end is None or str(ha1_end).strip() == '') else max(15, min(int(ha1_end), max_l))
    ref_target = ref_mat[:L]

    if log_cb:
        log_cb(f'[比对] 正在对 {len(nt_recs)} 条序列执行读框安全密码子投影（{subtype}，偏移 {used_off} aa，长度 {L} aa）...')

    aligner = make_aligner()
    projected = []
    for nm, sq in nt_recs:
        cm = _project_codons_to_ref(ref_target, sq, aligner, trim_edges=trim_edges)
        if sum(1 for c in cm if c is not None) >= max(20, int(L * 0.25)):
            projected.append((nm, cm))

    n_valid = len(projected)
    if n_valid < 4:
        raise ValueError('有效投影的编码序列不足 4 条，请检查序列亚型或长度。')

    # Site-level amino acid metadata across ALL valid input sequences (before dedup, so allele counts stay true!)
    active_regions = preset['regions']
    site_to_region = {}
    for reg in active_regions:
        for p in parse_range_string(reg.get('ranges', '')):
            if 1 <= p <= L:
                site_to_region[p] = reg.get('name', 'Epitope')

    site_meta = {}
    for i in range(L):
        pos = i + 1
        obs_aa = [CODON_TABLE.get(cm[i], '?') for _, cm in projected if cm[i] is not None]
        cnt = Counter(obs_aa)
        modal_aa = cnt.most_common(1)[0][0] if cnt else ref_target[i]
        # Most frequent non-reference AA (for generating A136B labels when exporting to 3D crystal structure)
        alt_candidates = [(a, k) for a, k in cnt.most_common() if a != ref_target[i] and a not in ('?', '*', 'X')]
        alt_aa = alt_candidates[0][0] if alt_candidates else ''
        site_meta[pos] = {
            'pos': pos,
            'ref_aa': ref_target[i],
            'modal_aa': modal_aa,
            'alt_aa': alt_aa,
            'region': site_to_region.get(pos, ''),
            'alleles': ', '.join(f'{a}:{k}' for a, k in cnt.most_common(5)),
        }

    # Drop columns with 0 valid codons (HyPhy rejects all-gap codon columns)
    col_to_pos = []
    for i in range(L):
        if any(cm[i] is not None for _, cm in projected):
            col_to_pos.append(i + 1)
    if len(col_to_pos) < 5:
        raise ValueError('有效密码子位点过少，无法运行 HyPhy。')

    # Optional deduplication of identical codon alignments (official HyPhy recommendation!)
    kept = []
    if dedup:
        seen_seq = set()
        for nm, cm in projected:
            codon_str = ''.join(cm[p - 1] if cm[p - 1] is not None else '---' for p in col_to_pos)
            if codon_str not in seen_seq:
                seen_seq.add(codon_str)
                kept.append((nm, codon_str))
        if len(kept) < 4:
            kept = [(nm, ''.join(cm[p - 1] if cm[p - 1] is not None else '---' for p in col_to_pos)) for nm, cm in projected]
            if log_cb:
                log_cb(f'[去重] 唯一序列不足 4 条，已保留全部 {len(kept)} 条序列。')
        elif log_cb:
            log_cb(f'[去重] 去除完全相同编码序列：{n_valid} 株 → {len(kept)} 株唯一序列（加快 HyPhy 计算且不影响检验统计）。')
    else:
        kept = [(nm, ''.join(cm[p - 1] if cm[p - 1] is not None else '---' for p in col_to_pos)) for nm, cm in projected]

    id_to_name = {}
    name_to_id = {}
    aln_records = []
    for idx, (nm, codon_str) in enumerate(kept, start=1):
        sid = f'S{idx:04d}'
        id_to_name[sid] = nm
        name_to_id[nm] = sid
        aln_records.append((sid, codon_str))

    tree_path = out_dir / 'hyphy_tree.nwk'
    tree_source = ''
    if tree_text and tree_text.strip():
        adapted, matched_ids = _adapt_user_tree_to_ids(tree_text, name_to_id, tree_path)
        if adapted is not None:
            aln_records = [(sid, seq) for sid, seq in aln_records if sid in matched_ids]
            tree_source = f'用户/第1页进化树 (匹配 {len(aln_records)} 株)'
            if log_cb:
                log_cb(f'[树文件] 成功复用已有进化树，匹配 {len(aln_records)} 条序列。')
        elif log_cb:
            log_cb('[树文件] 已有树叶节点与当前序列匹配率不足 80%，将自动基于当前密码子比对重建 ML 进化树。')

    aln_path = out_dir / 'codon_aligned.fasta'
    aln_path.write_text(''.join(f'>{sid}\n{seq}\n' for sid, seq in aln_records), encoding='utf-8')
    (out_dir / 'sequence_id_map.json').write_text(json.dumps(id_to_name, indent=2, ensure_ascii=False), encoding='utf-8')

    if not tree_source:
        tree_source = _build_tree_for_hyphy(aln_path, aln_records, tree_path, wsl_distro=wsl_distro, log_cb=log_cb)

    return {
        'aln_path': aln_path,
        'tree_path': tree_path,
        'col_to_pos': col_to_pos,
        'site_meta': site_meta,
        'id_to_name': id_to_name,
        'n_input_seqs': n_valid,
        'n_unique_seqs': len(aln_records),
        'n_codons': len(col_to_pos),
        'tree_source': tree_source,
        'subtype': subtype,
        'start_offset': used_off,
        'ha1_len': L,
        'regions': active_regions,
    }


def _find_col(headers, patterns, fallback_idx):
    for idx, h in enumerate(headers):
        lbl = str(h[0] if isinstance(h, (list, tuple)) else h).lower()
        if any(p in lbl for p in patterns):
            return idx
    return fallback_idx


def _parse_hyphy_slac(jdata, col_to_pos, alpha=0.10):
    mle = jdata.get('MLE', {})
    headers = mle.get('headers', [])
    c0 = next(iter(mle.get('content', {}).values()), {})
    rows = c0.get('by-site', {}).get('AVERAGED', []) if isinstance(c0, dict) else (c0 if isinstance(c0, list) else [])
    i_ds = _find_col(headers, ['ds'], 5)
    i_dn = _find_col(headers, ['dn'], 6)
    i_diff = _find_col(headers, ['dn-ds'], 7)
    i_ppos = _find_col(headers, ['dn/ds > 1', '> 1'], 8)
    i_pneg = _find_col(headers, ['dn/ds < 1', '< 1'], 9)

    out = {}
    for k, row in enumerate(rows):
        if k >= len(col_to_pos) or not isinstance(row, list):
            continue
        pos = col_to_pos[k]
        ds = _safe_float(row[i_ds] if i_ds < len(row) else None, 0.0) or 0.0
        dn = _safe_float(row[i_dn] if i_dn < len(row) else None, 0.0) or 0.0
        diff = _safe_float(row[i_diff] if i_diff < len(row) else None, dn - ds)
        if diff is None:
            diff = dn - ds
        p_pos = _safe_float(row[i_ppos] if i_ppos < len(row) else None, 1.0)
        p_neg = _safe_float(row[i_pneg] if i_pneg < len(row) else None, 1.0)
        p_pos = 1.0 if p_pos is None else p_pos
        p_neg = 1.0 if p_neg is None else p_neg
        call = 'Positive' if p_pos <= alpha else ('Purifying' if p_neg <= alpha else 'Neutral')
        out[pos] = {
            'dS': round(ds, 4), 'dN': round(dn, 4), 'dN_minus_dS': round(diff, 4),
            'p_pos': round(p_pos, 5), 'p_neg': round(p_neg, 5), 'call': call,
        }
    return out


def _parse_hyphy_fel(jdata, col_to_pos, alpha=0.10):
    mle = jdata.get('MLE', {})
    headers = mle.get('headers', [])
    rows = next(iter(mle.get('content', {}).values()), [])
    i_a = _find_col(headers, ['alpha'], 0)
    i_b = _find_col(headers, ['beta'], 1)
    i_lrt = _find_col(headers, ['lrt'], 3)
    i_p = _find_col(headers, ['p-value'], 4)

    out = {}
    for k, row in enumerate(rows):
        if k >= len(col_to_pos) or not isinstance(row, list):
            continue
        pos = col_to_pos[k]
        a = _safe_float(row[i_a] if i_a < len(row) else None, 0.0) or 0.0
        b = _safe_float(row[i_b] if i_b < len(row) else None, 0.0) or 0.0
        lrt = _safe_float(row[i_lrt] if i_lrt < len(row) else None, 0.0) or 0.0
        pv = _safe_float(row[i_p] if i_p < len(row) else None, 1.0)
        pv = 1.0 if pv is None else pv
        if pv <= alpha and b > a:
            call = 'Positive'
        elif pv <= alpha and b < a:
            call = 'Purifying'
        else:
            call = 'Neutral'
        out[pos] = {
            'alpha': round(a, 4), 'beta': round(b, 4), 'lrt': round(lrt, 3),
            'p_value': round(pv, 5), 'call': call,
        }
    return out


def _parse_hyphy_meme(jdata, col_to_pos, alpha=0.10):
    mle = jdata.get('MLE', {})
    headers = mle.get('headers', [])
    rows = next(iter(mle.get('content', {}).values()), [])
    i_a = _find_col(headers, ['alpha'], 0)
    i_bp = _find_col(headers, ['beta<sup>+</sup>', 'beta+'], 3)
    i_pp = _find_col(headers, ['p<sup>+</sup>', 'p+'], 4)
    i_lrt = _find_col(headers, ['lrt'], 5)
    i_p = _find_col(headers, ['p-value'], 6)
    i_nb = _find_col(headers, ['branches'], 7)

    out = {}
    for k, row in enumerate(rows):
        if k >= len(col_to_pos) or not isinstance(row, list):
            continue
        pos = col_to_pos[k]
        a = _safe_float(row[i_a] if i_a < len(row) else None, 0.0) or 0.0
        bp = _safe_float(row[i_bp] if i_bp < len(row) else None, 0.0) or 0.0
        pp = _safe_float(row[i_pp] if i_pp < len(row) else None, 0.0) or 0.0
        lrt = _safe_float(row[i_lrt] if i_lrt < len(row) else None, 0.0) or 0.0
        pv = _safe_float(row[i_p] if i_p < len(row) else None, 1.0)
        pv = 1.0 if pv is None else pv
        nb = int(round(_safe_float(row[i_nb] if i_nb < len(row) else None, 0) or 0))
        call = 'Positive' if (pv <= alpha and bp > a) else 'Neutral'
        out[pos] = {
            'alpha': round(a, 4), 'beta_plus': round(bp, 4), 'p_plus': round(pp, 4),
            'lrt': round(lrt, 3), 'p_value': round(pv, 5), 'n_branches': nb, 'call': call,
        }
    return out


def _parse_hyphy_fubar(jdata, col_to_pos, pp_thr=0.90):
    mle = jdata.get('MLE', {})
    headers = mle.get('headers', [])
    rows = next(iter(mle.get('content', {}).values()), [])
    i_a = _find_col(headers, ['alpha'], 0)
    i_b = _find_col(headers, ['beta'], 1)
    i_diff = _find_col(headers, ['beta-alpha'], 2)
    i_pneg = _find_col(headers, ['alpha>beta'], 3)
    i_ppos = _find_col(headers, ['alpha<beta'], 4)
    i_bf = _find_col(headers, ['bayesfactor'], 5)

    out = {}
    for k, row in enumerate(rows):
        if k >= len(col_to_pos) or not isinstance(row, list):
            continue
        pos = col_to_pos[k]
        a = _safe_float(row[i_a] if i_a < len(row) else None, 0.0) or 0.0
        b = _safe_float(row[i_b] if i_b < len(row) else None, 0.0) or 0.0
        diff = _safe_float(row[i_diff] if i_diff < len(row) else None, b - a)
        if diff is None:
            diff = b - a
        pp_neg = _safe_float(row[i_pneg] if i_pneg < len(row) else None, 0.0) or 0.0
        pp_pos = _safe_float(row[i_ppos] if i_ppos < len(row) else None, 0.0) or 0.0
        bf = _safe_float(row[i_bf] if i_bf < len(row) else None, 0.0) or 0.0
        call = 'Positive' if pp_pos >= pp_thr else ('Purifying' if pp_neg >= pp_thr else 'Neutral')
        out[pos] = {
            'alpha': round(a, 4), 'beta': round(b, 4), 'beta_minus_alpha': round(diff, 4),
            'pp_pos': round(pp_pos, 4), 'pp_neg': round(pp_neg, 4), 'bf_pos': round(bf, 2), 'call': call,
        }
    return out


def _parse_hyphy_busted(jdata):
    tr = jdata.get('test results', {})
    p_val = _safe_float(tr.get('p-value'), 1.0)
    lrt = _safe_float(tr.get('LRT'), 0.0)
    rd = jdata.get('fits', {}).get('Unconstrained model', {}).get('Rate Distributions', {}).get('Test', {})
    classes = []
    if isinstance(rd, dict):
        for _, v in sorted(rd.items(), key=lambda x: str(x[0])):
            if isinstance(v, dict):
                classes.append({
                    'omega': round(_safe_float(v.get('omega'), 0.0) or 0.0, 4),
                    'proportion_pct': round((_safe_float(v.get('proportion'), 0.0) or 0.0) * 100.0, 2),
                })
    return {
        'p_value': round(p_val if p_val is not None else 1.0, 6),
        'lrt': round(lrt if lrt is not None else 0.0, 4),
        'significant': (p_val is not None and p_val <= 0.05),
        'rate_classes': classes,
    }


def _parse_hyphy_absrel(jdata, id_to_name, alpha=0.05):
    tr = jdata.get('test results', {})
    ba = jdata.get('branch attributes', {}).get('0', {})
    branches = []
    for bkey, info in ba.items():
        if not isinstance(info, dict):
            continue
        p_corr = _safe_float(info.get('Corrected P-value'), 1.0)
        p_raw = _safe_float(info.get('Uncorrected P-value'), 1.0)
        rc = int(info.get('Rate classes', 1) or 1)
        rds = info.get('Rate Distributions') or []
        max_w, max_prop = 0.0, 0.0
        for pair in rds:
            if isinstance(pair, (list, tuple)) and len(pair) >= 2:
                w = _safe_float(pair[0], 0.0) or 0.0
                pr = _safe_float(pair[1], 0.0) or 0.0
                if w >= max_w:
                    max_w, max_prop = w, pr
        disp_name = id_to_name.get(bkey, info.get('original name') or bkey)
        branches.append({
            'branch': disp_name,
            'is_tip': bkey in id_to_name,
            'rate_classes': rc,
            'max_omega': round(min(max_w, 10000.0), 3),
            'max_omega_pct': round(max_prop * 100.0, 2),
            'p_uncorrected': round(p_raw if p_raw is not None else 1.0, 5),
            'p_corrected': round(p_corr if p_corr is not None else 1.0, 5),
            'significant': (p_corr is not None and p_corr <= alpha),
        })
    branches.sort(key=lambda x: (x['p_corrected'], x['p_uncorrected']))
    sig_branches = [b for b in branches if b['significant']]
    return {
        'tested': int(tr.get('tested', len(branches)) or len(branches)),
        'n_positive_branches': len(sig_branches),
        'positive_branches': sig_branches,
        'top_branches': branches[:30],
    }


def _build_hyphy_cli_args(method, aln_arg, tree_arg, out_arg, alpha=0.10, busted_srv=False):
    m = method.lower()
    if m == 'slac':
        return ['slac', '--code', 'Universal', '--alignment', aln_arg, '--tree', tree_arg,
                '--branches', 'All', '--samples', '100', '--pvalue', str(alpha), '--output', out_arg]
    if m == 'fel':
        return ['fel', '--code', 'Universal', '--alignment', aln_arg, '--tree', tree_arg,
                '--branches', 'All', '--srv', 'Yes', '--pvalue', str(alpha), '--output', out_arg]
    if m == 'meme':
        return ['meme', '--code', 'Universal', '--alignment', aln_arg, '--tree', tree_arg,
                '--branches', 'All', '--pvalue', str(alpha), '--output', out_arg]
    if m == 'fubar':
        return ['fubar', '--code', 'Universal', '--alignment', aln_arg, '--tree', tree_arg,
                '--grid', '20', '--chains', '5', '--chain-length', '2000000', '--burn-in', '1000000',
                '--samples', '100', '--concentration_parameter', '0.5', '--output', out_arg]
    if m == 'busted':
        args = ['busted', '--code', 'Universal', '--alignment', aln_arg, '--tree', tree_arg,
                '--branches', 'All', '--srv', 'Yes' if busted_srv else 'No',
                '--rates', '3', '--grid-size', '250', '--starting-points', '1', '--output', out_arg]
        if busted_srv:
            args += ['--syn-rates', '3']
        return args
    if m == 'absrel':
        return ['absrel', '--code', 'Universal', '--alignment', aln_arg, '--tree', tree_arg,
                '--branches', 'All', '--multiple-hits', 'None', '--srv', 'No', '--output', out_arg]
    raise ValueError(f'不支持的 HyPhy 方法: {method}')


def run_hyphy_suite(
    fasta_text,
    out_dir,
    methods=None,
    subtype='H5',
    start_offset=None,
    ha1_end=None,
    alpha=0.10,
    fubar_pp=0.90,
    trim_edges=True,
    dedup=True,
    cpu=None,
    busted_srv=False,
    tree_text=None,
    wsl_distro='Ubuntu-22.04',
    progress_cb=None,
    cancel_event=None,
    proc_holder=None,
):
    """Run one or more official HyPhy 2.5 analyses (SLAC/FEL/MEME/FUBAR/BUSTED/aBSREL),
    map codon sites back to mature protein coordinates, and synthesize a consensus report."""
    hp = probe_hyphy(wsl_distro=wsl_distro)
    if not hp['available']:
        raise RuntimeError(
            '未检测到本机 HyPhy。请在「环境与文件」页查看首次安装指令：'
            'Windows WSL/Ubuntu 运行 `sudo apt-get update && sudo apt-get install -y hyphy-pt`，'
            '或 macOS/Conda 运行 `conda install -c bioconda hyphy`。'
        )

    req_methods = [m.lower() for m in (methods or ['meme', 'fubar', 'fel', 'slac']) if m.lower() in HYPHY_METHOD_META]
    if not req_methods:
        raise ValueError('请至少选择一种 HyPhy 分析方法（如 MEME / FUBAR / FEL / SLAC）。')
    ordered_methods = [m for m in HYPHY_EXEC_ORDER if m in req_methods]

    cpu_n = max(1, min(int(cpu or min(8, os.cpu_count() or 4)), 32))
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    logs = []
    def emit(pct, cur_m, done_ms, msg=None):
        if msg:
            logs.append(msg)
        if progress_cb:
            progress_cb(pct, cur_m, list(done_ms), msg)

    emit(5, 'prepare', [], f"[HyPhy] 引擎就绪：{hp['version'] or hp['exe']}（{hp['mode']}，CPU={cpu_n} 线程）")
    prep = _prepare_hyphy_inputs(
        fasta_text, out_dir, subtype=subtype, start_offset=start_offset, ha1_end=ha1_end,
        trim_edges=trim_edges, dedup=dedup, tree_text=tree_text, wsl_distro=wsl_distro,
        log_cb=lambda m: emit(10, 'prepare', [], m),
    )

    if cancel_event and cancel_event.is_set():
        raise InterruptedError('用户已取消分析')

    # Run fast screening baseline in parallel/quickly to supply global/epitope omega, sliding window & staged charts
    fast_baseline = analyze_selection_pressure(
        fasta_text, subtype=subtype, start_offset=prep['start_offset'], ha1_end=prep['ha1_len'],
        alpha=alpha, trim_edges=trim_edges,
    )

    parsed_site_methods = {}
    busted_res = None
    absrel_res = None
    method_summaries = {}
    json_paths = {}
    done_methods = []
    total_m = len(ordered_methods)

    for idx, m in enumerate(ordered_methods):
        if cancel_event and cancel_event.is_set():
            raise InterruptedError('用户已取消分析')

        base_pct = int(15 + (idx / total_m) * 80)
        emit(base_pct, m, done_methods, f'[{HYPHY_METHOD_META[m]["name"]}] 启动正式 HyPhy 计算（{prep["n_unique_seqs"]} 株 × {prep["n_codons"]} 密码子）...')

        out_json = out_dir / f'hyphy_{m}.json'
        if hp['mode'] == 'wsl':
            aln_arg = win_to_wsl(prep['aln_path'])
            tree_arg = win_to_wsl(prep['tree_path'])
            out_arg = win_to_wsl(out_json)
            cli = ['wsl', '-d', wsl_distro, '--', hp['exe'], f'CPU={cpu_n}'] + _build_hyphy_cli_args(
                m, aln_arg, tree_arg, out_arg, alpha=alpha, busted_srv=busted_srv
            )
        else:
            cli = [hp['exe'], f'CPU={cpu_n}'] + _build_hyphy_cli_args(
                m, str(prep['aln_path']), str(prep['tree_path']), str(out_json), alpha=alpha, busted_srv=busted_srv
            )

        t0 = time.time()
        proc = subprocess.Popen(
            cli, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            text=True, encoding='utf-8', errors='replace', bufsize=1,
        )
        if proc_holder is not None:
            proc_holder['proc'] = proc

        tail_lines = []
        try:
            for raw_ln in proc.stdout:
                if cancel_event and cancel_event.is_set():
                    try:
                        proc.terminate()
                    except Exception:
                        pass
                    raise InterruptedError('用户已取消分析')
                cln = _clean_wsl_text(raw_ln).strip()
                if not cln:
                    continue
                tail_lines.append(cln)
                if len(tail_lines) > 40:
                    tail_lines.pop(0)
                if cln.startswith('###') or cln.startswith('##') or 'Site ' in cln or 'Log(L)' in cln or 'p =' in cln or 'Found' in cln:
                    emit(min(94, base_pct + int(40 / total_m)), m, done_methods, f'  [{m.upper()}] {cln[:160]}')
            rc = proc.wait()
        finally:
            if proc_holder is not None and proc_holder.get('proc') is proc:
                proc_holder['proc'] = None

        dt = round(time.time() - t0, 1)
        if rc != 0 or not out_json.exists() or out_json.stat().st_size == 0:
            err_tail = '\n'.join(tail_lines[-8:])
            raise RuntimeError(f'HyPhy {m.upper()} 执行失败 (exit={rc})：\n{err_tail}')

        jdata = json.loads(out_json.read_text(encoding='utf-8'))
        json_paths[m] = str(out_json)

        if m == 'slac':
            res_m = _parse_hyphy_slac(jdata, prep['col_to_pos'], alpha=alpha)
            parsed_site_methods['slac'] = res_m
            n_p = sum(1 for v in res_m.values() if v['call'] == 'Positive')
            n_n = sum(1 for v in res_m.values() if v['call'] == 'Purifying')
            method_summaries['slac'] = {'label': 'SLAC', 'n_positive': n_p, 'n_purifying': n_n, 'runtime_s': dt, 'json_path': str(out_json)}
            emit(base_pct + int(75 / total_m), m, done_methods + [m], f'[SLAC] 完成（{dt}s）：正选择 {n_p} 个，纯化选择 {n_n} 个（p ≤ {alpha}）')
        elif m == 'fel':
            res_m = _parse_hyphy_fel(jdata, prep['col_to_pos'], alpha=alpha)
            parsed_site_methods['fel'] = res_m
            n_p = sum(1 for v in res_m.values() if v['call'] == 'Positive')
            n_n = sum(1 for v in res_m.values() if v['call'] == 'Purifying')
            method_summaries['fel'] = {'label': 'FEL', 'n_positive': n_p, 'n_purifying': n_n, 'runtime_s': dt, 'json_path': str(out_json)}
            emit(base_pct + int(75 / total_m), m, done_methods + [m], f'[FEL] 完成（{dt}s）：正选择 {n_p} 个，纯化选择 {n_n} 个（p ≤ {alpha}）')
        elif m == 'meme':
            res_m = _parse_hyphy_meme(jdata, prep['col_to_pos'], alpha=alpha)
            parsed_site_methods['meme'] = res_m
            n_p = sum(1 for v in res_m.values() if v['call'] == 'Positive')
            method_summaries['meme'] = {'label': 'MEME', 'n_positive': n_p, 'n_purifying': 0, 'runtime_s': dt, 'json_path': str(out_json)}
            emit(base_pct + int(75 / total_m), m, done_methods + [m], f'[MEME] 完成（{dt}s）：偶发正选择 {n_p} 个（p ≤ {alpha}）')
        elif m == 'fubar':
            res_m = _parse_hyphy_fubar(jdata, prep['col_to_pos'], pp_thr=fubar_pp)
            parsed_site_methods['fubar'] = res_m
            n_p = sum(1 for v in res_m.values() if v['call'] == 'Positive')
            n_n = sum(1 for v in res_m.values() if v['call'] == 'Purifying')
            method_summaries['fubar'] = {'label': 'FUBAR', 'n_positive': n_p, 'n_purifying': n_n, 'runtime_s': dt, 'json_path': str(out_json)}
            emit(base_pct + int(75 / total_m), m, done_methods + [m], f'[FUBAR] 完成（{dt}s）：正选择 {n_p} 个，纯化选择 {n_n} 个（PP ≥ {fubar_pp}）')
        elif m == 'busted':
            busted_res = _parse_hyphy_busted(jdata)
            busted_res['runtime_s'] = dt
            busted_res['json_path'] = str(out_json)
            method_summaries['busted'] = {'label': 'BUSTED', 'p_value': busted_res['p_value'], 'significant': busted_res['significant'], 'runtime_s': dt, 'json_path': str(out_json)}
            emit(base_pct + int(75 / total_m), m, done_methods + [m], f'[BUSTED] 完成（{dt}s）：基因水平偶发正选择 p = {busted_res["p_value"]}')
        elif m == 'absrel':
            absrel_res = _parse_hyphy_absrel(jdata, prep['id_to_name'], alpha=min(alpha, 0.05))
            absrel_res['runtime_s'] = dt
            absrel_res['json_path'] = str(out_json)
            method_summaries['absrel'] = {'label': 'aBSREL', 'n_positive_branches': absrel_res['n_positive_branches'], 'tested': absrel_res['tested'], 'runtime_s': dt, 'json_path': str(out_json)}
            emit(base_pct + int(75 / total_m), m, done_methods + [m], f'[aBSREL] 完成（{dt}s）：检出 {absrel_res["n_positive_branches"]}/{absrel_res["tested"]} 条正选择分支')

        done_methods.append(m)

    # Synthesize per-site consensus table across all executed site-level methods
    site_methods_run = [m for m in ('meme', 'fubar', 'fel', 'slac') if m in parsed_site_methods]
    consensus_sites = []
    for pos in range(1, prep['ha1_len'] + 1):
        meta = prep['site_meta'].get(pos, {'pos': pos, 'ref_aa': '?', 'modal_aa': '?', 'alt_aa': '', 'region': '', 'alleles': ''})
        row = dict(meta)
        pos_hits, pur_hits = [], []
        p_vals = []
        for m in site_methods_run:
            md = parsed_site_methods[m].get(pos)
            row[m] = md
            if not md:
                continue
            if md['call'] == 'Positive':
                pos_hits.append(m.upper())
            elif md['call'] == 'Purifying':
                pur_hits.append(m.upper())
            if m == 'meme':
                p_vals.append(md['p_value'])
            elif m == 'fel':
                p_vals.append(md['p_value'])
            elif m == 'slac':
                p_vals.append(min(md['p_pos'], md['p_neg']))
        row['pos_methods'] = pos_hits
        row['pur_methods'] = pur_hits
        row['n_pos_methods'] = len(pos_hits)
        row['n_pur_methods'] = len(pur_hits)
        row['best_p'] = round(min(p_vals), 5) if p_vals else 1.0
        row['consensus_call'] = 'Positive' if pos_hits else ('Purifying' if pur_hits else 'Neutral')
        consensus_sites.append(row)

    # Export clean consensus CSV into workspace out_dir
    csv_path = out_dir / f'HyPhy_Consensus_{subtype}.csv'
    with csv_path.open('w', encoding='utf-8-sig', newline='') as fh:
        w = csv.writer(fh)
        w.writerow([
            'pos', 'ref_aa', 'alt_aa', 'region', 'n_pos_methods', 'pos_methods', 'n_pur_methods', 'pur_methods',
            'MEME_p', 'MEME_beta_plus', 'MEME_branches',
            'FUBAR_PP_pos', 'FUBAR_PP_neg', 'FUBAR_beta_minus_alpha',
            'FEL_p', 'FEL_alpha', 'FEL_beta',
            'SLAC_p_pos', 'SLAC_p_neg', 'SLAC_dN_minus_dS',
            'alleles',
        ])
        for r in consensus_sites:
            me = r.get('meme') or {}
            fu = r.get('fubar') or {}
            fe = r.get('fel') or {}
            sl = r.get('slac') or {}
            w.writerow([
                r['pos'], r['ref_aa'], r['alt_aa'], r['region'],
                r['n_pos_methods'], '+'.join(r['pos_methods']),
                r['n_pur_methods'], '+'.join(r['pur_methods']),
                me.get('p_value', ''), me.get('beta_plus', ''), me.get('n_branches', ''),
                fu.get('pp_pos', ''), fu.get('pp_neg', ''), fu.get('beta_minus_alpha', ''),
                fe.get('p_value', ''), fe.get('alpha', ''), fe.get('beta', ''),
                sl.get('p_pos', ''), sl.get('p_neg', ''), sl.get('dN_minus_dS', ''),
                r['alleles'],
            ])

    n_pos_any = sum(1 for r in consensus_sites if r['n_pos_methods'] >= 1)
    n_pos_2plus = sum(1 for r in consensus_sites if r['n_pos_methods'] >= 2)
    n_pur_any = sum(1 for r in consensus_sites if r['n_pur_methods'] >= 1)

    result = {
        'engine': 'hyphy',
        'hyphy_version': hp['version'] or 'HyPhy 2.5',
        'hyphy_mode': hp['mode'],
        'subtype': subtype,
        'n_seqs': prep['n_input_seqs'],
        'n_unique_seqs': prep['n_unique_seqs'],
        'n_codons': prep['n_codons'],
        'start_offset': prep['start_offset'],
        'ha1_len': prep['ha1_len'],
        'tree_source': prep['tree_source'],
        'alpha': float(alpha),
        'fubar_pp': float(fubar_pp),
        'methods_run': ordered_methods,
        'site_methods_run': site_methods_run,
        'method_summaries': method_summaries,
        'n_positive_any': n_pos_any,
        'n_positive_2plus': n_pos_2plus,
        'n_purifying_any': n_pur_any,
        'consensus_sites': consensus_sites,
        'busted': busted_res,
        'absrel': absrel_res,
        'out_dir': str(out_dir),
        'csv_path': str(csv_path),
        'json_paths': json_paths,
        # Carry fast baseline metrics/windows/staged so all 4 selection views remain richly populated
        'kappa': fast_baseline['kappa'],
        'global_stats': fast_baseline['global_stats'],
        'epitope_stats': fast_baseline['epitope_stats'],
        'non_epitope_stats': fast_baseline['non_epitope_stats'],
        'n_positive': n_pos_any,
        'n_purifying': n_pur_any,
        'sites': fast_baseline['sites'],
        'windows': fast_baseline['windows'],
        'staged': fast_baseline['staged'],
        'regions': prep['regions'],
    }
    emit(100, 'done', done_methods, f'[完成] 全部 HyPhy 方法运行完毕！检出 ≥1 方法正选择 {n_pos_any} 个，≥2 方法共识正选择 {n_pos_2plus} 个。')
    return result
