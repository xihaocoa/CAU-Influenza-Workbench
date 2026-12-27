#!/usr/bin/env python3
"""variation_engine.py -- Multi-subtype (H5 / H3 / H9 / H1 / H7 / Custom) HA variation analyzer,
auto/manual mature AA start numbering, editable antigenic site regions & colors, WebLogo
per-position amino acid frequency matrix, Shannon entropy, and Image-3-style Excel export.
"""
import math
import re
from collections import Counter
from pathlib import Path

from Bio.Align import PairwiseAligner
from openpyxl import Workbook
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter


CODON_TABLE = {
    'TTT':'F','TTC':'F','TTA':'L','TTG':'L','CTT':'L','CTC':'L','CTA':'L','CTG':'L',
    'ATT':'I','ATC':'I','ATA':'I','ATG':'M','GTT':'V','GTC':'V','GTA':'V','GTG':'V',
    'TCT':'S','TCC':'S','TCA':'S','TCG':'S','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
    'ACT':'T','ACC':'T','ACA':'T','ACG':'T','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
    'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','CAT':'H','CAC':'H','CAA':'Q','CAG':'Q',
    'AAT':'N','AAC':'N','AAA':'K','AAG':'K','GAT':'D','GAC':'D','GAA':'E','GAG':'E',
    'TGT':'C','TGC':'C','TGA':'*','TGG':'W','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
    'AGT':'S','AGC':'S','AGA':'R','AGG':'R','GGT':'G','GGC':'G','GGA':'G','GGG':'G',
}

# Curated multi-subtype HA presets (Mature HA1 numbering, editable in UI)
SUBTYPE_PRESETS = {
    'H5': {
        'label': 'H5 (Clade 2.3.4.4b / 成熟 H5 编号)',
        'sigpep': 16,
        'ha1_len': 323,
        'mature_motifs': ['DQICIGY', 'DHICIGY', 'DKICIGY', 'DQICVGY'],
        'key_sites': [129, 133, 151, 183, 185, 189],
        'rbs_sites': [91, 127, 128, 129, 130, 131, 132, 133, 134, 149, 179, 183, 186, 189, 190, 217, 218, 219, 220, 221, 222, 223, 224],
        'regions': [
            {'name': 'Site A', 'ranges': '116-143', 'header_color': '#B9EA5B', 'cell_color': '#EEFBD4'},
            {'name': 'Site B', 'ranges': '152-158, 184-192, 194-197', 'header_color': '#E598EC', 'cell_color': '#F8E5FA'},
            {'name': 'Site C', 'ranges': '39-40, 43-44, 268-274, 276', 'header_color': '#F3A333', 'cell_color': '#FDECD2'},
            {'name': 'Site D', 'ranges': '165, 199-206, 212, 214-218, 220-225, 240', 'header_color': '#6CE0EE', 'cell_color': '#E3F9FC'},
            {'name': 'Site E', 'ranges': '53-54, 66, 68-73, 83-85', 'header_color': '#9FB8E3', 'cell_color': '#E8EFFA'},
        ],
    },
    'H3': {
        'label': 'H3 (经典 Wiley/Wilson H3 成熟编号)',
        'sigpep': 16,
        'ha1_len': 329,
        'mature_motifs': ['QDLPGND', 'QKLPGND', 'QKIPGND', 'QTLPGND', 'QDLPGNN'],
        'key_sites': [145, 155, 156, 158, 159, 189, 193],
        'rbs_sites': [98, 131, 132, 133, 134, 135, 136, 137, 138, 153, 183, 190, 194, 195, 221, 222, 223, 224, 225, 226, 227, 228],
        'regions': [
            {'name': 'Site A', 'ranges': '122, 124, 126, 130-133, 135, 137-138, 140, 142-146', 'header_color': '#B9EA5B', 'cell_color': '#EEFBD4'},
            {'name': 'Site B', 'ranges': '128-129, 155-160, 163, 165, 186-190, 192-194, 196-198', 'header_color': '#E598EC', 'cell_color': '#F8E5FA'},
            {'name': 'Site C', 'ranges': '44-48, 50-51, 53-54, 273, 275-276, 278-280, 294, 297, 299-300, 304-305, 307-312', 'header_color': '#F3A333', 'cell_color': '#FDECD2'},
            {'name': 'Site D', 'ranges': '96, 102-103, 117, 121, 167, 170-177, 179, 182, 201, 203, 207-209, 212-219, 226-230, 238, 240, 242, 244, 246-248', 'header_color': '#6CE0EE', 'cell_color': '#E3F9FC'},
            {'name': 'Site E', 'ranges': '57, 59, 62-63, 67, 75, 78, 80-83, 86-88, 91-92, 94, 109, 260-262, 265', 'header_color': '#9FB8E3', 'cell_color': '#E8EFFA'},
        ],
    },
    'H9': {
        'label': 'H9 (H9N2 成熟 H9 编号 / Site I-II + A-E)',
        'sigpep': 18,
        'ha1_len': 317,
        'mature_motifs': ['DKICVGH', 'DKICIGH', 'DRICVGH', 'DKICLGH'],
        'key_sites': [135, 145, 150, 152, 180, 183, 188, 216],
        'rbs_sites': [90, 128, 129, 130, 131, 132, 133, 145, 175, 180, 183, 214, 215, 216, 217, 218],
        'regions': [
            {'name': 'H9-Site I / A', 'ranges': '118-145, 147, 150, 152', 'header_color': '#B9EA5B', 'cell_color': '#EEFBD4'},
            {'name': 'H9-Site II / B', 'ranges': '153-162, 180-196', 'header_color': '#E598EC', 'cell_color': '#F8E5FA'},
            {'name': 'Site C', 'ranges': '39-48, 265-276', 'header_color': '#F3A333', 'cell_color': '#FDECD2'},
            {'name': 'Site D / 220-loop', 'ranges': '197-226', 'header_color': '#6CE0EE', 'cell_color': '#E3F9FC'},
            {'name': 'Site E', 'ranges': '53-86', 'header_color': '#9FB8E3', 'cell_color': '#E8EFFA'},
        ],
    },
    'H1': {
        'label': 'H1 (Caton 经典 Sa / Sb / Ca1 / Ca2 / Cb)',
        'sigpep': 17,
        'ha1_len': 327,
        'mature_motifs': ['DTLCIGY', 'DTICIGY', 'DKICIGY'],
        'key_sites': [125, 153, 155, 156, 186, 187, 190, 222],
        'rbs_sites': [91, 130, 131, 132, 133, 134, 135, 150, 180, 187, 191, 219, 220, 221, 222, 223, 224, 225],
        'regions': [
            {'name': 'Sa', 'ranges': '124-125, 153-157, 159-164', 'header_color': '#B9EA5B', 'cell_color': '#EEFBD4'},
            {'name': 'Sb', 'ranges': '184-195', 'header_color': '#E598EC', 'cell_color': '#F8E5FA'},
            {'name': 'Ca1', 'ranges': '166-170, 203-205, 235-237', 'header_color': '#F3A333', 'cell_color': '#FDECD2'},
            {'name': 'Ca2', 'ranges': '137-142, 221-222', 'header_color': '#6CE0EE', 'cell_color': '#E3F9FC'},
            {'name': 'Cb', 'ranges': '70-75', 'header_color': '#9FB8E3', 'cell_color': '#E8EFFA'},
        ],
    },
    'H7': {
        'label': 'H7 (H7N9 成熟 H7 编号 / Site A-E)',
        'sigpep': 18,
        'ha1_len': 319,
        'mature_motifs': ['DKICLGH', 'DKICIGH'],
        'key_sites': [128, 130, 151, 177, 183, 217],
        'rbs_sites': [89, 126, 127, 128, 129, 130, 131, 144, 174, 180, 214, 215, 216, 217, 218, 219],
        'regions': [
            {'name': 'Site A', 'ranges': '116-143', 'header_color': '#B9EA5B', 'cell_color': '#EEFBD4'},
            {'name': 'Site B', 'ranges': '150-160, 183-197', 'header_color': '#E598EC', 'cell_color': '#F8E5FA'},
            {'name': 'Site C', 'ranges': '38-48, 266-277', 'header_color': '#F3A333', 'cell_color': '#FDECD2'},
            {'name': 'Site D', 'ranges': '165, 199-225', 'header_color': '#6CE0EE', 'cell_color': '#E3F9FC'},
            {'name': 'Site E', 'ranges': '53-86', 'header_color': '#9FB8E3', 'cell_color': '#E8EFFA'},
        ],
    },
    'Custom': {
        'label': 'Custom / 任意蛋白自定义区域',
        'sigpep': 0,
        'ha1_len': 330,
        'mature_motifs': [],
        'key_sites': [],
        'rbs_sites': [],
        'regions': [
            {'name': 'Region 1', 'ranges': '1-80', 'header_color': '#B9EA5B', 'cell_color': '#EEFBD4'},
            {'name': 'Region 2', 'ranges': '81-160', 'header_color': '#E598EC', 'cell_color': '#F8E5FA'},
            {'name': 'Region 3', 'ranges': '161-240', 'header_color': '#F3A333', 'cell_color': '#FDECD2'},
            {'name': 'Region 4', 'ranges': '241-330', 'header_color': '#6CE0EE', 'cell_color': '#E3F9FC'},
        ],
    },
}


def parse_fasta_text(text):
    recs, name, buf = [], None, []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith('>'):
            if name is not None:
                recs.append((name, ''.join(buf).upper()))
            name, buf = line[1:].strip(), []
        elif name is not None:
            buf.append(re.sub(r'\s+', '', line))
    if name is not None:
        recs.append((name, ''.join(buf).upper()))
    return recs


def is_nucleotide_seq(seq):
    s = re.sub(r'[^A-Z]', '', seq.upper())
    if not s:
        return False
    nt_frac = sum(1 for c in s if c in 'ACGTUN') / len(s)
    return nt_frac >= 0.85


def translate_best_frame(nt_seq):
    s = re.sub(r'[^ACGTN]', '', nt_seq.upper().replace('U', 'T'))
    best_prot = ''
    best_score = -1e9
    for fr in (0, 1, 2):
        aa = []
        for i in range(fr, len(s) - 2, 3):
            aa.append(CODON_TABLE.get(s[i:i+3], 'X'))
        p = ''.join(aa)
        # Prefer frames with earliest ATG and fewest internal stops
        stops = p[:-1].count('*') if len(p) > 1 else 0
        m_bonus = 50 if p.startswith('M') else 0
        score = len(p) - stops * 120 + m_bonus
        if score > best_score:
            best_score = score
            best_prot = p.rstrip('*')
    return best_prot


def detect_start_offset(prot, subtype='H5'):
    """Automatically detect signal peptide offset (where mature HA1 position 1 starts)."""
    preset = SUBTYPE_PRESETS.get(subtype, SUBTYPE_PRESETS['Custom'])
    for motif in preset.get('mature_motifs', []):
        idx = prot.find(motif)
        if 0 <= idx <= 35:
            return idx
    # Broad regex fallback for Influenza A HA mature N-terminus (D/Q x I C I/V/L G)
    m = re.search(r'[DQ][QHKRTIL][ILV]C[ILV]G[YH]', prot[:40])
    if m:
        return m.start()
    return int(preset.get('sigpep', 0))


def parse_range_string(range_str):
    """Parse '116-143, 152-158, 189' -> sorted unique list of 1-based integers."""
    pos = []
    seen = set()
    for token in re.split(r'[,;\s]+', str(range_str or '').strip()):
        if not token:
            continue
        if '-' in token:
            parts = token.split('-', 1)
            try:
                a, b = int(parts[0]), int(parts[1])
                if a > b:
                    a, b = b, a
                for p in range(a, b + 1):
                    if p not in seen:
                        pos.append(p)
                        seen.add(p)
            except Exception:
                continue
        else:
            try:
                p = int(token)
                if p not in seen:
                    pos.append(p)
                    seen.add(p)
            except Exception:
                continue
    return pos


def make_aligner():
    aln = PairwiseAligner()
    aln.mode = 'global'
    aln.match_score = 3.0
    aln.mismatch_score = -1.5
    aln.open_gap_score = -6.0
    aln.extend_gap_score = -0.6
    aln.end_gap_score = 0.0
    return aln


def project_prot_to_ref(ref_prot, qry_prot, aligner, trim_edges=True):
    """Project qry_prot onto ref_prot coordinates (0..len(ref_prot)-1), returning a list of AAs."""
    L = len(ref_prot)
    if qry_prot == ref_prot:
        return list(ref_prot)
    if not qry_prot:
        return ['?'] * L

    # Use local alignment for partial Sanger fragments, global for full-length
    if len(qry_prot) < L * 0.88:
        loc = PairwiseAligner()
        loc.mode = 'local'
        loc.match_score = 3.0
        loc.mismatch_score = -1.5
        loc.open_gap_score = -6.0
        loc.extend_gap_score = -0.6
        best = loc.align(ref_prot, qry_prot)[0]
    else:
        best = aligner.align(ref_prot, qry_prot)[0]

    proj = ['?'] * L
    t_blocks, q_blocks = best.aligned
    for (ts, te), (qs, qe) in zip(t_blocks, q_blocks):
        for k in range(te - ts):
            if ts + k < L and qs + k < len(qry_prot):
                aa = qry_prot[qs + k]
                proj[ts + k] = aa if aa in 'ACDEFGHIKLMNPQRSTVWY' else '?'

    # Trim low-identity Sanger edges if partial read
    if trim_edges and len(qry_prot) < L * 0.92:
        covered = [i for i, c in enumerate(proj) if c != '?']
        if len(covered) > 20:
            # Trim 3 edge aa on partial read boundaries to prevent Sanger frameshift noise
            for i in covered[:3] + covered[-3:]:
                if proj[i] != ref_prot[i]:
                    proj[i] = '?'
    return proj


def analyze_variation(
    fasta_text,
    subtype='H5',
    start_offset=None,
    ha1_end=None,
    ref_name=None,
    regions=None,
    trim_edges=True,
):
    """Main multi-subtype variation engine returning projected mature sequences, per-site
    Shannon entropy, WebLogo residue frequency table, N-glycosylation motifs, and region summary."""
    raw_recs = parse_fasta_text(fasta_text)
    if not raw_recs:
        raise ValueError('未解析到有效 FASTA 序列，请检查输入格式（需包含 >序列名）')

    preset = SUBTYPE_PRESETS.get(subtype, SUBTYPE_PRESETS['Custom'])

    # Convert all records to protein sequences cleanly
    prots = []
    for name, seq in raw_recs:
        if is_nucleotide_seq(seq):
            p = translate_best_frame(seq)
        else:
            p = re.sub(r'[^A-Z]', '', seq.upper())
        if p:
            prots.append((name, p))
    if not prots:
        raise ValueError('所有输入序列翻译后为空，请检查 FASTA 内容。')

    # Choose reference record
    ref_idx = 0
    if ref_name:
        for idx, (nm, _) in enumerate(prots):
            if nm == ref_name:
                ref_idx = idx
                break
    ref_hdr, ref_full = prots[ref_idx]

    # Auto or manual start offset (signal peptide length)
    auto_offset = detect_start_offset(ref_full, subtype)
    used_offset = auto_offset if (start_offset is None or str(start_offset).strip() == '') else max(0, int(start_offset))

    ref_mature_full = ref_full[used_offset:]
    if not ref_mature_full:
        used_offset = 0
        ref_mature_full = ref_full

    max_len = len(ref_mature_full)
    default_ha1 = min(int(preset.get('ha1_len', max_len)), max_len)
    used_ha1_len = default_ha1 if (ha1_end is None or str(ha1_end).strip() == '') else max(10, min(int(ha1_end), max_len))
    ref_target = ref_mature_full[:used_ha1_len]

    # Project every sequence onto ref_target (1-based positions 1..used_ha1_len)
    aligner = make_aligner()
    projected = []
    for nm, p_full in prots:
        # Also slice off approximate signal peptide if long enough so global alignment is crisp
        p_off = detect_start_offset(p_full, subtype) if len(p_full) > used_ha1_len * 0.85 else 0
        q_sub = p_full[p_off:p_off + used_ha1_len + 25] if p_off < len(p_full) else p_full
        arr = project_prot_to_ref(ref_target, q_sub, aligner, trim_edges=trim_edges)
        # Find N-X-S/T potential glycosylation motifs
        gly_sites = []
        for i in range(len(arr) - 2):
            if arr[i] == 'N' and arr[i+1] not in ('P', '?', '*') and arr[i+2] in ('S', 'T'):
                gly_sites.append({'pos': i + 1, 'sequon': ''.join(arr[i:i+3])})
        diffs_vs_ref = sum(1 for i in range(len(arr)) if arr[i] != '?' and arr[i] != ref_target[i])
        projected.append({
            'name': nm,
            'is_ref': (nm == ref_hdr),
            'seq': ''.join(arr),
            'diffs_vs_ref': diffs_vs_ref,
            'glycans': gly_sites,
        })

    # Per-site statistics (Shannon entropy, Information Content for WebLogo, allele freqs)
    site_stats = []
    n_seq = len(projected)
    for i in range(used_ha1_len):
        obs = [rec['seq'][i] for rec in projected if rec['seq'][i] != '?']
        n_obs = len(obs)
        cnt = Counter(obs)
        if n_obs == 0:
            ent, ic, modal_aa, non_cons = 0.0, 0.0, ref_target[i], 0.0
            freqs = {}
        else:
            modal_aa, modal_n = cnt.most_common(1)[0]
            ent = -sum((k / n_obs) * math.log2(k / n_obs) for k in cnt.values())
            ic = max(0.0, math.log2(20.0) - ent)
            non_cons = round((1.0 - modal_n / n_obs) * 100.0, 2)
            freqs = {aa: round(k / n_obs, 4) for aa, k in cnt.most_common()}
        has_var_vs_ref = any(rec['seq'][i] not in ('?', ref_target[i]) for rec in projected)
        site_stats.append({
            'pos': i + 1,
            'precursor_pos': i + 1 + used_offset,
            'ref_aa': ref_target[i],
            'modal_aa': modal_aa,
            'entropy': round(ent, 4),
            'ic_bits': round(ic, 4),
            'non_cons_pct': non_cons,
            'n_alleles': len(cnt),
            'has_var': has_var_vs_ref,
            'freqs': freqs,
            'is_key': (i + 1) in set(preset.get('key_sites', [])),
        })

    # Pairwise difference matrix (cap display names cleanly if huge)
    active_regions = regions if regions else preset['regions']
    parsed_regions = []
    for reg in active_regions:
        plist = [p for p in parse_range_string(reg.get('ranges', '')) if 1 <= p <= used_ha1_len]
        parsed_regions.append({
            'name': reg.get('name', 'Region'),
            'ranges': reg.get('ranges', ''),
            'header_color': reg.get('header_color', '#B9EA5B'),
            'cell_color': reg.get('cell_color', '#EEFBD4'),
            'positions': plist,
        })

    return {
        'subtype': subtype,
        'ref_name': ref_hdr,
        'auto_offset': auto_offset,
        'start_offset': used_offset,
        'ha1_len': used_ha1_len,
        'full_ref_len': len(ref_full),
        'n_seqs': n_seq,
        'key_sites': preset.get('key_sites', []),
        'regions': parsed_regions,
        'sequences': projected,
        'sites': site_stats,
    }


def export_variation_excel(analysis, regions, variable_only=True, out_path=None):
    """Export Image-3-style color-coded antigenic comparison table + full site entropy sheet to Excel."""
    wb = Workbook()
    ws = wb.active
    ws.title = 'Antigenic_Site_Table'

    thin = Side(style='thin', color='475569')
    red_b = Side(style='medium', color='DC2626')
    border_std = Border(left=thin, right=thin, top=thin, bottom=thin)
    border_mut = Border(left=red_b, right=red_b, top=red_b, bottom=red_b)

    seqs = analysis['sequences']
    ref_rec = next((s for s in seqs if s['is_ref']), seqs[0])
    other_recs = [s for s in seqs if s is not ref_rec]
    ordered = [ref_rec] + other_recs
    site_by_pos = {s['pos']: s for s in analysis['sites']}

    # Build active columns per region
    groups_cols = []
    flat_cols = []
    for reg in regions:
        plist = [p for p in parse_range_string(reg.get('ranges', '')) if p in site_by_pos]
        if variable_only:
            plist = [p for p in plist if site_by_pos[p]['has_var']]
        if not plist:
            plist = ['CONSERVED']
        groups_cols.append((reg, plist))
        for p in plist:
            flat_cols.append((reg, p))

    n_cols = len(flat_cols)
    # Header row 1: Region names; Row 2: Positions
    ws.merge_cells(start_row=1, start_column=1, end_row=2, end_column=1)
    c0 = ws.cell(1, 1, '毒株名称')
    c0.font = Font(name='Microsoft YaHei', size=10, bold=True)
    c0.fill = PatternFill('solid', fgColor='F1F5F9')
    c0.alignment = Alignment(horizontal='center', vertical='center')
    c0.border = border_std
    ws.cell(2, 1).border = border_std

    cur_col = 2
    for reg, plist in groups_cols:
        hhex = reg.get('header_color', '#B9EA5B').lstrip('#')
        ws.merge_cells(start_row=1, start_column=cur_col, end_row=1, end_column=cur_col + len(plist) - 1)
        rc = ws.cell(1, cur_col, reg.get('name', 'Site'))
        rc.font = Font(name='Microsoft YaHei', size=10, bold=True, color='0F172A')
        rc.alignment = Alignment(horizontal='center', vertical='center')
        for k, p in enumerate(plist):
            ws.cell(1, cur_col + k).fill = PatternFill('solid', fgColor=hhex)
            ws.cell(1, cur_col + k).border = border_std
            pc = ws.cell(2, cur_col + k, '无变异' if p == 'CONSERVED' else (f'{p}*' if site_by_pos[p]['is_key'] else p))
            pc.font = Font(name='Arial', size=10, bold=True, color='B91C1C' if (p != 'CONSERVED' and site_by_pos[p]['is_key']) else '0F172A')
            pc.fill = PatternFill('solid', fgColor=hhex)
            pc.alignment = Alignment(horizontal='center', vertical='center')
            pc.border = border_std
        cur_col += len(plist)

    ws.merge_cells(start_row=1, start_column=n_cols + 2, end_row=2, end_column=n_cols + 2)
    cc = ws.cell(1, n_cols + 2, '差异位点数')
    cc.font = Font(name='Microsoft YaHei', size=10, bold=True)
    cc.fill = PatternFill('solid', fgColor='E2E8F0')
    cc.alignment = Alignment(horizontal='center', vertical='center')
    cc.border = border_std
    ws.cell(2, n_cols + 2).border = border_std

    # Data rows
    for r_idx, rec in enumerate(ordered):
        excel_r = 3 + r_idx
        is_ref = (r_idx == 0)
        nc = ws.cell(excel_r, 1, rec['name'])
        nc.font = Font(name='Arial', size=9.5, bold=is_ref)
        nc.fill = PatternFill('solid', fgColor='E2E8F0' if is_ref else 'FFFFFF')
        nc.alignment = Alignment(horizontal='left', vertical='center')
        nc.border = border_std

        diff_cnt = 0
        for j, (reg, p) in enumerate(flat_cols):
            cell = ws.cell(excel_r, 2 + j)
            hhex = reg.get('header_color', '#B9EA5B').lstrip('#')
            chex = reg.get('cell_color', '#EEFBD4').lstrip('#')
            if p == 'CONSERVED':
                cell.value = '保守' if is_ref else '—'
                cell.font = Font(name='Microsoft YaHei', size=9, color='0F766E', bold=is_ref)
                cell.fill = PatternFill('solid', fgColor=hhex if is_ref else chex)
                cell.border = border_std
            else:
                aa = rec['seq'][p - 1]
                raa = ref_rec['seq'][p - 1]
                is_chg = (not is_ref) and (aa not in ('?', raa))
                cell.value = '—' if aa == '?' else aa
                if is_chg:
                    diff_cnt += 1
                    cell.font = Font(name='Arial', size=10, bold=True, color='B91C1C')
                    cell.fill = PatternFill('solid', fgColor='FEE2E2')
                    cell.border = border_mut
                else:
                    cell.font = Font(name='Arial', size=9.5, bold=is_ref, color='0F172A' if is_ref else '475569')
                    cell.fill = PatternFill('solid', fgColor=hhex if is_ref else chex)
                    cell.border = border_std
            cell.alignment = Alignment(horizontal='center', vertical='center')

        dc = ws.cell(excel_r, n_cols + 2, '对照' if is_ref else diff_cnt)
        dc.font = Font(name='Arial', size=10, bold=True, color='991B1B' if (not is_ref and diff_cnt >= 6) else '0F172A')
        dc.fill = PatternFill('solid', fgColor='E2E8F0' if is_ref else ('FEF2F2' if diff_cnt >= 6 else 'F0FDF4'))
        dc.alignment = Alignment(horizontal='center', vertical='center')
        dc.border = border_std

    ws.column_dimensions['A'].width = 34
    for j in range(2, n_cols + 2):
        ws.column_dimensions[get_column_letter(j)].width = 5.5
    ws.column_dimensions[get_column_letter(n_cols + 2)].width = 12

    # Sheet 2: Site-by-site Shannon entropy & allele frequencies
    ws2 = wb.create_sheet('Site_Entropy_Frequencies')
    ws2.append(['Mature_Pos', 'Precursor_Pos', 'Ref_AA', 'Modal_AA', 'Shannon_Entropy_bits', 'IC_bits', 'Non_Consensus_Pct', 'Num_Alleles', 'Top_Alleles'])
    for s in analysis['sites']:
        top_str = ', '.join(f'{k}:{v*100:.1f}%' for k, v in list(s['freqs'].items())[:5])
        ws2.append([s['pos'], s['precursor_pos'], s['ref_aa'], s['modal_aa'], s['entropy'], s['ic_bits'], s['non_cons_pct'], s['n_alleles'], top_str])

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    wb.save(out_path)
    return out_path
