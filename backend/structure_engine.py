#!/usr/bin/env python3
"""structure_engine.py -- Fast residue-indexed PDB/mmCIF parser (NO atom-count limit crash!),
comprehensive structure & A->B site mutation physicochemical calculator (net charge at pH, pI,
hydropathy, volume, MW, Grantham chemical distance, BLOSUM62, 3D surface exposure, 10A local
electrostatic microenvironment, N-glycosylation), AND Image-4-grade PyMOL molecular surface
+ true vector SVG / high-res PNG compositor.
"""
import base64
import itertools
import json
import math
import os
import platform
import re
import shutil
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
from Bio.Align import PairwiseAligner
from PIL import Image

from variation_engine import SUBTYPE_PRESETS, parse_range_string, translate_best_frame, parse_fasta_text


AA3_TO_1 = {
    'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G',
    'HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S',
    'THR':'T','TRP':'W','TYR':'Y','VAL':'V','MSE':'M',
}

# Comprehensive amino acid physicochemical lookup tables
AA_PROPS = {
    # aa: (MW Da, Kyte-Doolittle hydropathy, Zamyatnin volume A^3, Tien max ASA A^2, Grantham polarity, Grantham composition, class_zh, class_en)
    'A': (89.09,   1.8,  88.6, 129.0,  8.1, 0.00, '疏水脂肪族', 'Hydrophobic'),
    'R': (174.20, -4.5, 173.4, 274.0, 10.5, 0.65, '碱性正电',   'Basic (+)'),
    'N': (132.12, -3.5, 114.1, 195.0, 11.6, 1.33, '极性不带电', 'Polar'),
    'D': (133.10, -3.5, 111.1, 193.0, 13.0, 1.38, '酸性负电',   'Acidic (-)'),
    'C': (121.16,  2.5, 108.5, 167.0,  5.5, 2.75, '含硫特殊',   'Special (Cys)'),
    'Q': (146.15, -3.5, 143.8, 225.0, 10.5, 0.89, '极性不带电', 'Polar'),
    'E': (147.13, -3.5, 138.4, 223.0, 12.3, 0.92, '酸性负电',   'Acidic (-)'),
    'G': (75.07,  -0.4,  60.1, 104.0,  9.0, 0.74, '柔性特殊',   'Special (Gly)'),
    'H': (155.16, -3.2, 153.2, 224.0, 10.4, 0.58, '弱碱性组氨', 'Weak Basic (His)'),
    'I': (131.17,  4.5, 166.7, 197.0,  5.2, 0.00, '疏水脂肪族', 'Hydrophobic'),
    'L': (131.17,  3.8, 166.7, 201.0,  4.9, 0.00, '疏水脂肪族', 'Hydrophobic'),
    'K': (146.19, -3.9, 168.6, 236.0, 11.3, 0.33, '碱性正电',   'Basic (+)'),
    'M': (149.21,  1.9, 162.9, 224.0,  5.7, 0.00, '疏水含硫',   'Hydrophobic'),
    'F': (165.19,  2.8, 189.9, 240.0,  5.2, 0.00, '芳香疏水',   'Aromatic'),
    'P': (115.13, -1.6, 112.7, 159.0,  8.0, 0.39, '刚性脯氨酸', 'Special (Pro)'),
    'S': (105.09, -0.8,  89.0, 155.0,  9.2, 1.42, '极性不带电', 'Polar'),
    'T': (119.12, -0.7, 116.1, 172.0,  8.6, 0.71, '极性不带电', 'Polar'),
    'W': (204.23, -0.9, 227.8, 285.0,  5.4, 0.13, '芳香疏水',   'Aromatic'),
    'Y': (181.19, -1.3, 193.6, 263.0,  6.2, 0.20, '芳香极性',   'Aromatic Polar'),
    'V': (117.15,  4.2, 140.0, 174.0,  5.9, 0.00, '疏水脂肪族', 'Hydrophobic'),
}

# Henderson-Hasselbalch side-chain pKa values (EMBOSS / Bjellqvist standard)
PKA_POS = {'K': 10.54, 'R': 12.48, 'H': 6.04}
PKA_NEG = {'D': 3.90,  'E': 4.07,  'C': 8.37, 'Y': 10.46}
PKA_NTERM = 8.0
PKA_CTERM = 3.1

# Grantham volume parameter for chemical distance calculation
GRANTHAM_VOL = {
    'A':31,'R':124,'N':56,'D':54,'C':55,'Q':85,'E':83,'G':3,'H':96,'I':111,
    'L':111,'K':119,'M':105,'F':132,'P':32.5,'S':32,'T':61,'W':170,'Y':136,'V':84,
}

# Standard BLOSUM62 symmetric table
_B62_ORDER = 'ARNDCQEGHILKMFPSTWYV'
_B62_ROWS = [
    [ 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0],
    [-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3],
    [-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3],
    [-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3],
    [ 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1],
    [-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2],
    [-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2],
    [ 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3],
    [-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3],
    [-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3],
    [-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1],
    [-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2],
    [-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1],
    [-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1],
    [-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2],
    [ 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2],
    [ 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0],
    [-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3],
    [-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1],
    [ 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4],
]
BLOSUM62 = {a: {b: _B62_ROWS[i][j] for j, b in enumerate(_B62_ORDER)} for i, a in enumerate(_B62_ORDER)}


def residue_charge_at_ph(aa, ph=7.4):
    aa = aa.upper()
    if aa in PKA_POS:
        return 1.0 / (1.0 + 10.0 ** (ph - PKA_POS[aa]))
    if aa in PKA_NEG:
        return -1.0 / (1.0 + 10.0 ** (PKA_NEG[aa] - ph))
    return 0.0


def sequence_charge_at_ph(seq, ph=7.4):
    q = 1.0 / (1.0 + 10.0 ** (ph - PKA_NTERM)) - 1.0 / (1.0 + 10.0 ** (PKA_CTERM - ph))
    for aa in seq:
        q += residue_charge_at_ph(aa, ph)
    return q


def sequence_pi(seq):
    lo, hi = 1.0, 14.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if sequence_charge_at_ph(seq, mid) > 0:
            lo = mid
        else:
            hi = mid
    return round(0.5 * (lo + hi), 2)


def grantham_distance(a, b):
    a, b = a.upper(), b.upper()
    if a == b:
        return 0.0, '同义/无变化'
    if a not in AA_PROPS or b not in AA_PROPS:
        return 0.0, '未知'
    dc = AA_PROPS[a][5] - AA_PROPS[b][5]
    dp = AA_PROPS[a][4] - AA_PROPS[b][4]
    dv = GRANTHAM_VOL[a] - GRANTHAM_VOL[b]
    d = math.sqrt(1.833 * dc * dc + 0.1018 * dp * dp + 0.000399 * dv * dv) * 50.723
    d = round(d, 1)
    if d <= 50:
        cls = '保守替换 (Conservative)'
    elif d <= 100:
        cls = '中度保守 (Mod. Conservative)'
    elif d <= 150:
        cls = '中度激进 (Mod. Radical)'
    else:
        cls = '激进替换 (Radical)'
    return d, cls


def win_to_wsl(p):
    p = str(Path(p).resolve())
    if len(p) >= 2 and p[1] == ':':
        return f'/mnt/{p[0].lower()}' + p[2:].replace('\\', '/')
    return p.replace('\\', '/')


# ------------------------------------------------------------------------------
# Fast Residue-Indexed PDB / mmCIF Parser (Handles 100,000+ atoms with ZERO lag!)
# ------------------------------------------------------------------------------
def parse_pdb_or_cif(file_path, subtype='H5', ref_fasta_path=None):
    """Parse any PDB or mmCIF into lightweight per-residue C-alpha records (including REMARK 350
    BIOMOLECULE 1 trimer transforms if present), align primary chain to subtype numbering, and
    compute whole-structure physicochemical profile & per-residue 3D exposure."""
    p = Path(file_path)
    text = p.read_text(encoding='utf-8', errors='replace')
    lines = text.splitlines()

    is_cif = (p.suffix.lower() == '.cif') or any(ln.startswith('_atom_site.') for ln in lines[:120])
    total_atoms = 0
    residues = []
    seen = set()
    biomt = {}  # mat_id -> 3x4 list

    if not is_cif:
        in_bio1 = False
        for ln in lines:
            if ln.startswith('REMARK 350 BIOMOLECULE:'):
                in_bio1 = (ln.split(':', 1)[1].strip() == '1')
            elif in_bio1 and ln.startswith('REMARK 350   BIOMT'):
                m = re.match(r'REMARK 350\s+BIOMT([123])\s+(\d+)\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)', ln)
                if m:
                    row_i = int(m.group(1)) - 1
                    mid = int(m.group(2))
                    biomt.setdefault(mid, [None, None, None])[row_i] = [float(m.group(k)) for k in (3, 4, 5, 6)]
            elif ln.startswith('ATOM  '):
                total_atoms += 1
                atom_name = ln[12:16].strip()
                if atom_name != 'CA':
                    continue
                alt = ln[16].strip()
                if alt not in ('', 'A', '1'):
                    continue
                res3 = ln[17:20].strip().upper()
                aa1 = AA3_TO_1.get(res3)
                if not aa1:
                    continue
                chain = ln[21].strip() or 'A'
                resseq = ln[22:26].strip()
                icode = ln[26].strip()
                resid = f'{resseq}{icode}'
                key = (chain, resid)
                if key in seen:
                    continue
                seen.add(key)
                try:
                    x, y, z = float(ln[30:38]), float(ln[38:46]), float(ln[46:54])
                    bfac = float(ln[60:66]) if len(ln) >= 66 and ln[60:66].strip() else 0.0
                except Exception:
                    continue
                residues.append({
                    'chain': chain, 'resid': resid, 'resseq': int(resseq), 'icode': icode,
                    'aa': aa1, 'res3': res3, 'x': x, 'y': y, 'z': z, 'bfactor': round(bfac, 2),
                })
    else:
        # Lightweight mmCIF _atom_site parser
        cols = []
        for ln in lines:
            s = ln.strip()
            if s.startswith('_atom_site.'):
                cols.append(s.split('.')[1])
            elif cols and (s.startswith('ATOM ') or s.startswith('HETATM ')):
                total_atoms += 1
                parts = s.split()
                if len(parts) < len(cols):
                    continue
                row = dict(zip(cols, parts))
                if row.get('group_PDB') != 'ATOM':
                    continue
                if row.get('label_atom_id', row.get('auth_atom_id')) != 'CA':
                    continue
                res3 = row.get('label_comp_id', '').upper()
                aa1 = AA3_TO_1.get(res3)
                if not aa1:
                    continue
                chain = row.get('auth_asym_id', row.get('label_asym_id', 'A'))
                resseq = row.get('auth_seq_id', row.get('label_seq_id', '0'))
                icode = row.get('pdbx_PDB_ins_code', '')
                if icode in ('.', '?'):
                    icode = ''
                resid = f'{resseq}{icode}'
                key = (chain, resid)
                if key in seen:
                    continue
                seen.add(key)
                try:
                    x, y, z = float(row['Cartn_x']), float(row['Cartn_y']), float(row['Cartn_z'])
                    bfac = float(row.get('B_iso_or_equiv', 0.0))
                except Exception:
                    continue
                residues.append({
                    'chain': chain, 'resid': resid, 'resseq': int(re.sub(r'\D', '', resseq) or 0),
                    'icode': icode, 'aa': aa1, 'res3': res3, 'x': x, 'y': y, 'z': z, 'bfactor': round(bfac, 2),
                })

    if not residues:
        raise ValueError('PDB/mmCIF 文件中未解析到蛋白质 Cα 原子，请检查文件格式。')

    # Group by chain
    chains_order = []
    by_chain = {}
    for r in residues:
        if r['chain'] not in by_chain:
            chains_order.append(r['chain'])
            by_chain[r['chain']] = []
        by_chain[r['chain']].append(r)

    # Identify primary HA1-like chain (longest first chain, usually Chain A)
    primary_chain = 'A' if 'A' in by_chain else max(chains_order, key=lambda c: len(by_chain[c]))
    prim_res = by_chain[primary_chain]

    # Build clean single biological trimer (~1,500 residues, NEVER 3 stacked trimers!)
    trimer_ca = []
    valid_biomt = [m for k, m in sorted(biomt.items()) if all(row is not None for row in m)]
    if all(c in by_chain for c in ('A', 'B', 'C', 'D', 'E', 'F')):
        # Extract the single canonical biological trimer (A/C/E = HA1, B/D/F = HA2)
        for ch_k in ('A', 'B', 'C', 'D', 'E', 'F'):
            for r in by_chain[ch_k]:
                trimer_ca.append({
                    'chain': r['chain'], 'orig_chain': 'A' if ch_k in ('A', 'C', 'E') else 'B',
                    'resid': r['resid'], 'aa': r['aa'], 'x': r['x'], 'y': r['y'], 'z': r['z'],
                })
    elif len(valid_biomt) == 3 and len(chains_order) <= 2:
        trimer_names = [('A', 'B'), ('C', 'D'), ('E', 'F')]
        for idx_m, mat in enumerate(valid_biomt):
            R = np.array([row[:3] for row in mat], dtype=float)
            T = np.array([row[3] for row in mat], dtype=float)
            c_map = {chains_order[0]: trimer_names[idx_m][0]}
            if len(chains_order) > 1:
                c_map[chains_order[1]] = trimer_names[idx_m][1]
            for r in residues:
                xyz = R @ np.array([r['x'], r['y'], r['z']]) + T
                trimer_ca.append({
                    'chain': c_map.get(r['chain'], r['chain']),
                    'orig_chain': r['chain'],
                    'resid': r['resid'],
                    'aa': r['aa'],
                    'x': float(xyz[0]), 'y': float(xyz[1]), 'z': float(xyz[2]),
                })
    else:
        keep_chs = chains_order[:6]
        for ch_k in keep_chs:
            for r in by_chain[ch_k]:
                trimer_ca.append({
                    'chain': r['chain'], 'orig_chain': r['chain'], 'resid': r['resid'],
                    'aa': r['aa'], 'x': r['x'], 'y': r['y'], 'z': r['z'],
                })

    # Upright align trimer_ca coordinates (+Y = head, -Y = stalk) for clean 3D browser preview!
    pts = np.array([[r['x'], r['y'], r['z']] for r in trimer_ca], dtype=float)
    ctr = pts.mean(axis=0)
    pts -= ctr
    prim_idx = [i for i, r in enumerate(trimer_ca) if r['orig_chain'] == primary_chain]
    other_idx = [i for i, r in enumerate(trimer_ca) if r['orig_chain'] != primary_chain]
    if prim_idx and other_idx:
        y_ax = pts[prim_idx].mean(axis=0) - pts[other_idx].mean(axis=0)
        y_ax /= (np.linalg.norm(y_ax) + 1e-9)
    else:
        _, _, vt = np.linalg.svd(pts, full_matrices=False)
        y_ax = vt[0] / np.linalg.norm(vt[0])
    chain_a_idx = [i for i, r in enumerate(trimer_ca) if r['chain'] == primary_chain] or prim_idx[:len(prim_res)]
    p_vec = pts[chain_a_idx].mean(axis=0)
    z_raw = p_vec - np.dot(p_vec, y_ax) * y_ax
    z_ax = z_raw / (np.linalg.norm(z_raw) + 1e-9)
    x_ax = np.cross(y_ax, z_ax)
    x_ax /= (np.linalg.norm(x_ax) + 1e-9)
    z_ax = np.cross(x_ax, y_ax)
    R_up = np.vstack([x_ax, y_ax, z_ax])
    pts_up = (R_up @ pts.T).T
    for r, coord in zip(trimer_ca, pts_up):
        r['x'] = round(float(coord[0]), 2)
        r['y'] = round(float(coord[1]), 2)
        r['z'] = round(float(coord[2]), 2)

    # Map Mature numbering -> PDB resid for primary chain
    # If H5 and reference FASTA is available, align primary reference HA1 to chain A!
    mature_to_pdb = {}
    pdb_to_mature = {}
    pdb_seq = ''.join(r['aa'] for r in prim_res)
    if subtype == 'H5' and ref_fasta_path and Path(ref_fasta_path).exists():
        recs = dict(parse_fasta_text(Path(ref_fasta_path).read_text(encoding='utf-8')))
        ref_k = next((k for k in recs if 'vac1' in k.lower() or 'ref' in k.lower()), next(iter(recs)))
        ref_prot = translate_best_frame(recs[ref_k])[16:16 + 323]
        aln = PairwiseAligner()
        aln.mode = 'global'
        aln.match_score = 3.0
        aln.mismatch_score = -1.0
        aln.open_gap_score = -5.0
        aln.extend_gap_score = -0.5
        best = aln.align(ref_prot, pdb_seq)[0]
        tb, qb = best.aligned
        for (ts, te), (qs, qe) in zip(tb, qb):
            for k in range(int(te) - int(ts)):
                m_pos = int(ts) + k + 1
                rid = prim_res[int(qs) + k]['resid']
                mature_to_pdb[m_pos] = rid
                pdb_to_mature[rid] = m_pos
    else:
        # Use PDB native integer numbering directly (e.g. for H3 or arbitrary custom PDBs)
        for idx_r, r in enumerate(prim_res):
            m_pos = r['resseq'] if r['resseq'] > 0 else (idx_r + 1)
            if m_pos not in mature_to_pdb:
                mature_to_pdb[m_pos] = r['resid']
                pdb_to_mature[r['resid']] = m_pos

    # Compute 3D neighbor counts (within 10 A in the biological assembly) for exposure estimation
    all_xyz = np.array([[r['x'], r['y'], r['z']] for r in trimer_ca], dtype=float)
    prim_assembly_idx = [i for i, r in enumerate(trimer_ca) if r['chain'] == 'A' or (len(trimer_ca) == len(residues) and r['chain'] == primary_chain)]
    prim_assembly_idx = prim_assembly_idx[:len(prim_res)]
    prim_res_enriched = []
    for k, r in enumerate(prim_res):
        ai = prim_assembly_idx[k] if k < len(prim_assembly_idx) else k
        d_vec = np.linalg.norm(all_xyz - all_xyz[ai], axis=1)
        nb_10 = int(np.sum((d_vec > 0.1) & (d_vec <= 10.0)))
        if nb_10 <= 13:
            exp_lbl = '表面暴露 (Exposed)'
        elif nb_10 <= 20:
            exp_lbl = '半暴露 (Partially Buried)'
        else:
            exp_lbl = '内部包埋 (Buried)'
        m_pos = pdb_to_mature.get(r['resid'])
        prim_res_enriched.append({
            'index': k,
            'mature_pos': m_pos,
            'pdb_resid': r['resid'],
            'aa': r['aa'],
            'res3': r['res3'],
            'bfactor': r['bfactor'],
            'neighbors_10A': nb_10,
            'exposure': exp_lbl,
            'charge_74': round(residue_charge_at_ph(r['aa'], 7.4), 3),
            'hydropathy': AA_PROPS[r['aa']][1],
            'volume': AA_PROPS[r['aa']][2],
            'x': trimer_ca[ai]['x'],
            'y': trimer_ca[ai]['y'],
            'z': trimer_ca[ai]['z'],
        })

    # Attach mature_pos to trimer_ca for interactive coloring in browser
    for r in trimer_ca:
        if r['orig_chain'] == primary_chain:
            r['mature_pos'] = pdb_to_mature.get(r['resid'])
        else:
            r['mature_pos'] = None

    # Whole primary chain baseline physicochemical summary
    summary = compute_chain_physicochem(pdb_seq, ph=7.4)
    summary.update({
        'file_name': p.name,
        'total_atoms_in_file': total_atoms,
        'unique_residues_monomer': len(residues),
        'assembly_residues_rendered': len(trimer_ca),
        'chains': chains_order,
        'primary_chain': primary_chain,
        'has_biomt_trimer': (len(valid_biomt) == 3),
        'subtype_mapping': subtype,
    })

    return {
        'summary': summary,
        'primary_residues': prim_res_enriched,
        'trimer_ca': trimer_ca,
        'mature_to_pdb': {str(k): v for k, v in mature_to_pdb.items()},
        'pdb_to_mature': pdb_to_mature,
    }


def compute_chain_physicochem(seq, ph=7.4):
    clean = [aa for aa in seq.upper() if aa in AA_PROPS]
    n = len(clean)
    if n == 0:
        return {}
    mw = sum(AA_PROPS[a][0] for a in clean) - 18.015 * (n - 1)
    gravy = sum(AA_PROPS[a][1] for a in clean) / n
    net_q = sequence_charge_at_ph(''.join(clean), ph)
    pi = sequence_pi(''.join(clean))
    n_pos = sum(1 for a in clean if a in ('K', 'R'))
    n_his = sum(1 for a in clean if a == 'H')
    n_neg = sum(1 for a in clean if a in ('D', 'E'))
    n_aro = sum(1 for a in clean if a in ('F', 'W', 'Y'))
    n_hyd = sum(1 for a in clean if a in ('A', 'V', 'I', 'L', 'M', 'F', 'W'))
    aliphatic = 100.0 * (clean.count('A') + 2.9 * clean.count('V') + 3.9 * (clean.count('I') + clean.count('L'))) / n
    return {
        'length': n,
        'ph': ph,
        'mw_kda': round(mw / 1000.0, 2),
        'pi': pi,
        'net_charge': round(net_q, 2),
        'gravy': round(gravy, 3),
        'aliphatic_index': round(aliphatic, 1),
        'aromatic_pct': round(n_aro / n * 100.0, 1),
        'hydrophobic_pct': round(n_hyd / n * 100.0, 1),
        'n_basic_KR': n_pos,
        'n_his': n_his,
        'n_acidic_DE': n_neg,
    }


def simulate_mutations_physicochem(parsed_struct, mutations, ph=7.4):
    """Given parsed structure and list of {'pos': int/str, 'mut_aa': 'N', 'wt_aa': optional},
    compute detailed per-site A->B physicochemical deltas, 10A 3D electrostatic neighborhood,
    N-glycosylation effect, and cumulative chain net charge & pI shift."""
    prim = parsed_struct['primary_residues']
    by_mature = {str(r['mature_pos']): r for r in prim if r['mature_pos'] is not None}
    by_pdb = {str(r['pdb_resid']): r for r in prim}
    seq_before_list = [r['aa'] for r in prim]
    seq_after_list = list(seq_before_list)

    all_xyz = np.array([[r['x'], r['y'], r['z']] for r in prim], dtype=float)
    rows = []

    for item in mutations:
        pos_key = str(item.get('pos', '')).strip()
        mut_aa = str(item.get('mut_aa', '')).strip().upper()
        if mut_aa not in AA_PROPS:
            continue
        rec = by_mature.get(pos_key) or by_pdb.get(pos_key)
        if not rec:
            continue

        idx = rec['index']
        wt_aa = str(item.get('wt_aa') or rec['aa']).strip().upper()
        if wt_aa not in AA_PROPS:
            wt_aa = rec['aa']
        seq_before_list[idx] = wt_aa
        seq_after_list[idx] = mut_aa

        q_wt = residue_charge_at_ph(wt_aa, ph)
        q_mt = residue_charge_at_ph(mut_aa, ph)
        dq = q_mt - q_wt

        mw_wt, hyd_wt, vol_wt, asa_wt, pol_wt, _, cls_wt, _ = AA_PROPS[wt_aa]
        mw_mt, hyd_mt, vol_mt, asa_mt, pol_mt, _, cls_mt, _ = AA_PROPS[mut_aa]
        g_dist, g_cls = grantham_distance(wt_aa, mut_aa)
        b62 = BLOSUM62[wt_aa][mut_aa]

        # Local 10 A 3D charged neighbors on primary chain
        d_vec = np.linalg.norm(all_xyz - all_xyz[idx], axis=1)
        nb_charged = []
        local_q = 0.0
        for j, d in enumerate(d_vec):
            if 0.1 < d <= 10.0:
                qj = residue_charge_at_ph(prim[j]['aa'], ph)
                if abs(qj) >= 0.04:
                    local_q += qj
                    lbl_p = prim[j]['mature_pos'] if prim[j]['mature_pos'] is not None else prim[j]['pdb_resid']
                    nb_charged.append((float(d), f"{prim[j]['aa']}{lbl_p} ({d:.1f}Å, {qj:+.1f})"))
        nb_charged.sort(key=lambda x: x[0])

        # N-glycosylation impact check in window [idx-2 .. idx+2]
        def has_gly_around(s_arr, center_i):
            hits = []
            for s0 in range(max(0, center_i - 2), min(len(s_arr) - 2, center_i + 1)):
                if s_arr[s0] == 'N' and s_arr[s0 + 1] != 'P' and s_arr[s0 + 2] in ('S', 'T'):
                    p0 = prim[s0]['mature_pos'] or prim[s0]['pdb_resid']
                    hits.append(f"N{p0}{s_arr[s0+1]}{s_arr[s0+2]}")
            return hits

        tmp_arr = list(seq_before_list)
        tmp_arr[idx] = wt_aa
        gly_before = has_gly_around(tmp_arr, idx)
        tmp_arr[idx] = mut_aa
        gly_after = has_gly_around(tmp_arr, idx)
        if not gly_before and gly_after:
            gly_eff = f"获得糖基化 (+{','.join(gly_after)})"
        elif gly_before and not gly_after:
            gly_eff = f"丢失糖基化 (-{','.join(gly_before)})"
        elif gly_before:
            gly_eff = f"保留 ({','.join(gly_after)})"
        else:
            gly_eff = "无"

        rows.append({
            'pos': rec['mature_pos'] if rec['mature_pos'] is not None else rec['pdb_resid'],
            'pdb_resid': rec['pdb_resid'],
            'mutation': f"{wt_aa}{rec['mature_pos'] if rec['mature_pos'] is not None else rec['pdb_resid']}{mut_aa}",
            'wt_aa': wt_aa,
            'mut_aa': mut_aa,
            'wt_class': cls_wt,
            'mut_class': cls_mt,
            'charge_wt': round(q_wt, 2),
            'charge_mut': round(q_mt, 2),
            'delta_charge': round(dq, 2),
            'hydropathy_wt': round(hyd_wt, 2),
            'hydropathy_mut': round(hyd_mt, 2),
            'delta_hydropathy': round(hyd_mt - hyd_wt, 2),
            'volume_wt': round(vol_wt, 1),
            'volume_mut': round(vol_mt, 1),
            'delta_volume': round(vol_mt - vol_wt, 1),
            'delta_asa': round(asa_mt - asa_wt, 1),
            'delta_mw': round(mw_mt - mw_wt, 2),
            'delta_polarity': round(pol_mt - pol_wt, 2),
            'grantham_dist': g_dist,
            'grantham_class': g_cls,
            'blosum62': b62,
            'exposure': rec['exposure'],
            'neighbors_10A': rec['neighbors_10A'],
            'local_env_charge_10A': round(local_q, 2),
            'nearby_charged': '; '.join(x[1] for x in nb_charged[:5]) or '无',
            'glycan_effect': gly_eff,
        })

    before_chain = compute_chain_physicochem(''.join(seq_before_list), ph=ph)
    after_chain = compute_chain_physicochem(''.join(seq_after_list), ph=ph)
    return {
        'ph': ph,
        'per_site': rows,
        'chain_before': before_chain,
        'chain_after': after_chain,
        'chain_delta': {
            'delta_net_charge': round(after_chain['net_charge'] - before_chain['net_charge'], 2),
            'delta_pi': round(after_chain['pi'] - before_chain['pi'], 2),
            'delta_gravy': round(after_chain['gravy'] - before_chain['gravy'], 4),
            'delta_mw_da': round((after_chain['mw_kda'] - before_chain['mw_kda']) * 1000.0, 1),
        },
    }


# ------------------------------------------------------------------------------
# Zero-Crossing Horizontal Leader Line Solver & Image-4 SVG/PNG Compositor
# ------------------------------------------------------------------------------
def _repel_1d(ys, ymin, ymax, min_gap):
    if not ys:
        return []
    order = np.argsort(ys)
    vals = np.array([ys[i] for i in order], dtype=float)
    vals[0] = max(vals[0], ymin)
    for k in range(1, len(vals)):
        if vals[k] < vals[k - 1] + min_gap:
            vals[k] = vals[k - 1] + min_gap
    if vals[-1] > ymax:
        vals[-1] = ymax
        for k in range(len(vals) - 2, -1, -1):
            if vals[k] > vals[k + 1] - min_gap:
                vals[k] = vals[k + 1] - min_gap
    if vals[0] < ymin:
        vals = np.linspace(ymin, ymax, len(vals))
    out = [0.0] * len(ys)
    for idx_o, v in zip(order, vals):
        out[idx_o] = float(v)
    return out


def _ccw(ax, ay, bx, by, cx, cy):
    return (cy - ay) * (bx - ax) - (by - ay) * (cx - ax)


def _intersect(p1, p2, q1, q2):
    d1 = _ccw(q1[0], q1[1], q2[0], q2[1], p1[0], p1[1])
    d2 = _ccw(q1[0], q1[1], q2[0], q2[1], p2[0], p2[1])
    d3 = _ccw(p1[0], p1[1], p2[0], p2[1], q1[0], q1[1])
    d4 = _ccw(p1[0], p1[1], p2[0], p2[1], q2[0], q2[1])
    return ((d1 > 1e-6 and d2 < -1e-6) or (d1 < -1e-6 and d2 > 1e-6)) and ((d3 > 1e-6 and d4 < -1e-6) or (d3 < -1e-6 and d4 > 1e-6))


def layout_zero_crossing_callouts(items, W, H, x_left, x_right):
    """Split anchors cleanly to left/right margins and solve zero-crossing label Y coordinates."""
    left_g = [d for d in items if d['u'] < W * 0.50]
    right_g = [d for d in items if d['u'] >= W * 0.50]

    def solve_side(grp, x_end):
        k = len(grp)
        if k == 0:
            return []
        ymin, ymax = H * 0.08, H * 0.88
        min_gap = max(34.0, min(68.0, (ymax - ymin) / max(k, 1) * 0.72))
        slots = _repel_1d(sorted([d['v'] for d in grp]), ymin, ymax, min_gap)
        if k <= 7:
            best_p, best_cost = tuple(range(k)), 1e18
            for perm in itertools.permutations(range(k)):
                segs = [((grp[i]['u'], grp[i]['v']), (x_end, slots[perm[i]])) for i in range(k)]
                cross = sum(1 for a in range(k) for b in range(a + 1, k) if _intersect(segs[a][0], segs[a][1], segs[b][0], segs[b][1]))
                dy_cost = sum(abs(grp[i]['v'] - slots[perm[i]]) for i in range(k))
                cost = cross * 1e6 + dy_cost
                if cost < best_cost:
                    best_cost = cost
                    best_p = perm
            return [(grp[i], slots[best_p[i]]) for i in range(k)]
        grp_s = sorted(grp, key=lambda d: d['v'])
        return list(zip(grp_s, slots))

    return solve_side(left_g, x_left), solve_side(right_g, x_right)


def render_image4_surface(
    pdb_path,
    parsed_struct,
    regions,
    markers,
    out_dir,
    rot_y=16.0,
    rot_x=0.0,
    quality='standard',
    representation='surface',
    trimer_mode=True,
    show_legend=True,
    font_size=18,
    wsl_distro='Ubuntu-22.04',
):
    """Render Image-4-style 3D crystal structure with custom region colors & custom per-site
    markers/colors, exporting BOTH high-res PNG and true vector-callout SVG."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    m2p = parsed_struct['mature_to_pdb']

    # Convert regions & markers to PDB residue IDs
    pymol_regions = []
    for reg in regions:
        rids = []
        for p in parse_range_string(reg.get('ranges', '')):
            rid = m2p.get(str(p)) or str(p)
            rids.append(rid)
        pymol_regions.append({
            'name': reg.get('name', 'Site'),
            'color': reg.get('header_color', reg.get('color', '#B9EA5B')),
            'pdb_resids': rids,
        })

    pymol_markers = []
    for mk in markers:
        pos_s = str(mk.get('pos', '')).strip()
        if not pos_s:
            continue
        rid = m2p.get(pos_s) or pos_s
        pymol_markers.append({
            'pos': pos_s,
            'pdb_resid': rid,
            'label': str(mk.get('label') or pos_s),
            'color': mk.get('color', '#E11D48'),
        })

    W, H = {'preview': (520, 690), 'standard': (840, 1120), 'high': (1160, 1540)}.get(quality, (840, 1120))
    use_wsl = (platform.system() == 'Windows') and (not shutil.which('pymol'))

    job = {
        'pdb': win_to_wsl(pdb_path) if use_wsl else str(Path(pdb_path).resolve()),
        'out_dir': win_to_wsl(out_dir) if use_wsl else str(out_dir.resolve()),
        'primary_chain': parsed_struct['summary']['primary_chain'],
        'trimer_mode': bool(trimer_mode),
        'representation': representation,
        'rot_y': float(rot_y),
        'rot_x': float(rot_x),
        'width': W,
        'height': H,
        'transparent_bg': True,
        'regions': pymol_regions,
        'markers': pymol_markers,
    }
    job_file = out_dir / 'pymol_custom_job.json'
    job_file.write_text(json.dumps(job, indent=2), encoding='utf-8')

    worker = Path(__file__).resolve().parent / 'pymol_custom_worker.py'
    used_pymol = False
    try:
        if use_wsl:
            cmd = ['wsl', '-d', wsl_distro, '--', 'python3', win_to_wsl(worker), win_to_wsl(job_file)]
        else:
            cmd = [sys.executable, str(worker), str(job_file)]
        res = subprocess.run(cmd, capture_output=True, text=True, encoding='utf-8', errors='replace', timeout=180)
        if res.returncode == 0 and (out_dir / 'surface_raw.png').exists():
            used_pymol = True
    except Exception:
        used_pymol = False

    if not used_pymol:
        # Clean pure-Python shaded 3D sphere-surface fallback (guarantees it works even without PyMOL!)
        _render_fallback_surface(parsed_struct, pymol_regions, pymol_markers, out_dir, W, H, rot_y, rot_x)

    meta = json.loads((out_dir / 'render_meta.json').read_text(encoding='utf-8'))
    anchors = meta.get('anchors', {})
    raw_png = out_dir / 'surface_raw.png'

    # Compose Image-4 style figure: crisp surface + zero-crossing horizontal leader lines + bottom legend!
    pad_x = int(W * 0.42)
    pad_top = 24
    pad_bot = 128 if show_legend else 24
    tot_w = W + pad_x * 2
    tot_h = H + pad_top + pad_bot

    items = []
    for mk in pymol_markers:
        anc = anchors.get(mk['pdb_resid'])
        if anc:
            items.append({
                'u': anc['u'], 'v': anc['v'],
                'label': mk['label'], 'color': mk['color'],
            })

    x_left_end = int(W * 0.04)
    x_right_end = int(W * 0.96)
    left_solved, right_solved = layout_zero_crossing_callouts(items, W, H, x_left_end, x_right_end)

    # 1. Build TRUE Vector SVG (embedding crisp ray-traced molecular surface PNG + pure vector lines/dots/labels/legend!)
    b64_png = base64.b64encode(raw_png.read_bytes()).decode('ascii')
    svg_parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{tot_w}" height="{tot_h}" viewBox="0 0 {tot_w} {tot_h}">',
        f'<rect width="100%" height="100%" fill="white"/>',
        f'<image x="{pad_x}" y="{pad_top}" width="{W}" height="{H}" href="data:image/png;base64,{b64_png}"/>',
    ]

    f_sz = int(round(font_size * (W / 840.0)))
    for grp_solved, is_left in ((left_solved, True), (right_solved, False)):
        for it, ly in grp_solved:
            ax_px = pad_x + it['u']
            ay_px = pad_top + it['v']
            tx_px = (pad_x - 36) if is_left else (pad_x + W + 36)
            ty_px = pad_top + ly
            # Leader line (crisp dark slate like Image 4!)
            svg_parts.append(
                f'<line x1="{ax_px:.1f}" y1="{ay_px:.1f}" x2="{tx_px:.1f}" y2="{ty_px:.1f}" '
                f'stroke="#1E293B" stroke-width="2.4" stroke-linecap="round"/>'
            )
            # Crisp dot anchor with white outer ring
            svg_parts.append(
                f'<circle cx="{ax_px:.1f}" cy="{ay_px:.1f}" r="6.5" fill="#0F172A" stroke="white" stroke-width="2.6"/>'
            )
            anchor_attr = 'end' if is_left else 'start'
            lbl_x = tx_px - 10 if is_left else tx_px + 10
            safe_lbl = it['label'].replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;')
            svg_parts.append(
                f'<text x="{lbl_x:.1f}" y="{ty_px + f_sz * 0.36:.1f}" text-anchor="{anchor_attr}" '
                f'font-family="Arial, Microsoft YaHei, sans-serif" font-size="{f_sz}" font-weight="700" fill="#0F172A">{safe_lbl}</text>'
            )

    # Bottom crisp legend box (identical to Image 4!)
    if show_legend:
        leg_items = [(r['name'], r['color']) for r in pymol_regions]
        # Add unique marker colors/labels to legend
        mk_colors_seen = []
        for mk in pymol_markers:
            if mk['color'] not in mk_colors_seen:
                mk_colors_seen.append(mk['color'])
        if len(mk_colors_seen) == 1:
            leg_items.append(('突变位点', mk_colors_seen[0]))
        else:
            for mk in pymol_markers[:4]:
                leg_items.append((mk['label'], mk['color']))

        n_leg = len(leg_items)
        ncols = min(3, max(1, n_leg))
        nrows = math.ceil(n_leg / ncols)
        box_w = min(tot_w - 80, ncols * 255 + 48)
        box_h = nrows * 38 + 26
        bx0 = (tot_w - box_w) / 2.0
        by0 = pad_top + H + 14
        svg_parts.append(
            f'<rect x="{bx0:.1f}" y="{by0:.1f}" width="{box_w:.1f}" height="{box_h:.1f}" rx="8" '
            f'fill="#FFFFFF" stroke="#94A3B8" stroke-width="1.5"/>'
        )
        col_step = (box_w - 40) / ncols
        for idx_l, (lname, lcol) in enumerate(leg_items):
            r_i, c_i = divmod(idx_l, ncols)
            lx0 = bx0 + 24 + c_i * col_step
            ly0 = by0 + 18 + r_i * 38
            safe_ln = lname.replace('&', '&amp;').replace('<', '&lt;')
            svg_parts.append(
                f'<rect x="{lx0:.1f}" y="{ly0:.1f}" width="44" height="20" rx="2" fill="{lcol}" stroke="#334155" stroke-width="1.3"/>'
            )
            svg_parts.append(
                f'<text x="{lx0 + 56:.1f}" y="{ly0 + 16:.1f}" font-family="Arial, Microsoft YaHei, sans-serif" '
                f'font-size="{max(16, int(f_sz * 0.85))}" font-weight="600" fill="#0F172A">{safe_ln}</text>'
            )

    svg_parts.append('</svg>')
    svg_path = out_dir / 'crystal_structure.svg'
    svg_path.write_text('\n'.join(svg_parts), encoding='utf-8')

    # 2. Compose matching high-res PNG via Matplotlib (crisp raster ready for PowerPoint/Word!)
    png_path = out_dir / 'crystal_structure.png'
    _compose_png_matching_svg(raw_png, left_solved, right_solved, pymol_regions, pymol_markers,
                              W, H, pad_x, pad_top, pad_bot, show_legend, f_sz, png_path)

    return {
        'used_pymol': used_pymol,
        'png_path': str(png_path),
        'svg_path': str(svg_path),
        'n_anchored_markers': len(items),
        'total_markers': len(pymol_markers),
    }


def _compose_png_matching_svg(raw_png, left_solved, right_solved, regions, markers, W, H, pad_x, pad_top, pad_bot, show_legend, f_sz, out_png):
    plt.rcParams['font.sans-serif'] = ['Microsoft YaHei', 'SimHei', 'Arial', 'DejaVu Sans']
    plt.rcParams['axes.unicode_minus'] = False
    im = Image.open(raw_png).convert('RGBA')
    bg = Image.new('RGBA', im.size, (255, 255, 255, 255))
    bg.alpha_composite(im)
    arr = np.asarray(bg.convert('RGB'))

    tot_w = W + pad_x * 2
    tot_h = H + pad_top + pad_bot
    fig = plt.figure(figsize=(tot_w / 140.0, tot_h / 140.0), dpi=300, facecolor='white')
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, tot_w)
    ax.set_ylim(tot_h, 0)
    ax.axis('off')
    ax.imshow(arr, extent=[pad_x, pad_x + W, pad_top + H, pad_top], interpolation='antialiased')

    mpl_fs = max(9.5, f_sz * 0.56)
    for grp_solved, is_left in ((left_solved, True), (right_solved, False)):
        for it, ly in grp_solved:
            ax_px = pad_x + it['u']
            ay_px = pad_top + it['v']
            tx_px = (pad_x - 36) if is_left else (pad_x + W + 36)
            ty_px = pad_top + ly
            ax.plot([ax_px, tx_px], [ay_px, ty_px], color='#1E293B', lw=1.45, solid_capstyle='round', zorder=4)
            ax.scatter([ax_px], [ay_px], s=32, facecolor='#0F172A', edgecolor='white', linewidth=1.3, zorder=5)
            ax.text(tx_px - 10 if is_left else tx_px + 10, ty_px, it['label'],
                    ha='right' if is_left else 'left', va='center',
                    fontsize=mpl_fs, fontweight='bold', color='#0F172A', zorder=6)

    if show_legend:
        handles = [mpatches.Patch(facecolor=r['color'], edgecolor='#334155', lw=0.8, label=r['name']) for r in regions]
        mk_cols = []
        for mk in markers:
            if mk['color'] not in mk_cols:
                mk_cols.append(mk['color'])
        if len(mk_cols) == 1:
            handles.append(mpatches.Patch(facecolor=mk_cols[0], edgecolor='#334155', lw=0.8, label='突变位点'))
        else:
            for mk in markers[:4]:
                handles.append(mpatches.Patch(facecolor=mk['color'], edgecolor='#334155', lw=0.8, label=mk['label']))
        ax.legend(handles=handles, loc='lower center', bbox_to_anchor=(0.5, 0.015),
                  ncol=min(3, max(1, len(handles))), frameon=True, facecolor='white',
                  edgecolor='#94A3B8', fontsize=max(8.5, mpl_fs * 0.85), handlelength=2.0)

    fig.savefig(out_png, dpi=300, facecolor='white')
    plt.close(fig)


def _render_fallback_surface(parsed_struct, regions, markers, out_dir, W, H, rot_y, rot_x):
    """Pure-Python depth-sorted shaded C-alpha molecular surface fallback when PyMOL isn't installed."""
    ca = parsed_struct['trimer_ca']
    pts = np.array([[r['x'], r['y'], r['z']] for r in ca], dtype=float)
    ty = np.deg2rad(rot_y)
    tx = np.deg2rad(rot_x)
    Ry = np.array([[np.cos(ty), 0, np.sin(ty)], [0, 1, 0], [-np.sin(ty), 0, np.cos(ty)]])
    Rx = np.array([[1, 0, 0], [0, np.cos(tx), -np.sin(tx)], [0, np.sin(tx), np.cos(tx)]])
    pts_r = (Rx @ Ry @ pts.T).T

    reg_map = {}
    for reg in regions:
        for rid in reg['pdb_resids']:
            reg_map[rid] = reg['color']
    mk_map = {mk['pdb_resid']: mk['color'] for mk in markers}

    order = np.argsort(pts_r[:, 2])  # back to front
    xs, ys = pts_r[:, 0], pts_r[:, 1]
    span = max(xs.max() - xs.min(), ys.max() - ys.min()) * 1.15 + 1e-6
    cx, cy = (xs.max() + xs.min()) / 2.0, (ys.max() + ys.min()) / 2.0

    fig = plt.figure(figsize=(W / 150.0, H / 150.0), dpi=150, facecolor='white')
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(cx - span * W / H * 0.52, cx + span * W / H * 0.52)
    ax.set_ylim(cy - span * 0.52, cy + span * 0.52)
    ax.axis('off')

    z_norm = (pts_r[:, 2] - pts_r[:, 2].min()) / (pts_r[:, 2].ptp() + 1e-6)
    colors, sizes = [], []
    for idx in order:
        r = ca[idx]
        rid = r['resid']
        if rid in mk_map:
            col, sz = mk_map[rid], 145
        elif rid in reg_map and r['orig_chain'] == parsed_struct['summary']['primary_chain']:
            col, sz = reg_map[rid], 125
        else:
            shade = int(195 + 48 * z_norm[idx])
            col, sz = f'#{shade:02x}{shade:02x}{min(255, shade+6):02x}', 110
        colors.append(col)
        sizes.append(sz)

    ax.scatter(pts_r[order, 0], pts_r[order, 1], s=sizes, c=colors, edgecolors='#94A3B8', linewidths=0.25)
    raw_png = out_dir / 'surface_raw.png'
    fig.savefig(raw_png, dpi=150, facecolor='white')

    # Project front-most marker pixel coords
    anchors = {}
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    for mk in markers:
        rid = mk['pdb_resid']
        cands = [i for i, r in enumerate(ca) if r['resid'] == rid]
        if cands:
            best_i = max(cands, key=lambda i: pts_r[i, 2])
            u = (pts_r[best_i, 0] - x0) / (x1 - x0) * W
            v = (1.0 - (pts_r[best_i, 1] - y0) / (y1 - y0)) * H
            anchors[rid] = {'u': round(float(u), 1), 'v': round(float(v), 1), 'area': 100, 'radius': 8.0, 'chain': ca[best_i]['chain']}
    plt.close(fig)
    (out_dir / 'render_meta.json').write_text(json.dumps({'width': W, 'height': H, 'anchors': anchors}, indent=2), encoding='utf-8')
