#!/usr/bin/env python3
"""antigenic_engine.py -- Smart Cross-HI table auto-parser (CSV/TSV/XLSX, auto-detects Antigens
vs Sera vs Metadata columns & <80 censored titers), Racmacs 2D & 3D runner, standard template
generator, and Image-6-style 3D Antigenic Map (with floor drop-lines & 1 AU scale) SVG/PNG exporter.
"""
import io
import math
import re
import subprocess
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


META_KEYWORDS = {
    'lineage', 'branch', 'clade', 'group', 'cluster', 'subtype', 'year', 'date',
    'host', 'region', 'province', 'note', 'notes', 'type', 'antigenic_group', 'color',
}
TITER_RE = re.compile(r'^(?:[<>]=?\s*)?(?:1:)?\d+(?:\.\d+)?$')


def is_titer_cell(val):
    s = str(val).strip()
    if s in ('', '*', '-', 'NA', 'N/A', 'nan', 'None', 'ND'):
        return True
    return bool(TITER_RE.match(s))


def parse_titer_numeric(val):
    s = str(val).strip().replace('1:', '')
    if s in ('', '*', '-', 'NA', 'N/A', 'nan', 'None', 'ND'):
        return np.nan, '*'
    if s.startswith('<'):
        try:
            return float(s.lstrip('<=').strip()) / 2.0, s
        except Exception:
            return np.nan, s
    if s.startswith('>'):
        try:
            return float(s.lstrip('>=').strip()) * 2.0, s
        except Exception:
            return np.nan, s
    try:
        fv = float(s)
        return fv, str(int(fv)) if fv.is_integer() else s
    except Exception:
        return np.nan, s


def parse_hi_table_auto(file_bytes, filename='hi_table.csv'):
    """Read CSV/TSV/XLSX HI table and AUTOMATICALLY recognize:
      * Antigen name column (rows)
      * Serum columns (titer columns)
      * Optional metadata columns (Lineage/Branch/Group/Year)
      * Left-censored (<80) & missing (*) counts + homologous pairs
    """
    ext = Path(filename).suffix.lower()
    if ext in ('.xlsx', '.xls'):
        df = pd.read_excel(io.BytesIO(file_bytes))
    else:
        raw_txt = file_bytes.decode('utf-8-sig', errors='replace')
        sep = '\t' if (ext == '.tsv' or ('\t' in raw_txt.splitlines()[0] and ',' not in raw_txt.splitlines()[0])) else ','
        df = pd.read_csv(io.StringIO(raw_txt), sep=sep)

    df = df.dropna(how='all').reset_index(drop=True)
    if df.shape[0] < 2 or df.shape[1] < 2:
        raise ValueError('HI 表格至少需要包含 2 株抗原和 1 列血清滴度数据。')

    # First column is always Antigen / Strain name
    ag_col = df.columns[0]
    df[ag_col] = df[ag_col].astype(str).str.strip()

    serum_cols = []
    meta_cols = []
    for c in df.columns[1:]:
        cl = str(c).strip().lower()
        vals = df[c].tolist()
        non_empty = [v for v in vals if str(v).strip() not in ('', 'nan', 'None')]
        titer_ratio = (sum(1 for v in non_empty if is_titer_cell(v)) / max(1, len(non_empty)))
        # Avoid classifying 'Year' (all 2018-2029) as a serum column
        if cl in META_KEYWORDS:
            meta_cols.append(c)
        elif titer_ratio >= 0.75:
            serum_cols.append(c)
        else:
            meta_cols.append(c)

    if not serum_cols:
        raise ValueError('未自动识别到有效的血清滴度列（数值或 <80 / <40 格式），请下载标准模板对照格式。')

    # Clean HI matrix (Antigens x Sera)
    antigens = df[ag_col].tolist()
    sera = [str(c).strip() for c in serum_cols]
    clean_rows = []
    n_censored = 0
    n_missing = 0
    homologous = []

    log2_drop = pd.DataFrame(index=antigens, columns=sera, dtype=float)
    num_mat = np.zeros((len(antigens), len(sera)), dtype=float)

    for j, c in enumerate(serum_cols):
        for i in range(len(antigens)):
            raw_v = str(df.iloc[i][c]).strip()
            v_num, v_str = parse_titer_numeric(raw_v)
            num_mat[i, j] = v_num
            if v_str.startswith('<'):
                n_censored += 1
            elif v_str == '*':
                n_missing += 1

    # Detect group/lineage column if present in metadata
    group_col = next((c for c in meta_cols if str(c).strip().lower() in ('lineage', 'branch', 'group', 'clade', 'cluster')), None)
    group_map = {}
    for i, ag in enumerate(antigens):
        group_map[ag] = str(df.iloc[i][group_col]).strip() if group_col and pd.notna(df.iloc[i][group_col]) else 'Default'

    # Homologous pair detection & Log2 drop relative to homologous or column max
    for j, sr in enumerate(sera):
        col_vals = num_mat[:, j]
        cmax = float(np.nanmax(col_vals)) if np.isfinite(col_vals).any() else 1.0
        hom_idx = None
        sr_norm = re.sub(r'[^a-z0-9]', '', sr.lower())
        for i, ag in enumerate(antigens):
            ag_norm = re.sub(r'[^a-z0-9]', '', ag.lower())
            if ag_norm == sr_norm or (len(sr_norm) >= 4 and (sr_norm in ag_norm or ag_norm in sr_norm)):
                hom_idx = i
                homologous.append({'antigen': ag, 'serum': sr, 'titer': str(df.iloc[i][serum_cols[j]]).strip()})
                break
        basis = float(col_vals[hom_idx]) if (hom_idx is not None and np.isfinite(col_vals[hom_idx]) and col_vals[hom_idx] > 0) else cmax
        for i, ag in enumerate(antigens):
            v = col_vals[i]
            log2_drop.loc[ag, sr] = round(math.log2(basis / v), 2) if (np.isfinite(v) and v > 0 and basis > 0) else np.nan

    # Build Racmacs-ready clean table
    df_clean = pd.DataFrame({'Strain': antigens})
    for c, sr in zip(serum_cols, sera):
        df_clean[sr] = [parse_titer_numeric(df.iloc[i][c])[1] for i in range(len(antigens))]

    # Preview rows
    for i, ag in enumerate(antigens):
        row = {'Antigen': ag, 'Group': group_map[ag]}
        for sr in sera:
            row[sr] = df_clean.loc[i, sr]
        clean_rows.append(row)

    return {
        'antigens': antigens,
        'sera': sera,
        'meta_cols': [str(c) for c in meta_cols],
        'group_map': group_map,
        'n_antigens': len(antigens),
        'n_sera': len(sera),
        'n_censored': n_censored,
        'n_missing': n_missing,
        'homologous': homologous,
        'clean_df': df_clean,
        'table_rows': clean_rows,
        'log2_drop': log2_drop.fillna(0.0).to_dict(orient='index'),
    }


def run_racmacs_analysis(r_exe, r_script, df_clean, out_dir, dims_mode='both', n_opt=300, min_basis='none', run_dim_test=True, seed=20261210):
    """Execute R Racmacs 2D & 3D optimization and return parsed coordinates, stress, and distances."""
    if not r_exe or not Path(r_exe).exists():
        raise RuntimeError('未检测到本地 Rscript，请先在「环境与文件管理」中配置 Rscript 路径。')
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    in_csv = out_dir / 'racmacs_input_hi.csv'
    df_clean.to_csv(in_csv, index=False)

    # Clear stale outputs from previous runs so mode/dim-test switches never leak old files
    for old_f in ('racmacs_dimension_test.csv', 'racmacs_coords_2d.csv', 'racmacs_coords_3d.csv',
                  'antigenic_dist_ag_ag_2d.csv', 'antigenic_dist_ag_ag_3d.csv'):
        (out_dir / old_f).unlink(missing_ok=True)

    cmd = [
        str(r_exe), str(r_script),
        str(in_csv), str(out_dir),
        str(dims_mode), str(int(n_opt)), str(min_basis),
        'true' if run_dim_test else 'false', str(int(seed)),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, encoding='utf-8', errors='replace', timeout=300)
    if res.returncode != 0:
        raise RuntimeError(f'Racmacs 运行失败：\n{res.stderr or res.stdout}')

    def clean_records(df):
        return df.astype(object).where(pd.notna(df), None).to_dict(orient='records')

    out = {'stdout': res.stdout, 'metrics': {}, 'coords_2d': [], 'coords_3d': [], 'dim_test': [], 'dist_2d': None, 'dist_3d': None}
    met_p = out_dir / 'racmacs_metrics.csv'
    if met_p.exists():
        mdf = pd.read_csv(met_p).astype(object)
        mdf = mdf.where(pd.notna(mdf), None)
        out['metrics'] = dict(zip(mdf['Metric'], mdf['Value']))
    c2_p = out_dir / 'racmacs_coords_2d.csv'
    if c2_p.exists():
        out['coords_2d'] = clean_records(pd.read_csv(c2_p))
    c3_p = out_dir / 'racmacs_coords_3d.csv'
    if c3_p.exists():
        out['coords_3d'] = clean_records(pd.read_csv(c3_p))
    dt_p = out_dir / 'racmacs_dimension_test.csv'
    if dt_p.exists():
        out['dim_test'] = clean_records(pd.read_csv(dt_p))
    d2_p = out_dir / 'antigenic_dist_ag_ag_2d.csv'
    if d2_p.exists():
        d2 = pd.read_csv(d2_p, index_col=0)
        d2_c = d2.astype(object).where(pd.notna(d2), None)
        out['dist_2d'] = {'labels': d2_c.index.tolist(), 'values': d2_c.values.tolist()}
    d3_p = out_dir / 'antigenic_dist_ag_ag_3d.csv'
    if d3_p.exists():
        d3 = pd.read_csv(d3_p, index_col=0)
        d3_c = d3.astype(object).where(pd.notna(d3), None)
        out['dist_3d'] = {'labels': d3_c.index.tolist(), 'values': d3_c.values.tolist()}
    return out


def render_3d_antigenic_image6(
    coords_3d,
    group_map,
    group_colors,
    out_dir,
    elev=22,
    azim=42,
    show_sera=True,
    show_droplines=True,
    show_labels=True,
    point_size=120,
    font_size=9.5,
):
    """Render Image-6-style 3D Antigenic Map (filled spheres, open squares for sera, subtle vertical
    drop-lines to floor grid, crisp 1 AU scale arrow) to BOTH true SVG and 300 DPI PNG."""
    plt.rcParams['font.sans-serif'] = ['Arial', 'Microsoft YaHei', 'SimHei', 'DejaVu Sans']
    plt.rcParams['axes.unicode_minus'] = False
    plt.rcParams['svg.fonttype'] = 'none'

    df = pd.DataFrame(coords_3d)
    ag = df[df['Type'] == 'Antigen'].reset_index(drop=True)
    sr = df[df['Type'] == 'Serum'].reset_index(drop=True)

    fig = plt.figure(figsize=(7.4, 6.8), facecolor='white')
    ax = fig.add_subplot(111, projection='3d')
    ax.set_facecolor('white')
    ax.view_init(elev=float(elev), azim=float(azim))

    # Subtle clean grid panes (matching Image 6!)
    for pane in (ax.xaxis.pane, ax.yaxis.pane, ax.zaxis.pane):
        pane.fill = False
        pane.set_edgecolor('#CBD5E1')
    ax.grid(True, linestyle='-', color='#E2E8F0', linewidth=0.6)

    all_z = df['Z'].values if show_sera else ag['Z'].values
    z_floor = math.floor(float(np.min(all_z))) - 0.8

    default_cols = {
        'Branch I': '#c94c4c', 'Branch II': '#6b52a1', 'Branch 3.1': '#0284c7',
        'Branch 3.2': '#1e3a5f', 'Branch 3.3': '#dc2626', 'Branch 3.4': '#0d9488',
        'Branch 3.5': '#3b82f6', 'Branch 3.6': '#7c3aed', 'Default': '#1f6fa8',
    }
    pal_merged = {**default_cols, **(group_colors or {})}
    fallback = ['#1f6fa8', '#7c3aed', '#0d9488', '#c94c4c', '#d97706', '#0284c7']
    for idx_g, g in enumerate(sorted(set(group_map.values()))):
        if g not in pal_merged:
            pal_merged[g] = fallback[idx_g % len(fallback)]

    # Vertical dotted drop lines to floor (Image 6 signature feature!)
    if show_droplines:
        for _, r in ag.iterrows():
            grp = group_map.get(r['Name'], 'Default')
            col = pal_merged.get(grp, '#2563EB')
            ax.plot([r['X'], r['X']], [r['Y'], r['Y']], [z_floor, r['Z']],
                    color=col, linestyle=':', linewidth=0.9, alpha=0.45, zorder=1)

    # Open squares for sera
    if show_sera and len(sr) > 0:
        for _, r in sr.iterrows():
            grp = group_map.get(r['Name'], 'Default')
            col = pal_merged.get(grp, '#334155')
            ax.scatter([r['X']], [r['Y']], [r['Z']], s=point_size * 1.15, marker='s',
                       facecolors='none', edgecolors=col, linewidths=2.1, depthshade=False, zorder=3)

    # Filled spheres for antigens
    for _, r in ag.iterrows():
        grp = group_map.get(r['Name'], 'Default')
        col = pal_merged.get(grp, '#2563EB')
        ax.scatter([r['X']], [r['Y']], [r['Z']], s=point_size * 1.25, marker='o',
                   facecolors=col, edgecolors='#1E293B', linewidths=1.0, depthshade=False, zorder=5)

    # Clean Image-6-style group cluster callout labels with 2D-projected repulsion (ZERO overlap!)
    if show_labels:
        from mpl_toolkits.mplot3d import proj3d
        fig.canvas.draw()
        uniq_grps = [g for g in dict.fromkeys(group_map.get(n, 'Default') for n in ag['Name']) if g != 'Default']
        cands = []
        if len(uniq_grps) >= 2:
            for g in uniq_grps:
                sub = ag[ag['Name'].map(lambda n: group_map.get(n, 'Default')) == g]
                gx, gy, gz = float(sub['X'].mean()), float(sub['Y'].mean()), float(sub['Z'].mean())
                x2, y2, _ = proj3d.proj_transform(gx, gy, gz, ax.get_proj())
                lbl = f'{g} ({sub.iloc[0]["Name"]})' if (len(sub) == 1 and len(sub.iloc[0]['Name']) <= 12) else g
                cands.append({'x2': float(x2), 'y2': float(y2), 'lbl': lbl, 'col': pal_merged.get(g, '#1E293B')})
        else:
            for _, r in ag.iterrows():
                x2, y2, _ = proj3d.proj_transform(float(r['X']), float(r['Y']), float(r['Z']), ax.get_proj())
                cands.append({'x2': float(x2), 'y2': float(y2), 'lbl': r['Name'], 'col': '#1E293B'})

        # Repel labels in 2D projected space around centroid radially
        mx2 = float(np.mean([c['x2'] for c in cands]))
        my2 = float(np.mean([c['y2'] for c in cands]))
        for c in cands:
            dx, dy = c['x2'] - mx2, c['y2'] - my2
            nrm = math.hypot(dx, dy) + 1e-6
            c['lx'] = c['x2'] + (dx / nrm) * 0.022
            c['ly'] = c['y2'] + (dy / nrm) * 0.022
        for _ in range(90):
            for i in range(len(cands)):
                for j in range(i + 1, len(cands)):
                    dx = cands[i]['lx'] - cands[j]['lx']
                    dy = cands[i]['ly'] - cands[j]['ly']
                    if abs(dx) < 0.036 and abs(dy) < 0.015:
                        sgn = 1.0 if dy >= 0 else -1.0
                        cands[i]['ly'] += sgn * 0.0028
                        cands[j]['ly'] -= sgn * 0.0028
                        if abs(dx) < 0.018:
                            sx = 1.0 if dx >= 0 else -1.0
                            cands[i]['lx'] += sx * 0.0022
                            cands[j]['lx'] -= sx * 0.0022
        for c in cands:
            ax.annotate(
                c['lbl'], xy=(c['x2'], c['y2']), xytext=(c['lx'], c['ly']),
                fontsize=font_size + 0.3, fontweight='bold', color=c['col'],
                ha='center', va='center',
                bbox=dict(boxstyle='round,pad=0.14', facecolor='white', edgecolor='none', alpha=0.82),
                arrowprops=dict(arrowstyle='-', color='#334155', lw=1.0),
                zorder=10,
            )

    # Integer 1-AU ticks without cluttered tick numbers (matching Image 6!)
    for setter, vals in ((ax.set_xticks, df['X'].values), (ax.set_yticks, df['Y'].values)):
        lo, hi = math.floor(vals.min()) - 1, math.ceil(vals.max()) + 1
        setter(np.arange(lo, hi + 1, 1.0))
    z_hi = math.ceil(float(np.max(all_z))) + 1.0
    ax.set_zticks(np.arange(math.floor(z_floor), z_hi + 1, 1.0))
    ax.set_zlim(z_floor, z_hi)
    ax.set_xticklabels([])
    ax.set_yticklabels([])
    ax.set_zticklabels([])

    # Clean bottom-left 1 AU double-arrow scale indicator (matching Image 6!)
    fig.text(0.14, 0.12, '1 AU', fontsize=font_size + 1.2, fontweight='bold', color='#0F172A', ha='center')
    ax2 = fig.add_axes([0.08, 0.08, 0.14, 0.04])
    ax2.axis('off')
    ax2.annotate('', xy=(0.95, 0.5), xytext=(0.05, 0.5),
                 arrowprops=dict(arrowstyle='<->', color='#0F172A', lw=2.0))

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    png_p = out_dir / 'antigenic_3d_map.png'
    svg_p = out_dir / 'antigenic_3d_map.svg'
    fig.savefig(png_p, dpi=300, bbox_inches='tight', facecolor='white')
    fig.savefig(svg_p, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    return {'png_path': str(png_p), 'svg_path': str(svg_p)}
