#!/usr/bin/env python3
"""pymol_custom_worker.py -- Headless PyMOL renderer for CAU Influenza Workbench v1.0.
Produces Image-4-grade upright molecular surface (or cartoon) biological trimer renders with:
  * Custom user-defined antigenic region colors
  * Custom per-residue mutation/highlight colors (every marked site can have its own color!)
  * Adjustable horizontal rotation (rot_y) and tilt (rot_x)
  * Flat unlit Object-ID buffer + pole-of-inaccessibility pixel anchors (zero back-face leakage!)
"""
import json
import sys
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import ndimage


def hex_to_rgb01(h):
    h = str(h).strip().lstrip('#')
    if len(h) != 6:
        return [0.88, 0.11, 0.28]
    return [int(h[i:i+2], 16) / 255.0 for i in (0, 2, 4)]


def res_sel(obj, chain, res_list):
    clean = [str(r).strip() for r in res_list if str(r).strip()]
    if not clean:
        return 'none'
    return f'({obj} and chain {chain} and resi {"+".join(clean)})'


def pole_of_inaccessibility(mask):
    labeled, ncomp = ndimage.label(mask)
    if ncomp == 0:
        return None
    sizes = ndimage.sum(mask, labeled, range(1, ncomp + 1))
    largest = (labeled == (int(np.argmax(sizes)) + 1))
    dist = ndimage.distance_transform_edt(largest)
    iy, ix = np.unravel_index(int(np.argmax(dist)), dist.shape)
    return float(ix), float(iy), int(np.sum(mask)), float(dist[iy, ix])


def main():
    job_path = Path(sys.argv[1])
    job = json.loads(job_path.read_text(encoding='utf-8'))

    import pymol
    pymol.finish_launching(['pymol', '-cq'])
    from pymol import cmd

    cmd.reinitialize()
    cmd.set('max_threads', 4)
    cmd.set('ray_opaque_background', 0 if job.get('transparent_bg', True) else 1)
    cmd.bg_color('white')
    cmd.set('antialias', 2)
    cmd.set('orthoscopic', 1)
    cmd.set('surface_quality', 1)
    cmd.set('ray_shadows', 0)
    cmd.set('ambient', 0.46)
    cmd.set('direct', 0.56)
    cmd.set('reflect', 0.22)
    cmd.set('spec_reflect', 0.14)
    cmd.set('spec_power', 35)
    cmd.set('shininess', 12)
    cmd.set('light_count', 3)
    cmd.set('ambient_occlusion_mode', 1)
    cmd.set('ambient_occlusion_scale', 14.0)
    cmd.set('ambient_occlusion_smooth', 10)
    cmd.set('depth_cue', 0)

    pdb_path = job['pdb']
    trimer_mode = job.get('trimer_mode', True)
    cmd.load(pdb_path, 'raw_ha')
    cmd.remove('not polymer.protein')

    raw_chains = cmd.get_chains('raw_ha')
    # If PDB already contains one or more complete trimers (e.g. 2FK0 has A..R = 3 trimers),
    # extract ONLY the single canonical biological trimer (chains A-F) so it stands upright cleanly!
    if trimer_mode:
        if all(c in raw_chains for c in ('A', 'B', 'C', 'D', 'E', 'F')):
            cmd.create('ha', 'raw_ha and chain A+B+C+D+E+F')
            cmd.delete('raw_ha')
        elif len(raw_chains) <= 2:
            cmd.delete('raw_ha')
            cmd.set('assembly', '1')
            cmd.load(pdb_path, 'raw_ha')
            cmd.remove('not polymer.protein')
            n_states = cmd.count_states('raw_ha')
            if n_states >= 3:
                cmd.split_states('raw_ha', prefix='st_')
                cmd.delete('raw_ha')
                for obj, c1, c2 in [('st_0001', 'A', 'B'), ('st_0002', 'C', 'D'), ('st_0003', 'E', 'F')]:
                    chs = cmd.get_chains(obj)
                    if len(chs) >= 2:
                        cmd.alter(f'{obj} and chain {chs[0]}', f'chain="{c1}"')
                        cmd.alter(f'{obj} and chain {chs[1]}', f'chain="{c2}"')
                    elif len(chs) == 1:
                        cmd.alter(obj, f'chain="{c1}"')
                cmd.create('ha', 'st_0001 or st_0002 or st_0003')
                cmd.delete('st_*')
            else:
                cmd.set_name('raw_ha', 'ha')
        else:
            keep = raw_chains[:6]
            cmd.create('ha', f'raw_ha and chain {"+".join(keep)}')
            cmd.delete('raw_ha')
    else:
        keep = raw_chains[:2] if len(raw_chains) >= 2 else raw_chains[:1]
        cmd.create('ha', f'raw_ha and chain {"+".join(keep)}')
        cmd.delete('raw_ha')

    cmd.sort('ha')
    chains = cmd.get_chains('ha')
    ha1_chains = [c for c in ['A', 'C', 'E'] if c in chains] or [chains[0]]
    ha2_chains = [c for c in ['B', 'D', 'F'] if c in chains]
    primary_chain = job.get('primary_chain') or ha1_chains[0]
    if primary_chain not in chains:
        primary_chain = ha1_chains[0]

    # Align upright (+Y = HA1 head, -Y = stalk) using exact head-to-stalk vector when HA2 present
    all_ca = np.array(cmd.get_coords('ha and name CA', 1), dtype=float)
    center = all_ca.mean(axis=0)
    cmd.translate((-center).tolist(), 'ha', camera=0)

    c1_coords = np.array(cmd.get_coords(f'ha and chain {"+".join(ha1_chains)} and name CA', 1), dtype=float)
    prim_coords = np.array(cmd.get_coords(f'ha and chain {primary_chain} and name CA', 1), dtype=float)
    if ha2_chains:
        c2_coords = np.array(cmd.get_coords(f'ha and chain {"+".join(ha2_chains)} and name CA', 1), dtype=float)
        axis = c1_coords.mean(axis=0) - c2_coords.mean(axis=0)
        axis /= np.linalg.norm(axis)
    else:
        all_ca = np.array(cmd.get_coords('ha and name CA', 1), dtype=float)
        _, _, vt = np.linalg.svd(all_ca, full_matrices=False)
        axis = vt[0] / np.linalg.norm(vt[0])
        mid_coords = prim_coords[len(prim_coords)//3 : 2*len(prim_coords)//3]
        if len(mid_coords) > 0 and np.dot(mid_coords.mean(axis=0), axis) < 0:
            axis = -axis

    # Compute rotation matrix putting `axis` -> +Y and primary chain toward +Z
    y_axis = axis
    p_vec = prim_coords.mean(axis=0)
    z_raw = p_vec - np.dot(p_vec, y_axis) * y_axis
    if np.linalg.norm(z_raw) < 1e-4:
        z_raw = np.array([0.0, 0.0, 1.0]) - np.dot([0.0, 0.0, 1.0], y_axis) * y_axis
    z_axis = z_raw / np.linalg.norm(z_raw)
    x_axis = np.cross(y_axis, z_axis)
    x_axis /= np.linalg.norm(x_axis)
    z_axis = np.cross(x_axis, y_axis)

    rot_y = float(job.get('rot_y', 16.0))
    rot_x = float(job.get('rot_x', 0.0))
    th_y = np.deg2rad(rot_y)
    Ry = np.array([[np.cos(th_y), 0, np.sin(th_y)], [0, 1, 0], [-np.sin(th_y), 0, np.cos(th_y)]])
    th_x = np.deg2rad(rot_x)
    Rx = np.array([[1, 0, 0], [0, np.cos(th_x), -np.sin(th_x)], [0, np.sin(th_x), np.cos(th_x)]])
    R = Rx @ Ry @ np.vstack([x_axis, y_axis, z_axis])
    M = [
        R[0, 0], R[0, 1], R[0, 2], 0.0,
        R[1, 0], R[1, 1], R[1, 2], 0.0,
        R[2, 0], R[2, 1], R[2, 2], 0.0,
        0.0,     0.0,     0.0,     1.0,
    ]
    cmd.transform_selection('ha', M, homogenous=1)

    # Representation
    rep = job.get('representation', 'surface')
    cmd.hide('everything', 'ha')
    if rep == 'cartoon':
        cmd.show('cartoon', 'ha')
        cmd.set('cartoon_fancy_helices', 1)
    else:
        cmd.show('surface', 'ha')

    # Base colors
    cmd.set_color('ha1_base', hex_to_rgb01(job.get('base_color', '#ECEFF4')))
    cmd.set_color('ha2_base', hex_to_rgb01(job.get('stalk_color', '#D6DCE5')))
    cmd.color('ha1_base', 'ha')
    if ha2_chains:
        cmd.color('ha2_base', f'ha and chain {"+".join(ha2_chains)}')

    # Paint custom antigenic regions across all HA1 chains (or primary chain)
    color_all_chains = job.get('color_all_chains', True)
    paint_chains = ha1_chains if color_all_chains else [primary_chain]

    for idx, reg in enumerate(job.get('regions', [])):
        cname = f'reg_col_{idx}'
        cmd.set_color(cname, hex_to_rgb01(reg.get('color', '#B9EA5B')))
        res_ids = reg.get('pdb_resids', [])
        if res_ids:
            for ch in paint_chains:
                cmd.color(cname, res_sel('ha', ch, res_ids))

    # Paint custom residue markers (each marker can have its own custom color!)
    markers = job.get('markers', [])
    for idx, mk in enumerate(markers):
        cname = f'mk_col_{idx}'
        cmd.set_color(cname, hex_to_rgb01(mk.get('color', '#E11D48')))
        rid = str(mk.get('pdb_resid', '')).strip()
        if rid:
            for ch in paint_chains:
                cmd.color(cname, res_sel('ha', ch, [rid]))

    W = int(job.get('width', 860))
    H = int(job.get('height', 1140))
    cmd.viewport(W, H)
    cmd.reset()
    cmd.zoom('ha', buffer=5.5, complete=1)

    out_dir = Path(job['out_dir'])
    out_dir.mkdir(parents=True, exist_ok=True)
    surface_png = out_dir / 'surface_raw.png'
    cmd.png(str(surface_png), width=W, height=H, dpi=300, ray=1)

    # Pass 2: Flat unlit Object-ID buffer to detect EXACT front-facing visible pixel centroids!
    anchors = {}
    if markers:
        cmd.set('ray_opaque_background', 1)
        cmd.bg_color('black')
        cmd.set('antialias', 0)
        cmd.set('ambient', 1.0)
        cmd.set('direct', 0.0)
        cmd.set('reflect', 0.0)
        cmd.set('spec_reflect', 0.0)
        cmd.set('ambient_occlusion_mode', 0)
        cmd.set('ray_shadows', 0)
        cmd.set('light_count', 0)

        cmd.set_color('id_bg', [0.02, 0.02, 0.02])
        cmd.color('id_bg', 'ha')
        code_map = {}
        k_idx = 0
        for mk in markers:
            rid = str(mk.get('pdb_resid', '')).strip()
            if not rid:
                continue
            for ch in paint_chains:
                k_idx += 1
                # Distinct RGB encoding per (marker, chain)
                r_b = 35 + ((k_idx * 53) % 205)
                g_b = 35 + ((k_idx * 97) % 205)
                b_b = 35 + ((k_idx * 151) % 205)
                cname = f'id_{k_idx}'
                cmd.set_color(cname, [r_b / 255.0, g_b / 255.0, b_b / 255.0])
                cmd.color(cname, res_sel('ha', ch, [rid]))
                code_map[(rid, ch)] = (r_b, g_b, b_b)

        id_png = out_dir / '_id_buf.png'
        cmd.png(str(id_png), width=W, height=H, dpi=72, ray=1)
        arr = np.asarray(Image.open(id_png).convert('RGB'), dtype=np.int16)

        for mk in markers:
            rid = str(mk.get('pdb_resid', '')).strip()
            if not rid:
                continue
            cands = []
            for ch in paint_chains:
                r_b, g_b, b_b = code_map[(rid, ch)]
                mask = (np.abs(arr[:, :, 0] - r_b) <= 6) & (np.abs(arr[:, :, 1] - g_b) <= 6) & (np.abs(arr[:, :, 2] - b_b) <= 6)
                poi = pole_of_inaccessibility(mask)
                if poi is not None:
                    cx, cy, area, radius = poi
                    # Slight preference for primary chain & well-centered visible patches
                    score = area * (1.25 if ch == primary_chain else 1.0)
                    cands.append((score, {'u': round(cx, 1), 'v': round(cy, 1), 'area': area, 'radius': round(radius, 1), 'chain': ch}))
            if cands:
                cands.sort(key=lambda x: x[0], reverse=True)
                anchors[rid] = cands[0][1]
        id_png.unlink(missing_ok=True)

    meta = {
        'width': W,
        'height': H,
        'chains': chains,
        'ha1_chains': ha1_chains,
        'primary_chain': primary_chain,
        'anchors': anchors,
    }
    (out_dir / 'render_meta.json').write_text(json.dumps(meta, indent=2), encoding='utf-8')
    cmd.quit()


if __name__ == '__main__':
    main()
