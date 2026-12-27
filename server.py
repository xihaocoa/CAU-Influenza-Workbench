#!/usr/bin/env python3
"""server.py -- Local Flask backend for CAU Influenza Research Laboratory Interactive Workbench v1.0.
Max Planck / MAFFT clean minimalist UI backed by local Python + R (ggtree / Racmacs) + MAFFT/IQ-TREE + PyMOL.
"""
import importlib
import importlib.util
import io
import json
import math
import os
import shutil
import subprocess
import sys
import threading
import time
import zipfile
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path


def _disable_win_quickedit():
    """Prevent accidental clicks in Windows CMD console from freezing the Flask server."""
    if os.name != 'nt':
        return
    try:
        import ctypes
        k32 = ctypes.windll.kernel32
        h = k32.GetStdHandle(-10)  # STD_INPUT_HANDLE
        mode = ctypes.c_uint32()
        if k32.GetConsoleMode(h, ctypes.byref(mode)):
            k32.SetConsoleMode(h, (mode.value & ~0x0040) | 0x0080)
    except Exception:
        pass


# Disable Windows CMD QuickEdit IMMEDIATELY before any slow import or print
_disable_win_quickedit()
if __name__ == '__main__':
    print('[1/2] Initializing CAU Influenza Workbench web server...', flush=True)

from flask import Flask, Response, request, send_file, send_from_directory


class _LazyModule:
    """Thread-safe lazy module proxy so Flask binds & opens browser in ~1.5s
    instead of blocking 15-40s on pandas/scipy/treetime/matplotlib imports."""
    def __init__(self, mod_name):
        self._mod_name = mod_name
        self._mod = None
        self._lock = threading.Lock()

    def _load(self):
        if self._mod is None:
            with self._lock:
                if self._mod is None:
                    self._mod = importlib.import_module(self._mod_name)
        return self._mod

    def __getattr__(self, item):
        return getattr(self._load(), item)


def _sanitize_json_obj(obj):
    """Recursively convert NaN/Inf and numpy scalars to strict RFC-8259 JSON-safe values."""
    if obj is None or isinstance(obj, (bool, str)):
        return obj
    if isinstance(obj, int):
        return obj
    if isinstance(obj, float):
        return None if (math.isnan(obj) or math.isinf(obj)) else obj
    mod = type(obj).__module__
    if mod == 'numpy' or mod.startswith('numpy.'):
        if hasattr(obj, 'tolist') and getattr(obj, 'ndim', 0) > 0:
            return [_sanitize_json_obj(v) for v in obj.tolist()]
        if hasattr(obj, 'item'):
            return _sanitize_json_obj(obj.item())
    if isinstance(obj, dict):
        return {str(k): _sanitize_json_obj(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize_json_obj(v) for v in obj]
    return str(obj)


def jsonify(payload):
    clean = _sanitize_json_obj(payload)
    txt = json.dumps(clean, ensure_ascii=False, allow_nan=False)
    return Response(txt, mimetype='application/json; charset=utf-8')


ROOT = Path(__file__).resolve().parent
BACKEND_DIR = ROOT / 'backend'
WEB_DIR = ROOT / 'web'
CONFIG_PATH = ROOT / 'config' / 'pipeline_config.json'
sys.path.insert(0, str(BACKEND_DIR))

pd = _LazyModule('pandas')
phylo_engine = _LazyModule('phylo_engine')
variation_engine = _LazyModule('variation_engine')
structure_engine = _LazyModule('structure_engine')
antigenic_engine = _LazyModule('antigenic_engine')
beast_engine = _LazyModule('beast_engine')
selection_engine = _LazyModule('selection_engine')

_ENV_CACHE = {'data': None, 'ts': 0.0}

app = Flask(__name__, static_folder=str(WEB_DIR), static_url_path='/static')
app.config['MAX_CONTENT_LENGTH'] = 128 * 1024 * 1024  # 128 MB max upload

# In-memory session state (local single-user / lab workbench)
STATE = {
    'work_dir': str((ROOT / 'results' / f"session_{datetime.now().strftime('%Y%m%d')}").resolve()),
    'phylo_newick': None,
    'phylo_lineage_map': {},
    'phylo_date_map': {},
    'phylo_clock_opts': {'clock_model': 'lsd_strict', 'fixed_rate': None, 'seq_len': 1700, 'relax_slack': 1.0, 'relax_coupling': 0.5, 'clock_filter_iqd': None, 'auto_reroot': False},
    'phylo_tree_data': None,
    'variation_result': None,
    'variation_fasta': '',
    'structure_pdb_path': None,
    'structure_parsed': None,
    'antigenic_parsed': None,
    'antigenic_racmacs': None,
    'beast_mcc_raw': None,
    'beast_tree_data': None,
    'beast_log_raw': None,
    'beast_log_data': None,
    'selection_fasta': '',
    'selection_source': '',
    'selection_result': None,
    'selection_hyphy_result': None,
}

HYPHY_JOBS = {}
HYPHY_LOCK = threading.Lock()


def load_cfg():
    if CONFIG_PATH.exists():
        return json.loads(CONFIG_PATH.read_text(encoding='utf-8'))
    return {
        'pipeline_version': '1.0.0',
        'tools': {'python': sys.executable, 'rscript': '', 'use_wsl_for_pymol': True, 'wsl_distro': 'Ubuntu-22.04'},
        'reference': {
            'epitopes_json': 'data/reference/epitopes.json',
            'pdb_file': 'data/reference/2FK0.pdb',
            'reference_strains_fasta': 'data/demo/demo_ref_strains.fasta',
            'backbone_fasta': 'data/demo/demo_H5_HA_48strains.fasta',
            'lineage_tsv': 'data/demo/demo_lineage_48strains.tsv',
            'backbone_tree': 'data/demo/demo_H5_HA_48strains.treefile',
        },
        'default_inputs': {
            'query_fasta': 'data/demo/demo_query_10strains.fasta',
            'hi_clean_csv': 'data/demo/demo_HI_14x8.csv',
            'hi_metadata_tsv': 'data/demo/demo_HI_metadata.tsv',
        },
        'output': {'root_dir': 'results'},
    }


def save_cfg(cfg):
    CONFIG_PATH.parent.mkdir(parents=True, exist_ok=True)
    CONFIG_PATH.write_text(json.dumps(cfg, indent=2, ensure_ascii=False), encoding='utf-8')


def resolve_ref(rel):
    p = Path(rel)
    return p if p.is_absolute() else (ROOT / p)


def find_exe(preferred, fallbacks):
    if preferred and Path(preferred).exists():
        return str(preferred)
    for fb in fallbacks:
        if fb and Path(fb).exists():
            return str(fb)
        hit = shutil.which(fb) if fb else None
        if hit:
            return hit
    return None


def get_work_dir():
    wd = Path(STATE['work_dir'])
    wd.mkdir(parents=True, exist_ok=True)
    return wd


def probe_env(force_refresh=False):
    now = time.time()
    if (not force_refresh) and _ENV_CACHE['data'] is not None and (now - _ENV_CACHE['ts'] < 120):
        cached = dict(_ENV_CACHE['data'])
        cached['work_dir'] = str(get_work_dir())
        return cached

    cfg = load_cfg()
    py_exe = find_exe(cfg['tools'].get('python'), [sys.executable, 'python3', 'python'])
    r_exe = find_exe(cfg['tools'].get('rscript'), ['Rscript', r'C:\Program Files\R\R-4.4.3\bin\Rscript.exe'])

    # Use find_spec() instead of importing heavy libs during /api/env!
    req_py = ['flask', 'numpy', 'scipy', 'pandas', 'matplotlib', 'Bio', 'openpyxl', 'PIL', 'treetime']
    py_pkgs = {pkg: (importlib.util.find_spec(pkg) is not None) for pkg in req_py}

    distro = cfg['tools'].get('wsl_distro', 'Ubuntu-22.04')
    tools_list = ['mafft', 'muscle', 'clustalo', 'fasttree', 'iqtree2', 'mb', 'hyphy', 'pymol', 'java']

    def _probe_r():
        r_pkgs = {}
        if not r_exe:
            return r_pkgs
        rcmd = [
            r_exe, '-e',
            'pkgs <- c("Racmacs","ape","ggtree","ggplot2","dplyr","svglite"); '
            'cat(paste(pkgs, sapply(pkgs, requireNamespace, quietly=TRUE), sep="=", collapse=","))'
        ]
        try:
            res = subprocess.run(rcmd, capture_output=True, text=True, encoding='utf-8', errors='replace', timeout=10)
            for item in (res.stdout or '').strip().split(','):
                if '=' in item:
                    k, v = item.split('=', 1)
                    r_pkgs[k.strip()] = (v.strip().upper() == 'TRUE')
        except Exception:
            pass
        return r_pkgs

    def _probe_cli():
        cli = {}
        wsl_needed = []
        for tool in tools_list:
            nat = shutil.which(tool) or (shutil.which('FastTree') if tool == 'fasttree' else (shutil.which('HYPHYMP') if tool == 'hyphy' else None))
            if nat:
                cli[tool] = f'Native ({nat})'
            else:
                cli[tool] = ''
                wsl_needed.append(tool)

        # Batch ALL missing tools into ONE single fast WSL invocation via binary-LF stdin (zero quoting bugs!)
        if wsl_needed and os.name == 'nt' and shutil.which('wsl'):
            cmds = ['export PATH="$HOME/miniconda3/bin:$HOME/anaconda3/bin:/usr/local/bin:/usr/bin:$PATH"']
            for t in wsl_needed:
                if t == 'pymol':
                    cmds.append('echo "pymol=$(command -v pymol || python3 -c \'import pymol; print("python3:pymol")\' 2>/dev/null || true)"')
                elif t == 'fasttree':
                    cmds.append('echo "fasttree=$(command -v fasttree || command -v FastTree || true)"')
                elif t == 'hyphy':
                    cmds.append('echo "hyphy=$(command -v hyphy || command -v HYPHYMP || true)"')
                else:
                    cmds.append(f'echo "{t}=$(command -v {t} || true)"')
            script = '\n'.join(cmds) + '\n'
            try:
                w = subprocess.run(
                    ['wsl', '-d', distro, '--', 'bash', '-s'],
                    input=script.encode('utf-8'), capture_output=True, timeout=10
                )
                for ln in w.stdout.decode('utf-8', errors='replace').splitlines():
                    if '=' in ln:
                        k, v = ln.split('=', 1)
                        k, v = k.strip(), v.strip()
                        if k in cli and v:
                            cli[k] = f'WSL ({v})'
            except Exception:
                pass
        return cli

    with ThreadPoolExecutor(max_workers=2) as pool:
        f_r = pool.submit(_probe_r)
        f_cli = pool.submit(_probe_cli)
        r_pkgs = f_r.result()
        cli = f_cli.result()

    out = {
        'python': py_exe or '',
        'rscript': r_exe or '',
        'py_pkgs': py_pkgs,
        'r_pkgs': r_pkgs,
        'cli_tools': cli,
        'config': cfg,
        'work_dir': str(get_work_dir()),
        'logos': {
            'cau': '/static/assets/logos/' + (
                next((p.name for p in (WEB_DIR / 'assets/logos').glob('cau_custom.*')), 'cau_crest.svg')
            ),
            'lab': '/static/assets/logos/' + (
                next((p.name for p in (WEB_DIR / 'assets/logos').glob('lab_custom.*')), 'lab_logo.svg')
            ),
        },
    }
    _ENV_CACHE['data'] = out
    _ENV_CACHE['ts'] = time.time()
    return out


# ==============================================================================
# Core Pages & Static Assets
# ==============================================================================
@app.route('/')
def index():
    return send_from_directory(str(WEB_DIR), 'index.html')


@app.route('/api/artifact')
def serve_artifact():
    p_str = request.args.get('path', '')
    if not p_str:
        return jsonify({'error': 'missing path'}), 400
    fp = Path(p_str).resolve()
    allowed_roots = [ROOT.resolve(), get_work_dir().resolve()]
    if not any(str(fp).startswith(str(ar)) for ar in allowed_roots) or not fp.exists():
        return jsonify({'error': 'file not accessible'}), 404
    as_dl = request.args.get('download', '0') == '1'
    return send_file(str(fp), as_attachment=as_dl, download_name=fp.name)


# ==============================================================================
# Environment, Workspace & Logo Management
# ==============================================================================
@app.route('/api/env', methods=['GET'])
def api_env():
    force = request.args.get('refresh', '0') == '1'
    return jsonify(probe_env(force_refresh=force))


@app.route('/api/env/config', methods=['POST'])
def api_env_config():
    data = request.get_json(force=True)
    cfg = load_cfg()
    for k in ('python', 'rscript', 'wsl_distro', 'use_wsl_for_pymol'):
        if k in data:
            cfg['tools'][k] = data[k]
    save_cfg(cfg)
    return jsonify(probe_env(force_refresh=True))


@app.route('/api/env/install', methods=['POST'])
def api_env_install():
    data = request.get_json(force=True)
    target = data.get('target', 'python')
    cfg = load_cfg()
    if target == 'python':
        py = find_exe(cfg['tools'].get('python'), [sys.executable])
        cmd = [py, '-m', 'pip', 'install', '-r', str(ROOT / 'requirements.txt')]
    elif target == 'r':
        r_exe = find_exe(cfg['tools'].get('rscript'), ['Rscript'])
        if not r_exe:
            return jsonify({'ok': False, 'log': '未检测到 Rscript，请先安装 R 并配置路径。'}), 400
        cmd = [r_exe, str(ROOT / 'install_R_packages.R')]
    else:
        return jsonify({'ok': False, 'log': 'unknown target'}), 400

    res = subprocess.run(cmd, capture_output=True, text=True, encoding='utf-8', errors='replace', timeout=600)
    return jsonify({'ok': res.returncode == 0, 'returncode': res.returncode, 'log': (res.stdout + '\n' + res.stderr).strip()})


@app.route('/api/workspace', methods=['POST'])
def api_workspace():
    data = request.get_json(force=True)
    action = data.get('action', 'set')
    if action == 'pick':
        helper = (
            "import tkinter as tk; from tkinter import filedialog; "
            "r = tk.Tk(); r.withdraw(); r.attributes('-topmost', True); "
            f"p = filedialog.askdirectory(initialdir={repr(STATE['work_dir'])}, title='选择工作文件夹'); "
            "r.destroy(); print(p or '')"
        )
        try:
            res = subprocess.run([sys.executable, '-c', helper], capture_output=True, text=True, encoding='utf-8', errors='replace', timeout=120)
            chosen = (res.stdout or '').strip()
            if chosen:
                STATE['work_dir'] = str(Path(chosen).resolve())
        except Exception as exc:
            return jsonify({'ok': False, 'error': str(exc), 'work_dir': STATE['work_dir']})
    elif action == 'set' and data.get('path'):
        p = Path(data['path']).expanduser()
        p.mkdir(parents=True, exist_ok=True)
        STATE['work_dir'] = str(p.resolve())
    return jsonify({'ok': True, 'work_dir': str(get_work_dir())})


@app.route('/api/workspace/files', methods=['GET'])
def api_workspace_files():
    wd = get_work_dir()
    files = []
    for p in sorted(wd.rglob('*')):
        if p.is_file() and '__pycache__' not in p.parts:
            files.append({
                'rel': p.relative_to(wd).as_posix(),
                'name': p.name,
                'path': str(p),
                'ext': p.suffix.lower(),
                'size_kb': round(p.stat().st_size / 1024.0, 1),
            })
    return jsonify({'work_dir': str(wd), 'files': files})


@app.route('/api/workspace/zip', methods=['GET'])
def api_workspace_zip():
    wd = get_work_dir()
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, 'w', compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for p in sorted(wd.rglob('*')):
            if p.is_file() and '__pycache__' not in p.parts:
                zf.write(p, (wd.name / p.relative_to(wd)).as_posix())
    buf.seek(0)
    return send_file(buf, mimetype='application/zip', as_attachment=True, download_name=f'{wd.name}_results.zip')


@app.route('/api/logos/upload', methods=['POST'])
def api_logos_upload():
    slot = request.form.get('slot', 'cau')
    if slot not in ('cau', 'lab') or 'file' not in request.files:
        return jsonify({'error': 'invalid logo upload'}), 400
    f = request.files['file']
    ext = Path(f.filename).suffix.lower()
    if ext not in ('.png', '.svg', '.jpg', '.jpeg', '.webp'):
        return jsonify({'error': '仅支持 PNG / SVG / JPG 格式校徽或实验室标志'}), 400
    logo_dir = WEB_DIR / 'assets/logos'
    for old in logo_dir.glob(f'{slot}_custom.*'):
        old.unlink(missing_ok=True)
    dst = logo_dir / f'{slot}_custom{ext}'
    f.save(str(dst))
    return jsonify({'ok': True, 'url': f'/static/assets/logos/{dst.name}?t={int(time.time())}'})


# ==============================================================================
# MODULE 1: Phylogeny, Divergence Time, Node Support & Built-in R Workspace
# ==============================================================================
@app.route('/api/phylo/load', methods=['POST'])
def api_phylo_load():
    try:
        cfg = load_cfg()
        lineage_map = {}
        date_map = {}
        mode = 'keep'
        outgroup = []
        ladderize = 'up'

        if request.content_type and 'multipart/form-data' in request.content_type:
            mode = request.form.get('root_mode', 'keep')
            ladderize = request.form.get('ladderize', 'up')
            if 'tree_file' in request.files and request.files['tree_file'].filename:
                raw_text = request.files['tree_file'].read().decode('utf-8-sig', errors='replace')
                source_name = request.files['tree_file'].filename
            else:
                return jsonify({'error': '请上传 Newick (.nwk/.treefile) 或 NEXUS (.nex) 树文件'}), 400
            if 'meta_file' in request.files and request.files['meta_file'].filename:
                mtxt = request.files['meta_file'].read().decode('utf-8-sig', errors='replace')
                sep = '\t' if '\t' in mtxt.splitlines()[0] else ','
                mdf = pd.read_csv(io.StringIO(mtxt), sep=sep)
                tcol = mdf.columns[0]
                lcol = next((c for c in mdf.columns if c.lower() in ('lineage', 'branch', 'clade', 'group')), None)
                dcol = next((c for c in mdf.columns if c.lower() in ('date', 'year', 'time', 'decimal_year')), None)
                for _, r in mdf.iterrows():
                    tn = str(r[tcol]).strip()
                    if lcol and pd.notna(r[lcol]):
                        lineage_map[tn] = str(r[lcol]).strip()
                    if dcol and pd.notna(r[dcol]):
                        val = phylo_engine.parse_decimal_year(str(r[dcol]))
                        if val is not None:
                            date_map[tn] = val
        else:
            body = request.get_json(force=True)
            if body.get('use_example'):
                tf = resolve_ref(cfg['reference']['backbone_tree'])
                raw_text = tf.read_text(encoding='utf-8')
                source_name = tf.name
                lf = resolve_ref(cfg['reference']['lineage_tsv'])
                if lf.exists():
                    ldf = pd.read_csv(lf, sep='\t')
                    for _, r in ldf.iterrows():
                        tip = str(r['tip']).strip()
                        if pd.notna(r.get('lineage')):
                            lineage_map[tip] = str(r['lineage']).strip()
                        if pd.notna(r.get('year')):
                            try:
                                date_map[tip] = float(r['year']) + 0.5
                            except Exception:
                                pass
                mode = body.get('root_mode', 'outgroup')
                outgroup = ['Sim_Vac1_Ref_2020-03']
            else:
                raw_text = body.get('tree_text', '')
                source_name = 'pasted_tree.nwk'
                mode = body.get('root_mode', 'keep')
                ladderize = body.get('ladderize', 'up')

        tree, fmt = phylo_engine.read_tree_text(raw_text)
        tree = phylo_engine.apply_rooting(tree, mode=mode, target_names=outgroup, date_map=date_map)
        ck_opts = STATE.get('phylo_clock_opts') or {}
        # Use fast tip-constrained LSD on initial load so trees open instantaneously and never overshoot dates
        init_model = ck_opts.get('clock_model', 'lsd_strict')
        if init_model.startswith('treetime'):
            init_model = 'lsd_strict'
        data = phylo_engine.serialize_tree_with_ages(
            tree, lineage_map=lineage_map, date_map=date_map, ladderize=ladderize,
            clock_model=init_model,
            fixed_rate=ck_opts.get('fixed_rate'),
            seq_len=ck_opts.get('seq_len', 1700),
        )
        STATE['phylo_newick'] = data['newick']
        STATE['phylo_lineage_map'] = lineage_map
        STATE['phylo_date_map'] = date_map
        STATE['phylo_tree_data'] = data
        data['source_name'] = source_name
        data['format'] = fmt
        return jsonify(data)
    except Exception as exc:
        return jsonify({'error': str(exc)}), 400


@app.route('/api/phylo/build', methods=['POST'])
def api_phylo_build():
    try:
        cfg = load_cfg()
        out_dir = get_work_dir() / '01_phylogeny'
        out_dir.mkdir(parents=True, exist_ok=True)

        if 'fasta_file' in request.files and request.files['fasta_file'].filename:
            in_fa = out_dir / request.files['fasta_file'].filename
            request.files['fasta_file'].save(str(in_fa))
        elif request.form.get('use_example', 'false').lower() == 'true':
            # Build small quick demo FASTA (14 reference + query H5 sequences)
            ref_fa = resolve_ref(cfg['reference']['reference_strains_fasta']).read_text(encoding='utf-8')
            qry_fa = resolve_ref(cfg['default_inputs']['query_fasta']).read_text(encoding='utf-8')
            in_fa = out_dir / 'demo_14strains_HA.fasta'
            in_fa.write_text(ref_fa.strip() + '\n' + qry_fa.strip() + '\n', encoding='utf-8')
        else:
            return jsonify({'error': '请上传 FASTA 序列文件或勾选使用示例序列'}), 400

        aligner = request.form.get('aligner', 'mafft_auto')
        engine = request.form.get('engine', 'fasttree')
        model = request.form.get('model', 'GTR+I+G4')
        bootstrap = int(request.form.get('bootstrap', '1000'))
        fast_mode = request.form.get('fast_mode', 'true').lower() == 'true'
        mb_ngen = int(request.form.get('mb_ngen', '200000'))
        mb_samplefreq = int(request.form.get('mb_samplefreq', '200'))
        mb_nchains = int(request.form.get('mb_nchains', '4'))
        mb_nruns = int(request.form.get('mb_nruns', '2'))
        mb_burnin = float(request.form.get('mb_burnin', '0.25'))

        if request.form.get('export_mb_only', 'false').lower() == 'true':
            # Align first if needed, then export ready-to-run MrBayes .nex without running mb!
            aln_p = out_dir / 'aligned_for_mrbayes.fasta'
            if aligner == 'none':
                shutil.copy2(in_fa, aln_p)
            else:
                # Run aligner via quick NJ path or direct MAFFT
                phylo_engine.build_tree_from_fasta(
                    in_fa, out_dir, aligner=aligner, engine='nj',
                    wsl_distro=cfg['tools'].get('wsl_distro', 'Ubuntu-22.04'),
                )
                shutil.copy2(out_dir / 'aligned.fasta', aln_p)
            mb_nex, _ = phylo_engine.generate_mrbayes_nexus(
                aln_p, out_dir / 'mrbayes_job.nex', model=model, ngen=mb_ngen,
                samplefreq=mb_samplefreq, nchains=mb_nchains, nruns=mb_nruns, burninfrac=mb_burnin,
            )
            return jsonify({'exported_only': True, 'nexus_path': str(mb_nex),
                            'nexus_url': f"/api/artifact?path={mb_nex}&download=1"})

        tree_path, log, extra = phylo_engine.build_tree_from_fasta(
            in_fa, out_dir, aligner=aligner, engine=engine, model=model, bootstrap=bootstrap,
            fast_mode=fast_mode, mb_ngen=mb_ngen, mb_samplefreq=mb_samplefreq,
            mb_nchains=mb_nchains, mb_nruns=mb_nruns, mb_burnin=mb_burnin,
            wsl_distro=cfg['tools'].get('wsl_distro', 'Ubuntu-22.04'),
        )
        tree, fmt = phylo_engine.read_tree_text(tree_path.read_text(encoding='utf-8'))
        tree = phylo_engine.apply_rooting(tree, mode='midpoint')
        data = phylo_engine.serialize_tree_with_ages(tree, ladderize='up')
        STATE['phylo_newick'] = data['newick']
        STATE['phylo_lineage_map'] = {}
        STATE['phylo_date_map'] = {}
        STATE['phylo_tree_data'] = data
        data['source_name'] = f"{in_fa.stem} [{aligner} → {engine.upper()}]"
        data['build_log'] = log[-2500:]
        data['extra_files'] = extra
        return jsonify(data)
    except Exception as exc:
        return jsonify({'error': str(exc)}), 400


@app.route('/api/phylo/root', methods=['POST'])
def api_phylo_root():
    try:
        if not STATE['phylo_newick']:
            return jsonify({'error': '请先载入或构建系统发育树'}), 400
        body = request.get_json(force=True)
        mode = body.get('mode', 'midpoint')
        targets = body.get('targets', [])
        ladderize = body.get('ladderize', 'up')
        tree, _ = phylo_engine.read_tree_text(STATE['phylo_newick'])
        tree = phylo_engine.apply_rooting(tree, mode=mode, target_names=targets, date_map=STATE['phylo_date_map'])
        ck_opts = STATE.get('phylo_clock_opts') or {}
        data = phylo_engine.serialize_tree_with_ages(
            tree, lineage_map=STATE['phylo_lineage_map'], date_map=STATE['phylo_date_map'], ladderize=ladderize,
            clock_model=ck_opts.get('clock_model', 'lsd_strict'),
            fixed_rate=ck_opts.get('fixed_rate'),
            seq_len=ck_opts.get('seq_len', 1700),
            relax_slack=ck_opts.get('relax_slack', 1.0),
            relax_coupling=ck_opts.get('relax_coupling', 0.5),
            clock_filter_iqd=ck_opts.get('clock_filter_iqd'),
        )
        STATE['phylo_newick'] = data['newick']
        STATE['phylo_tree_data'] = data
        return jsonify(data)
    except Exception as exc:
        return jsonify({'error': str(exc)}), 400


@app.route('/api/phylo/clock', methods=['POST'])
def api_phylo_clock():
    """Re-estimate divergence times on the loaded tree using user-selected molecular clock model
    (LSD Strict, Penalized-Likelihood Relaxed Clock, TreeTime Strict, TreeTime Relaxed, or RTT),
    optional custom substitution rate, and optional uploaded tip-date CSV/TSV table."""
    try:
        if not STATE['phylo_newick']:
            return jsonify({'error': '请先载入或构建系统发育树'}), 400

        date_map = dict(STATE.get('phylo_date_map') or {})
        if request.content_type and 'multipart/form-data' in request.content_type:
            clock_model = request.form.get('clock_model', 'lsd_strict')
            fr_raw = request.form.get('fixed_rate', '').strip()
            fixed_rate = float(fr_raw) if fr_raw else None
            seq_len = int(float(request.form.get('seq_len', '1700') or 1700))
            relax_slack = float(request.form.get('relax_slack', '1.0') or 1.0)
            relax_coupling = float(request.form.get('relax_coupling', '0.5') or 0.5)
            iqd_raw = request.form.get('clock_filter_iqd', '').strip()
            clock_filter_iqd = float(iqd_raw) if iqd_raw else None
            auto_reroot = request.form.get('auto_reroot', 'false').lower() == 'true'
            ladderize = request.form.get('ladderize', 'up')
            if 'dates_file' in request.files and request.files['dates_file'].filename:
                dtxt = request.files['dates_file'].read().decode('utf-8-sig', errors='replace')
                sep = '\t' if ('\t' in dtxt.splitlines()[0]) else ','
                ddf = pd.read_csv(io.StringIO(dtxt), sep=sep)
                if ddf.shape[1] >= 2:
                    tcol = ddf.columns[0]
                    dcol = next((c for c in ddf.columns[1:] if c.lower() in ('date', 'year', 'time', 'decimal_year', 'sampling_date')), ddf.columns[1])
                    date_map = {}
                    for _, r in ddf.iterrows():
                        tn = str(r[tcol]).strip()
                        if pd.notna(r[dcol]):
                            val = phylo_engine.parse_decimal_year(str(r[dcol]))
                            if val is not None:
                                date_map[tn] = val
                    STATE['phylo_date_map'] = date_map
        else:
            body = request.get_json(force=True)
            clock_model = body.get('clock_model', 'lsd_strict')
            fr_raw = body.get('fixed_rate')
            fixed_rate = float(fr_raw) if (fr_raw not in (None, '', 0, '0')) else None
            seq_len = int(float(body.get('seq_len', 1700) or 1700))
            relax_slack = float(body.get('relax_slack', 1.0) or 1.0)
            relax_coupling = float(body.get('relax_coupling', 0.5) or 0.5)
            iqd_raw = body.get('clock_filter_iqd')
            clock_filter_iqd = float(iqd_raw) if (iqd_raw not in (None, '', 0, '0')) else None
            auto_reroot = bool(body.get('auto_reroot', False))
            ladderize = body.get('ladderize', 'up')
            if isinstance(body.get('date_overrides'), dict):
                for k, v in body['date_overrides'].items():
                    if v in (None, ''):
                        date_map.pop(k, None)
                    else:
                        parsed_v = phylo_engine.parse_decimal_year(str(v))
                        if parsed_v is not None:
                            date_map[k] = parsed_v
                STATE['phylo_date_map'] = date_map

        STATE['phylo_clock_opts'] = {
            'clock_model': clock_model,
            'fixed_rate': fixed_rate,
            'seq_len': seq_len,
            'relax_slack': relax_slack,
            'relax_coupling': relax_coupling,
            'clock_filter_iqd': clock_filter_iqd,
            'auto_reroot': auto_reroot,
        }

        tree, _ = phylo_engine.read_tree_text(STATE['phylo_newick'])
        data = phylo_engine.serialize_tree_with_ages(
            tree,
            lineage_map=STATE['phylo_lineage_map'],
            date_map=date_map,
            ladderize=ladderize,
            clock_model=clock_model,
            fixed_rate=fixed_rate,
            seq_len=seq_len,
            relax_slack=relax_slack,
            relax_coupling=relax_coupling,
            clock_filter_iqd=clock_filter_iqd,
            auto_reroot=auto_reroot,
        )
        STATE['phylo_newick'] = data['newick']
        STATE['phylo_tree_data'] = data
        return jsonify(data)
    except Exception as exc:
        return jsonify({'error': str(exc)}), 400


@app.route('/api/phylo/divergence', methods=['POST'])
def api_phylo_divergence():
    try:
        if not STATE['phylo_tree_data']:
            return jsonify({'error': '请先载入系统发育树'}), 400
        body = request.get_json(force=True)
        tip = body.get('tip', '').strip()
        ref_tip = body.get('ref_tip', '').strip() or None
        res = phylo_engine.query_sequence_divergence(STATE['phylo_tree_data'], tip, ref_tip)
        return jsonify(res)
    except Exception as exc:
        return jsonify({'error': str(exc)}), 400


@app.route('/api/phylo/r_templates', methods=['GET'])
def api_phylo_r_templates():
    return jsonify({'templates': phylo_engine.R_TEMPLATES})


@app.route('/api/phylo/run_r', methods=['POST'])
def api_phylo_run_r():
    try:
        if not STATE['phylo_newick']:
            return jsonify({'error': '请先在左侧载入系统发育树，再运行 R 工作区代码。'}), 400
        body = request.get_json(force=True)
        code = body.get('code', '')
        region_map = body.get('region_map', {})  # tip -> {'group': ..., 'color': ...}
        cfg = load_cfg()
        r_exe = find_exe(cfg['tools'].get('rscript'), ['Rscript', r'C:\Program Files\R\R-4.4.3\bin\Rscript.exe'])
        meta_rows = []
        for n in STATE['phylo_tree_data']['nodes']:
            if n['is_tip']:
                reg = region_map.get(n['name'], {})
                meta_rows.append({
                    'tip': n['name'],
                    'lineage': n['lineage'],
                    'tip_date': n['tip_date'] if n['tip_date'] is not None else '',
                    'est_date': n['est_date'] if n['est_date'] is not None else '',
                    'age': n['age'] if n['age'] is not None else '',
                    'region_group': reg.get('group', ''),
                    'region_color': reg.get('color', ''),
                })
        out_dir = get_work_dir() / '01_phylogeny' / 'r_workspace'
        res = phylo_engine.execute_r_workspace(r_exe, code, STATE['phylo_newick'], meta_rows, out_dir)
        ts = int(time.time() * 1000)
        res['png_url'] = f"/api/artifact?path={res['png_path']}&t={ts}" if res['has_png'] else ''
        res['svg_url'] = f"/api/artifact?path={res['svg_path']}&t={ts}" if res['has_svg'] else ''
        res['pdf_url'] = f"/api/artifact?path={res['pdf_path']}&t={ts}" if res['has_pdf'] else ''
        return jsonify(res)
    except Exception as exc:
        return jsonify({'error': str(exc)}), 400


# ==============================================================================
# MODULE 2: Multi-Subtype Variation, Editable Table & Sequence Logo
# ==============================================================================
@app.route('/api/variation/presets', methods=['GET'])
def api_variation_presets():
    return jsonify({'presets': variation_engine.SUBTYPE_PRESETS})


@app.route('/api/variation/analyze', methods=['POST'])
def api_variation_analyze():
    try:
        cfg = load_cfg()
        if request.content_type and 'multipart/form-data' in request.content_type:
            subtype = request.form.get('subtype', 'H5')
            start_offset = request.form.get('start_offset', '')
            ha1_end = request.form.get('ha1_end', '')
            ref_name = request.form.get('ref_name', '')
            trim_edges = request.form.get('trim_edges', 'true').lower() == 'true'
            regions = json.loads(request.form.get('regions', '[]')) or None
            if 'fasta_file' in request.files and request.files['fasta_file'].filename:
                fasta_text = request.files['fasta_file'].read().decode('utf-8-sig', errors='replace')
            else:
                fasta_text = STATE['variation_fasta']
        else:
            body = request.get_json(force=True)
            subtype = body.get('subtype', 'H5')
            start_offset = body.get('start_offset', '')
            ha1_end = body.get('ha1_end', '')
            ref_name = body.get('ref_name', '')
            trim_edges = bool(body.get('trim_edges', True))
            regions = body.get('regions') or None
            if body.get('use_example'):
                ref_fa = resolve_ref(cfg['reference']['reference_strains_fasta']).read_text(encoding='utf-8')
                qry_fa = resolve_ref(cfg['default_inputs']['query_fasta']).read_text(encoding='utf-8')
                fasta_text = ref_fa.strip() + '\n' + qry_fa.strip() + '\n'
            elif body.get('fasta_text'):
                fasta_text = body['fasta_text']
            else:
                fasta_text = STATE['variation_fasta']

        if not fasta_text.strip():
            return jsonify({'error': '请先上传 FASTA 序列或点击「载入内置 H5 示例」。'}), 400

        res = variation_engine.analyze_variation(
            fasta_text, subtype=subtype,
            start_offset=None if str(start_offset).strip() == '' else int(start_offset),
            ha1_end=None if str(ha1_end).strip() == '' else int(ha1_end),
            ref_name=ref_name or None,
            regions=regions,
            trim_edges=trim_edges,
        )
        STATE['variation_fasta'] = fasta_text
        STATE['variation_result'] = res
        return jsonify(res)
    except Exception as exc:
        return jsonify({'error': str(exc)}), 400


@app.route('/api/variation/export_excel', methods=['POST'])
def api_variation_excel():
    try:
        if not STATE['variation_result']:
            return jsonify({'error': '请先运行变异位点分析'}), 400
        body = request.get_json(force=True)
        regions = body.get('regions') or STATE['variation_result']['regions']
        var_only = bool(body.get('variable_only', True))
        out_xlsx = get_work_dir() / '02_variation' / f"Variation_Table_{STATE['variation_result']['subtype']}.xlsx"
        variation_engine.export_variation_excel(STATE['variation_result'], regions, variable_only=var_only, out_path=out_xlsx)
        return send_file(str(out_xlsx), as_attachment=True, download_name=out_xlsx.name)
    except Exception as exc:
        return jsonify({'error': str(exc)}), 400


# ==============================================================================
# MODULE 3: 3D Crystal Structure (Zero Atom Limit!) & Physicochemical Simulator
# ==============================================================================
@app.route('/api/structure/load', methods=['POST'])
def api_structure_load():
    try:
        cfg = load_cfg()
        ref_fa = resolve_ref(cfg['reference']['reference_strains_fasta'])
        if request.content_type and 'multipart/form-data' in request.content_type:
            subtype = request.form.get('subtype', 'H5')
            if 'pdb_file' not in request.files or not request.files['pdb_file'].filename:
                return jsonify({'error': '请上传 PDB 或 mmCIF 文件'}), 400
            up_dir = get_work_dir() / '03_structure' / 'inputs'
            up_dir.mkdir(parents=True, exist_ok=True)
            pdb_path = up_dir / request.files['pdb_file'].filename
            request.files['pdb_file'].save(str(pdb_path))
        else:
            body = request.get_json(force=True)
            subtype = body.get('subtype', 'H5')
            if body.get('use_example', True) or not STATE['structure_pdb_path']:
                pdb_path = resolve_ref(cfg['reference']['pdb_file'])
            else:
                pdb_path = Path(STATE['structure_pdb_path'])

        parsed = structure_engine.parse_pdb_or_cif(pdb_path, subtype=subtype, ref_fasta_path=ref_fa)
        STATE['structure_pdb_path'] = str(pdb_path)
        STATE['structure_parsed'] = parsed
        return jsonify(parsed)
    except Exception as exc:
        return jsonify({'error': str(exc)}), 400


@app.route('/api/structure/physicochem', methods=['POST'])
def api_structure_physicochem():
    try:
        if not STATE['structure_parsed']:
            return jsonify({'error': '请先载入晶体结构（PDB / mmCIF）'}), 400
        body = request.get_json(force=True)
        ph = float(body.get('ph', 7.4))
        mutations = body.get('mutations', [])
        res = structure_engine.simulate_mutations_physicochem(STATE['structure_parsed'], mutations, ph=ph)
        return jsonify(res)
    except Exception as exc:
        return jsonify({'error': str(exc)}), 400


@app.route('/api/structure/render_surface', methods=['POST'])
def api_structure_render():
    try:
        if not STATE['structure_parsed'] or not STATE['structure_pdb_path']:
            return jsonify({'error': '请先载入晶体结构（PDB / mmCIF）'}), 400
        body = request.get_json(force=True)
        cfg = load_cfg()
        out_dir = get_work_dir() / '03_structure' / 'renders'
        res = structure_engine.render_image4_surface(
            pdb_path=STATE['structure_pdb_path'],
            parsed_struct=STATE['structure_parsed'],
            regions=body.get('regions', []),
            markers=body.get('markers', []),
            out_dir=out_dir,
            rot_y=float(body.get('rot_y', 16.0)),
            rot_x=float(body.get('rot_x', 0.0)),
            quality=body.get('quality', 'standard'),
            representation=body.get('representation', 'surface'),
            trimer_mode=bool(body.get('trimer_mode', True)),
            show_legend=bool(body.get('show_legend', True)),
            font_size=int(body.get('font_size', 22)),
            wsl_distro=cfg['tools'].get('wsl_distro', 'Ubuntu-22.04'),
        )
        ts = int(time.time() * 1000)
        res['png_url'] = f"/api/artifact?path={res['png_path']}&t={ts}"
        res['svg_url'] = f"/api/artifact?path={res['svg_path']}&t={ts}"
        return jsonify(res)
    except Exception as exc:
        return jsonify({'error': str(exc)}), 400


# ==============================================================================
# MODULE 4: Antigenic Cartography (Auto HI Parser + Racmacs 2D & 3D)
# ==============================================================================
@app.route('/api/antigenic/template', methods=['GET'])
def api_antigenic_template():
    cfg = load_cfg()
    fmt = request.args.get('fmt', 'csv').lower()
    hi_p = resolve_ref(cfg['default_inputs']['hi_clean_csv'])
    meta_p = resolve_ref(cfg['default_inputs']['hi_metadata_tsv'])
    df = pd.read_csv(hi_p)
    if meta_p.exists():
        mdf = pd.read_csv(meta_p, sep='\t')
        lmap = dict(zip(mdf['Strain_ID'], mdf['Lineage']))
        df.insert(1, 'Lineage', df.iloc[:, 0].map(lambda x: lmap.get(x, 'Cluster-A')))
    buf = io.BytesIO()
    if fmt == 'xlsx':
        with pd.ExcelWriter(buf, engine='openpyxl') as xw:
            df.to_excel(xw, sheet_name='HI_Matrix', index=False)
        buf.seek(0)
        return send_file(buf, mimetype='application/vnd.openxmlformats-officedocument.spreadsheetml.sheet',
                         as_attachment=True, download_name='Standard_Cross_HI_Template.xlsx')
    buf.write(df.to_csv(index=False).encode('utf-8-sig'))
    buf.seek(0)
    return send_file(buf, mimetype='text/csv', as_attachment=True, download_name='Standard_Cross_HI_Template.csv')


@app.route('/api/antigenic/parse', methods=['POST'])
def api_antigenic_parse():
    try:
        cfg = load_cfg()
        if request.content_type and 'multipart/form-data' in request.content_type:
            if 'hi_file' not in request.files or not request.files['hi_file'].filename:
                return jsonify({'error': '请上传交叉 HI 表格（.csv / .tsv / .xlsx）'}), 400
            f = request.files['hi_file']
            parsed = antigenic_engine.parse_hi_table_auto(f.read(), f.filename)
            source_name = f.filename
        else:
            body = request.get_json(force=True)
            if body.get('use_example'):
                hi_p = resolve_ref(cfg['default_inputs']['hi_clean_csv'])
                meta_p = resolve_ref(cfg['default_inputs']['hi_metadata_tsv'])
                df = pd.read_csv(hi_p)
                if meta_p.exists():
                    mdf = pd.read_csv(meta_p, sep='\t')
                    lmap = dict(zip(mdf['Strain_ID'], mdf['Lineage']))
                    df.insert(1, 'Lineage', df.iloc[:, 0].map(lambda x: lmap.get(x, 'Default')))
                parsed = antigenic_engine.parse_hi_table_auto(df.to_csv(index=False).encode('utf-8'), 'Synthetic_HI_14x8_demo.csv')
                source_name = 'Synthetic_HI_14x8_demo.csv'
            else:
                return jsonify({'error': '请上传 HI 文件或载入示例'}), 400

        STATE['antigenic_parsed'] = parsed
        resp = {k: v for k, v in parsed.items() if k != 'clean_df'}
        resp['source_name'] = source_name
        return jsonify(resp)
    except Exception as exc:
        return jsonify({'error': str(exc)}), 400


@app.route('/api/antigenic/run', methods=['POST'])
def api_antigenic_run():
    try:
        if not STATE['antigenic_parsed']:
            return jsonify({'error': '请先上传并解析交叉 HI 表格'}), 400
        body = request.get_json(force=True)
        cfg = load_cfg()
        r_exe = find_exe(cfg['tools'].get('rscript'), ['Rscript', r'C:\Program Files\R\R-4.4.3\bin\Rscript.exe'])
        r_script = ROOT / 'modules' / '04_antigenic_cartography' / '02_antigenic_cartography' / 'run_racmacs_2d_3d.R'
        out_dir = get_work_dir() / '04_antigenic'
        res = antigenic_engine.run_racmacs_analysis(
            r_exe=r_exe,
            r_script=r_script,
            df_clean=STATE['antigenic_parsed']['clean_df'],
            out_dir=out_dir,
            dims_mode=body.get('dims_mode', 'both'),
            n_opt=int(body.get('n_opt', 300)),
            min_basis=body.get('min_col_basis', 'none'),
            run_dim_test=bool(body.get('run_dim_test', True)),
            seed=int(body.get('seed', 20261210)),
        )
        STATE['antigenic_racmacs'] = res
        return jsonify(res)
    except Exception as exc:
        return jsonify({'error': str(exc)}), 400


@app.route('/api/antigenic/render_3d', methods=['POST'])
def api_antigenic_render_3d():
    try:
        if not STATE['antigenic_racmacs'] or not STATE['antigenic_racmacs'].get('coords_3d'):
            return jsonify({'error': '请先运行包含 3D 的 Racmacs 计算'}), 400
        body = request.get_json(force=True)
        out_dir = get_work_dir() / '04_antigenic' / 'figures'
        res = antigenic_engine.render_3d_antigenic_image6(
            coords_3d=STATE['antigenic_racmacs']['coords_3d'],
            group_map=body.get('group_map') or STATE['antigenic_parsed']['group_map'],
            group_colors=body.get('group_colors', {}),
            out_dir=out_dir,
            elev=float(body.get('elev', 22)),
            azim=float(body.get('azim', 42)),
            show_sera=bool(body.get('show_sera', True)),
            show_droplines=bool(body.get('show_droplines', True)),
            show_labels=bool(body.get('show_labels', True)),
            point_size=float(body.get('point_size', 120)),
            font_size=float(body.get('font_size', 9.5)),
        )
        ts = int(time.time() * 1000)
        res['png_url'] = f"/api/artifact?path={res['png_path']}&t={ts}"
        res['svg_url'] = f"/api/artifact?path={res['svg_path']}&t={ts}"
        return jsonify(res)
    except Exception as exc:
        return jsonify({'error': str(exc)}), 400


# ==============================================================================
# MODULE 5 (NEW): BEAST 1 & BEAST 2 Downstream Analyzer (Zero Java Required!)
# ==============================================================================
@app.route('/api/beast/load_tree', methods=['POST'])
def api_beast_load_tree():
    try:
        latest_date = None
        ladderize = 'up'
        source_name = 'BEAST_MCC.tree'
        if request.content_type and 'multipart/form-data' in request.content_type:
            if 'tree_file' not in request.files or not request.files['tree_file'].filename:
                return jsonify({'error': '请上传 BEAST 1 / BEAST 2 MCC 树文件 (.tree / .tre / .nex)'}), 400
            raw = request.files['tree_file'].read().decode('utf-8-sig', errors='replace')
            source_name = request.files['tree_file'].filename
            latest_date = request.form.get('latest_tip_date', '') or None
            ladderize = request.form.get('ladderize', 'up')
        else:
            body = request.get_json(force=True)
            latest_date = body.get('latest_tip_date')
            ladderize = body.get('ladderize', 'up')
            if body.get('use_example'):
                raw, demo_log = beast_engine.build_demo_beast_dataset()
                source_name = 'Synthetic_BEAST_Demo_MCC.tree'
                STATE['beast_log_raw'] = demo_log
                STATE['beast_log_data'] = beast_engine.parse_beast_log(demo_log, burnin_pct=10.0)
            else:
                raw = body.get('tree_text') or STATE['beast_mcc_raw']
                source_name = body.get('source_name', 'BEAST_MCC.tree')
        if not raw:
            return jsonify({'error': '未找到 BEAST 树文件内容'}), 400
        parsed = beast_engine.parse_beast_mcc_tree(raw, latest_tip_date=latest_date, ladderize=ladderize)
        parsed['source_name'] = source_name
        STATE['beast_mcc_raw'] = raw
        STATE['beast_tree_data'] = parsed
        if STATE['beast_log_data'] and (not request.content_type or 'json' in request.content_type):
            parsed['demo_log_attached'] = True
            parsed['log_data'] = STATE['beast_log_data']
        return jsonify(parsed)
    except Exception as exc:
        return jsonify({'error': str(exc)}), 400


@app.route('/api/beast/divergence', methods=['POST'])
def api_beast_divergence():
    try:
        if not STATE['beast_tree_data']:
            return jsonify({'error': '请先载入 BEAST MCC 时间树'}), 400
        body = request.get_json(force=True)
        res = beast_engine.query_beast_divergence(
            STATE['beast_tree_data'], body.get('tip1', '').strip(), body.get('tip2', '').strip() or None
        )
        return jsonify(res)
    except Exception as exc:
        return jsonify({'error': str(exc)}), 400


@app.route('/api/beast/load_log', methods=['POST'])
def api_beast_load_log():
    try:
        burnin = 10.0
        prior_null = 0.5
        source_name = 'BEAST.log'
        if request.content_type and 'multipart/form-data' in request.content_type:
            if 'log_file' not in request.files or not request.files['log_file'].filename:
                return jsonify({'error': '请上传 BEAST 1 / BEAST 2 的 .log 文件'}), 400
            raw = request.files['log_file'].read().decode('utf-8-sig', errors='replace')
            source_name = request.files['log_file'].filename
            burnin = float(request.form.get('burnin_pct', '10'))
            prior_null = float(request.form.get('prior_null_prob', '0.5'))
        else:
            body = request.get_json(force=True)
            burnin = float(body.get('burnin_pct', 10.0))
            prior_null = float(body.get('prior_null_prob', 0.5))
            if body.get('use_example'):
                _, raw = beast_engine.build_demo_beast_dataset()
                source_name = 'Synthetic_BEAST_Demo_GLM_Skygrid.log'
            else:
                raw = STATE['beast_log_raw']
                source_name = body.get('source_name', 'BEAST.log')
        if not raw:
            return jsonify({'error': '请先上传 BEAST .log 文件或载入示例'}), 400
        parsed = beast_engine.parse_beast_log(raw, burnin_pct=burnin, prior_null_prob=prior_null)
        parsed['source_name'] = source_name
        STATE['beast_log_raw'] = raw
        STATE['beast_log_data'] = parsed
        return jsonify(parsed)
    except Exception as exc:
        return jsonify({'error': str(exc)}), 400


@app.route('/api/beast/load_skyline', methods=['POST'])
def api_beast_load_skyline():
    try:
        if 'sky_file' not in request.files or not request.files['sky_file'].filename:
            return jsonify({'error': '请上传 Tracer 导出的 Bayesian Skyline / Skygrid 表格 (.tsv/.csv)'}), 400
        raw = request.files['sky_file'].read().decode('utf-8-sig', errors='replace')
        rows = beast_engine.parse_skyline_tsv(raw)
        if not rows:
            return jsonify({'error': '未解析到有效的天际线时间序列行，请确认包含 Time/Median/Upper/Lower 列'}), 400
        return jsonify({'skygrid': rows, 'source_name': request.files['sky_file'].filename})
    except Exception as exc:
        return jsonify({'error': str(exc)}), 400


# ==============================================================================
# MODULE 6 (NEW): Codon Selection Pressure Analysis (dN/dS & kappa-SLAC)
# ==============================================================================
@app.route('/api/selection/analyze', methods=['POST'])
def api_selection_analyze():
    try:
        cfg = load_cfg()
        if request.content_type and 'multipart/form-data' in request.content_type:
            if 'fasta_file' not in request.files or not request.files['fasta_file'].filename:
                return jsonify({'error': '请上传核酸编码区 FASTA 文件'}), 400
            fa_txt = request.files['fasta_file'].read().decode('utf-8-sig', errors='replace')
            source_name = request.files['fasta_file'].filename
            subtype = request.form.get('subtype', 'H5')
            start_off = request.form.get('start_offset', '')
            ha1_end = request.form.get('ha1_end', '')
            alpha = float(request.form.get('alpha', '0.10'))
            win_sz = int(request.form.get('window_size', '15'))
            win_st = int(request.form.get('window_step', '3'))
            trim_e = request.form.get('trim_edges', 'true').lower() == 'true'
        else:
            body = request.get_json(force=True)
            subtype = body.get('subtype', 'H5')
            start_off = body.get('start_offset', '')
            ha1_end = body.get('ha1_end', '')
            alpha = float(body.get('alpha', 0.10))
            win_sz = int(body.get('window_size', 15))
            win_st = int(body.get('window_step', 3))
            trim_e = bool(body.get('trim_edges', True))
            if body.get('use_example'):
                bb_p = resolve_ref(cfg['reference']['backbone_fasta'])
                fa_txt = bb_p.read_text(encoding='utf-8')
                source_name = bb_p.name
            else:
                fa_txt = STATE['selection_fasta']
                source_name = body.get('source_name', 'uploaded_cds.fasta')

        if not fa_txt.strip():
            return jsonify({'error': '请上传核酸编码区 FASTA 或载入内置模拟示例'}), 400

        res = selection_engine.analyze_selection_pressure(
            fa_txt, subtype=subtype,
            start_offset=None if str(start_off).strip() == '' else int(start_off),
            ha1_end=None if str(ha1_end).strip() == '' else int(ha1_end),
            alpha=alpha, window_size=win_sz, window_step=win_st, trim_edges=trim_e,
        )
        res['engine'] = 'fast'
        res['source_name'] = source_name
        STATE['selection_fasta'] = fa_txt
        STATE['selection_source'] = source_name
        STATE['selection_result'] = res
        return jsonify(res)
    except Exception as exc:
        return jsonify({'error': str(exc)}), 400


@app.route('/api/selection/hyphy/probe', methods=['GET'])
def api_selection_hyphy_probe():
    cfg = load_cfg()
    return jsonify(selection_engine.probe_hyphy(wsl_distro=cfg['tools'].get('wsl_distro', 'Ubuntu-22.04')))


@app.route('/api/selection/hyphy/start', methods=['POST'])
def api_selection_hyphy_start():
    try:
        cfg = load_cfg()
        tree_txt = None
        if request.content_type and 'multipart/form-data' in request.content_type:
            if 'fasta_file' in request.files and request.files['fasta_file'].filename:
                fa_txt = request.files['fasta_file'].read().decode('utf-8-sig', errors='replace')
                source_name = request.files['fasta_file'].filename
            elif request.form.get('use_example') == 'small':
                ref_fa = resolve_ref(cfg['reference']['reference_strains_fasta']).read_text(encoding='utf-8')
                qry_fa = resolve_ref(cfg['default_inputs']['query_fasta']).read_text(encoding='utf-8')
                fa_txt = ref_fa.strip() + '\n' + qry_fa.strip() + '\n'
                source_name = 'Synthetic_Demo_14strains_HA.fasta'
            elif request.form.get('use_example') in ('true', 'full'):
                bb_p = resolve_ref(cfg['reference']['backbone_fasta'])
                fa_txt = bb_p.read_text(encoding='utf-8')
                source_name = bb_p.name
            else:
                fa_txt = STATE['selection_fasta']
                source_name = STATE['selection_source'] or 'uploaded_cds.fasta'

            if 'tree_file' in request.files and request.files['tree_file'].filename:
                tree_txt = request.files['tree_file'].read().decode('utf-8-sig', errors='replace')
            elif request.form.get('use_phylo_tree', 'false').lower() == 'true' and STATE.get('phylo_newick'):
                tree_txt = STATE['phylo_newick']

            subtype = request.form.get('subtype', 'H5')
            start_off = request.form.get('start_offset', '')
            ha1_end = request.form.get('ha1_end', '')
            alpha = float(request.form.get('alpha', '0.10'))
            fubar_pp = float(request.form.get('fubar_pp', '0.90'))
            trim_e = request.form.get('trim_edges', 'true').lower() == 'true'
            dedup = request.form.get('dedup', 'true').lower() == 'true'
            busted_srv = request.form.get('busted_srv', 'false').lower() == 'true'
            cpu = int(request.form.get('cpu', '0') or 0) or None
            methods_raw = request.form.get('methods', 'meme,fubar,fel,slac')
            try:
                methods = json.loads(methods_raw) if methods_raw.strip().startswith('[') else [m.strip() for m in methods_raw.split(',') if m.strip()]
            except Exception:
                methods = ['meme', 'fubar', 'fel', 'slac']
        else:
            body = request.get_json(force=True)
            subtype = body.get('subtype', 'H5')
            start_off = body.get('start_offset', '')
            ha1_end = body.get('ha1_end', '')
            alpha = float(body.get('alpha', 0.10))
            fubar_pp = float(body.get('fubar_pp', 0.90))
            trim_e = bool(body.get('trim_edges', True))
            dedup = bool(body.get('dedup', True))
            busted_srv = bool(body.get('busted_srv', False))
            cpu = int(body.get('cpu') or 0) or None
            methods = body.get('methods') or ['meme', 'fubar', 'fel', 'slac']
            if body.get('use_phylo_tree') and STATE.get('phylo_newick'):
                tree_txt = STATE['phylo_newick']
            ex = body.get('use_example')
            if ex == 'small':
                ref_fa = resolve_ref(cfg['reference']['reference_strains_fasta']).read_text(encoding='utf-8')
                qry_fa = resolve_ref(cfg['default_inputs']['query_fasta']).read_text(encoding='utf-8')
                fa_txt = ref_fa.strip() + '\n' + qry_fa.strip() + '\n'
                source_name = 'Synthetic_Demo_14strains_HA.fasta'
            elif ex in (True, 'true', 'full'):
                bb_p = resolve_ref(cfg['reference']['backbone_fasta'])
                fa_txt = bb_p.read_text(encoding='utf-8')
                source_name = bb_p.name
            else:
                fa_txt = STATE['selection_fasta']
                source_name = body.get('source_name') or STATE['selection_source'] or 'uploaded_cds.fasta'

        if not fa_txt or not fa_txt.strip():
            return jsonify({'error': '请先上传核酸编码区 FASTA 或选择内置示例'}), 400

        STATE['selection_fasta'] = fa_txt
        STATE['selection_source'] = source_name

        job_id = f"hyphy_{datetime.now().strftime('%H%M%S')}_{int(time.time() * 1000) % 10000}"
        out_dir = get_work_dir() / '06_selection_hyphy' / job_id
        cancel_ev = threading.Event()
        proc_holder = {'proc': None}
        job = {
            'job_id': job_id,
            'status': 'running',
            'progress_pct': 2,
            'current_method': 'init',
            'completed_methods': [],
            'methods': methods,
            'logs': [f'任务 {job_id} 已启动：{source_name}'],
            'error': None,
            'result': None,
            'started_at': time.time(),
            'cancel_event': cancel_ev,
            'proc_holder': proc_holder,
        }
        with HYPHY_LOCK:
            HYPHY_JOBS[job_id] = job

        wsl_distro = cfg['tools'].get('wsl_distro', 'Ubuntu-22.04')

        def _worker():
            def _on_prog(pct, cur_m, done_ms, msg=None):
                with HYPHY_LOCK:
                    job['progress_pct'] = pct
                    job['current_method'] = cur_m
                    job['completed_methods'] = done_ms
                    if msg:
                        job['logs'].append(msg)
                        if len(job['logs']) > 200:
                            job['logs'] = job['logs'][-200:]
            try:
                res = selection_engine.run_hyphy_suite(
                    fa_txt,
                    out_dir=out_dir,
                    methods=methods,
                    subtype=subtype,
                    start_offset=None if str(start_off).strip() == '' else int(start_off),
                    ha1_end=None if str(ha1_end).strip() == '' else int(ha1_end),
                    alpha=alpha,
                    fubar_pp=fubar_pp,
                    trim_edges=trim_e,
                    dedup=dedup,
                    cpu=cpu,
                    busted_srv=busted_srv,
                    tree_text=tree_txt,
                    wsl_distro=wsl_distro,
                    progress_cb=_on_prog,
                    cancel_event=cancel_ev,
                    proc_holder=proc_holder,
                )
                res['source_name'] = source_name
                res['csv_url'] = f"/api/artifact?path={res['csv_path']}&download=1"
                res['json_urls'] = {k: f"/api/artifact?path={v}&download=1" for k, v in res.get('json_paths', {}).items()}
                with HYPHY_LOCK:
                    job['status'] = 'done'
                    job['progress_pct'] = 100
                    job['current_method'] = 'done'
                    job['result'] = res
                STATE['selection_hyphy_result'] = res
                STATE['selection_result'] = res
            except InterruptedError:
                with HYPHY_LOCK:
                    job['status'] = 'cancelled'
                    job['logs'].append('[已停止] 用户手动取消了 HyPhy 任务。')
            except Exception as exc:
                with HYPHY_LOCK:
                    job['status'] = 'error'
                    job['error'] = str(exc)
                    job['logs'].append(f'[错误] {exc}')

        threading.Thread(target=_worker, daemon=True).start()
        return jsonify({'job_id': job_id, 'status': 'running', 'methods': methods})
    except Exception as exc:
        return jsonify({'error': str(exc)}), 400


@app.route('/api/selection/hyphy/status', methods=['GET'])
def api_selection_hyphy_status():
    job_id = request.args.get('job_id', '')
    with HYPHY_LOCK:
        job = HYPHY_JOBS.get(job_id)
        if not job:
            return jsonify({'error': '未找到该 HyPhy 任务'}), 404
        elapsed = round(time.time() - job['started_at'], 1)
        return jsonify({
            'job_id': job['job_id'],
            'status': job['status'],
            'progress_pct': job['progress_pct'],
            'current_method': job['current_method'],
            'completed_methods': list(job['completed_methods']),
            'methods': list(job['methods']),
            'elapsed_s': elapsed,
            'logs': job['logs'][-60:],
            'error': job['error'],
            'result': job['result'] if job['status'] == 'done' else None,
        })


@app.route('/api/selection/hyphy/cancel', methods=['POST'])
def api_selection_hyphy_cancel():
    body = request.get_json(force=True)
    job_id = body.get('job_id', '')
    with HYPHY_LOCK:
        job = HYPHY_JOBS.get(job_id)
        if not job:
            return jsonify({'error': '未找到任务'}), 404
        job['cancel_event'].set()
        proc = job['proc_holder'].get('proc')
        if proc:
            try:
                proc.terminate()
            except Exception:
                pass
        return jsonify({'ok': True, 'job_id': job_id})


@app.route('/api/workspace/save_sites', methods=['POST'])
def api_workspace_save_sites():
    """Persist exported site marker CSV/JSON into the active workspace folder as well."""
    try:
        body = request.get_json(force=True)
        fname = re.sub(r'[^A-Za-z0-9_.\-\u4e00-\u9fff]+', '_', str(body.get('filename', 'selected_sites.csv'))).strip('_') or 'selected_sites.csv'
        subdir = re.sub(r'[^A-Za-z0-9_\-]+', '_', str(body.get('subdir', '03_structure/site_lists')))
        content = str(body.get('content', ''))
        dst_dir = get_work_dir() / subdir
        dst_dir.mkdir(parents=True, exist_ok=True)
        dst = dst_dir / fname
        dst.write_text(content, encoding='utf-8-sig' if fname.endswith('.csv') else 'utf-8')
        return jsonify({'ok': True, 'path': str(dst), 'rel': dst.relative_to(get_work_dir()).as_posix()})
    except Exception as exc:
        return jsonify({'error': str(exc)}), 400


def _find_free_port(host, start_port):
    import socket
    for port in range(start_port, start_port + 20):
        with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
            try:
                s.bind((host, port))
                return port
            except OSError:
                continue
    return start_port


def _open_browser_when_ready(host, port):
    """Wait until Flask is genuinely accepting HTTP connections, THEN launch the browser."""
    import socket
    import webbrowser

    def _worker():
        url = f'http://{host}:{port}'
        for _ in range(80):  # wait up to 20s
            try:
                with socket.create_connection((host, port), timeout=0.4):
                    break
            except OSError:
                time.sleep(0.25)
        opened = False
        if os.name == 'nt':
            try:
                os.startfile(url)
                opened = True
            except Exception:
                pass
        if not opened:
            try:
                webbrowser.open(url)
            except Exception:
                pass

    threading.Thread(target=_worker, daemon=True).start()


def _prewarm_engines():
    """Warm up scientific backend engines in the background AFTER Flask is already live."""
    def _worker():
        time.sleep(0.6)
        for mod in (phylo_engine, variation_engine, structure_engine, antigenic_engine, beast_engine, selection_engine):
            try:
                mod._load()
            except Exception:
                pass
    threading.Thread(target=_worker, daemon=True).start()


if __name__ == '__main__':
    _disable_win_quickedit()
    req_port = int(os.environ.get('CAU_PORT', '8050'))
    host = os.environ.get('CAU_HOST', '127.0.0.1')
    port = _find_free_port(host, req_port)
    auto_open = os.environ.get('CAU_OPEN_BROWSER', '1') == '1'

    print(f'[2/2] Ready! Opening http://{host}:{port} in your browser...', flush=True)
    print(f'\n======================================================================')
    print(f'  CAU Animal Influenza Research Laboratory -- Interactive Workbench v1.0')
    print(f'  Local URL : http://{host}:{port}  (or http://localhost:{port})')
    print(f'  Workspace : {get_work_dir()}')
    print(f'======================================================================\n', flush=True)

    if auto_open:
        _open_browser_when_ready(host, port)
    _prewarm_engines()
    app.run(host=host, port=port, debug=False, threaded=True, use_reloader=False)
