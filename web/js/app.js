/* app.js -- Shared workbench shell, notifications, SVG/PNG exporters, logos & environment manager */
window.CAU = {
  env: null,
  presets: {},
};

// ==============================================================================
// Shared Universal Site-List Serializer / Parser & Cross-Module Crystal Linker
// ==============================================================================
window.CAU.sitesToCsv = function (sites) {
  const cols = ['pos', 'label', 'color', 'wt_aa', 'mut_aa', 'region', 'source', 'note'];
  const esc = v => `"${String(v ?? '').replace(/"/g, '""')}"`;
  const lines = [cols.join(',')];
  (sites || []).forEach(s => {
    lines.push(cols.map(c => esc(s[c] ?? '')).join(','));
  });
  return '\uFEFF' + lines.join('\r\n') + '\r\n';
};

window.CAU.parseSitesFileText = function (text, filename = '') {
  const raw = String(text || '').replace(/^\uFEFF/, '').trim();
  if (!raw) return [];

  const normItem = (obj) => {
    let pos = String(obj.pos ?? obj.position ?? obj.site ?? obj.resid ?? '').trim();
    let label = String(obj.label ?? obj.mutation ?? obj.name ?? '').trim();
    let wt_aa = String(obj.wt_aa ?? obj.ref_aa ?? obj.wt ?? '').trim().toUpperCase();
    let mut_aa = String(obj.mut_aa ?? obj.alt_aa ?? obj.mut ?? '').trim().toUpperCase();
    const color = /^#[0-9a-fA-F]{6}$/.test(String(obj.color || '').trim()) ? String(obj.color).trim() : '#e11d48';
    const region = String(obj.region ?? '').trim();
    const source = String(obj.source ?? '').trim();
    const note = String(obj.note ?? '').trim();

    // Support mutation tokens like P136S in either pos or label
    const probe = label || pos;
    const mMut = probe.match(/^([A-Za-z])(\d+[A-Za-z]?)([A-Za-z])$/);
    if (mMut) {
      if (!pos) pos = mMut[2];
      if (!wt_aa) wt_aa = mMut[1].toUpperCase();
      if (!mut_aa) mut_aa = mMut[3].toUpperCase();
      if (!label) label = `${wt_aa}${pos}${mut_aa}`;
    } else if (!pos && probe) {
      const mNum = probe.match(/(\d+[A-Za-z]?)/);
      if (mNum) pos = mNum[1];
    }
    if (!pos) return null;
    if (!label) label = (wt_aa && mut_aa) ? `${wt_aa}${pos}${mut_aa}` : pos;
    return { pos, label, color, wt_aa, mut_aa, region, source, note };
  };

  // 1. JSON format
  if (raw.startsWith('{') || raw.startsWith('[') || filename.toLowerCase().endsWith('.json')) {
    try {
      const parsed = JSON.parse(raw);
      const arr = Array.isArray(parsed) ? parsed : (parsed.sites || parsed.markers || []);
      return arr.map(it => (typeof it === 'object' ? normItem(it) : normItem({ pos: String(it) }))).filter(Boolean);
    } catch (e) { /* fall through to CSV/text */ }
  }

  // 2. CSV / TSV / simple token list
  const splitCsvLine = (ln, delim) => {
    const out = [];
    let cur = '', inQ = false;
    for (let i = 0; i < ln.length; i++) {
      const ch = ln[i];
      if (ch === '"') {
        if (inQ && ln[i + 1] === '"') { cur += '"'; i++; }
        else inQ = !inQ;
      } else if (ch === delim && !inQ) {
        out.push(cur.trim()); cur = '';
      } else cur += ch;
    }
    out.push(cur.trim());
    return out;
  };

  const lines = raw.split(/\r?\n/).map(l => l.trim()).filter(Boolean);
  if (!lines.length) return [];
  const delim = lines[0].includes('\t') ? '\t' : (lines[0].includes(',') ? ',' : null);
  if (delim) {
    const firstCells = splitCsvLine(lines[0], delim).map(c => c.toLowerCase());
    const hasHeader = firstCells.some(c => ['pos', 'position', 'site', 'label', 'mutation', '位点', '突变'].includes(c));
    if (hasHeader) {
      const idxOf = (names) => firstCells.findIndex(c => names.includes(c));
      const iPos = idxOf(['pos', 'position', 'site', 'resid', '位点']);
      const iLbl = idxOf(['label', 'mutation', 'name', '突变', '标签']);
      const iCol = idxOf(['color', '颜色']);
      const iWt = idxOf(['wt_aa', 'ref_aa', 'wt', '参考']);
      const iMut = idxOf(['mut_aa', 'alt_aa', 'mut', '变异']);
      const iReg = idxOf(['region', 'site_region', '区域']);
      const iSrc = idxOf(['source', '来源']);
      const iNote = idxOf(['note', '备注']);
      const res = [];
      for (let r = 1; r < lines.length; r++) {
        const c = splitCsvLine(lines[r], delim);
        const obj = {
          pos: iPos >= 0 ? c[iPos] : '',
          label: iLbl >= 0 ? c[iLbl] : '',
          color: iCol >= 0 ? c[iCol] : '',
          wt_aa: iWt >= 0 ? c[iWt] : '',
          mut_aa: iMut >= 0 ? c[iMut] : '',
          region: iReg >= 0 ? c[iReg] : '',
          source: iSrc >= 0 ? c[iSrc] : '',
          note: iNote >= 0 ? c[iNote] : '',
        };
        const item = normItem(obj);
        if (item) res.push(item);
      }
      return res;
    }
    // Headerless CSV/TSV: could be `pos,label[,color]` per line OR single-line comma list `P136S, K189N, 156`
    if (lines.length === 1) {
      return splitCsvLine(lines[0], delim).map(tok => normItem({ label: tok })).filter(Boolean);
    }
    return lines.map(ln => {
      const c = splitCsvLine(ln, delim);
      if (c.length === 1) return normItem({ label: c[0] });
      return normItem({ pos: c[0], label: c[1], color: c[2] || '' });
    }).filter(Boolean);
  }

  // Whitespace/semicolon separated tokens (e.g. "P136S K189N 156")
  const tokens = raw.split(/[\s,;，；]+/).filter(Boolean);
  return tokens.map(tok => normItem({ label: tok })).filter(Boolean);
};

window.CAU.saveSitesFile = function (sites, filename = 'selected_sites.csv', subdir = '03_structure') {
  if (!sites || !sites.length) {
    toast('当前没有可保存的位点', true);
    return false;
  }
  const csv = window.CAU.sitesToCsv(sites);
  downloadText(csv, filename, 'text/csv;charset=utf-8');
  // Also archive a copy in current workspace silently so it appears in Workspace ZIP!
  fetch('/api/workspace/save_sites', {
    method: 'POST', headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify({ filename, subdir, content: csv }),
  }).catch(() => {});
  toast(`已保存 ${sites.length} 个位点至 ${filename}（可直接拖入晶体结构模块画图）`);
  return true;
};

window.CAU.sendSitesToStructure = function (sites, opts = {}) {
  if (!sites || !sites.length) {
    toast('当前没有可发送到晶体结构的位点', true);
    return;
  }
  switchMainTab('structure');
  window.dispatchEvent(new CustomEvent('cau:import-sites', {
    detail: {
      sites,
      subtype: opts.subtype || 'H5',
      sourceLabel: opts.sourceLabel || '位点分析模块',
      replace: opts.replace !== undefined ? opts.replace : true,
      autoRender: Boolean(opts.autoRender),
    },
  }));
};

function $(id) { return document.getElementById(id); }

function toast(msg, isErr = false) {
  const el = $('toast');
  el.textContent = msg;
  el.className = isErr ? 'error' : '';
  el.style.display = 'block';
  clearTimeout(window._toastTimer);
  window._toastTimer = setTimeout(() => { el.style.display = 'none'; }, isErr ? 4600 : 2800);
}

function showTip(evt, text) {
  const t = $('tooltip');
  t.textContent = text;
  t.style.display = 'block';
  const x = Math.min(window.innerWidth - t.offsetWidth - 14, evt.clientX + 14);
  const y = Math.min(window.innerHeight - t.offsetHeight - 14, evt.clientY + 14);
  t.style.left = Math.max(8, x) + 'px';
  t.style.top = Math.max(8, y) + 'px';
}

function hideTip() {
  $('tooltip').style.display = 'none';
}

async function apiJson(url, body = null) {
  const opt = body === null
    ? { method: 'GET' }
    : { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(body) };
  const res = await fetch(url, opt);
  const data = await res.json();
  if (!res.ok || data.error) throw new Error(data.error || `HTTP ${res.status}`);
  return data;
}

async function apiForm(url, formData) {
  const res = await fetch(url, { method: 'POST', body: formData });
  const data = await res.json();
  if (!res.ok || data.error) throw new Error(data.error || `HTTP ${res.status}`);
  return data;
}

function downloadBlob(blob, filename) {
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob);
  a.download = filename;
  document.body.appendChild(a);
  a.click();
  setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 400);
}

function downloadText(text, filename, mime = 'text/plain;charset=utf-8') {
  downloadBlob(new Blob([text], { type: mime }), filename);
}

function serializeSvg(svgEl) {
  const clone = svgEl.cloneNode(true);
  clone.setAttribute('xmlns', 'http://www.w3.org/2000/svg');
  clone.setAttribute('xmlns:xlink', 'http://www.w3.org/1999/xlink');
  const vb = clone.getAttribute('viewBox');
  if (vb) {
    const parts = vb.split(/\s+/).map(Number);
    if (!clone.getAttribute('width')) clone.setAttribute('width', parts[2]);
    if (!clone.getAttribute('height')) clone.setAttribute('height', parts[3]);
  }
  return '<?xml version="1.0" encoding="UTF-8"?>\n' + new XMLSerializer().serializeToString(clone);
}

function downloadSvgElement(svgEl, filename) {
  if (!svgEl) return toast('当前画布暂无可导出的 SVG 图形', true);
  const xml = serializeSvg(svgEl);
  downloadText(xml, filename.endsWith('.svg') ? filename : filename + '.svg', 'image/svg+xml;charset=utf-8');
  toast(`已导出矢量 SVG：${filename}`);
}

function downloadSvgAsPng(svgEl, filename, scale = 3) {
  if (!svgEl) return toast('当前画布暂无可导出的图形', true);
  const vb = (svgEl.getAttribute('viewBox') || '0 0 1000 700').split(/\s+/).map(Number);
  const w = Math.max(200, Math.round(vb[2] || svgEl.clientWidth || 1000));
  const h = Math.max(200, Math.round(vb[3] || svgEl.clientHeight || 700));
  const clone = svgEl.cloneNode(true);
  clone.setAttribute('xmlns', 'http://www.w3.org/2000/svg');
  clone.setAttribute('width', w);
  clone.setAttribute('height', h);
  const xml = new XMLSerializer().serializeToString(clone);
  const blob = new Blob([xml], { type: 'image/svg+xml;charset=utf-8' });
  const url = URL.createObjectURL(blob);
  const img = new Image();
  img.onload = () => {
    const cv = document.createElement('canvas');
    cv.width = w * scale;
    cv.height = h * scale;
    const ctx = cv.getContext('2d');
    ctx.fillStyle = '#ffffff';
    ctx.fillRect(0, 0, cv.width, cv.height);
    ctx.scale(scale, scale);
    ctx.drawImage(img, 0, 0, w, h);
    URL.revokeObjectURL(url);
    cv.toBlob(b => {
      downloadBlob(b, filename.endsWith('.png') ? filename : filename + '.png');
      toast(`已导出高清 PNG (${cv.width}×${cv.height}px)：${filename}`);
    }, 'image/png');
  };
  img.onerror = () => { URL.revokeObjectURL(url); toast('PNG 渲染失败，请尝试导出 SVG', true); };
  img.src = url;
}

// ==============================================================================
// Navigation, Logos, Workspace Picker & Environment Manager
// ==============================================================================
function switchMainTab(tabName) {
  document.querySelectorAll('.nav-tab').forEach(b => b.classList.toggle('active', b.dataset.tab === tabName));
  document.querySelectorAll('.module-page').forEach(p => p.classList.toggle('active', p.id === 'page-' + tabName));
  if (tabName === 'setup') refreshWorkspaceFiles();
  window.dispatchEvent(new CustomEvent('cau:tab-switched', { detail: { tab: tabName } }));
}

async function refreshEnv() {
  try {
    const info = await apiJson('/api/env');
    window.CAU.env = info;
    const pyOk = info.python && Object.values(info.py_pkgs).every(Boolean);
    const rOk = info.rscript && info.r_pkgs && info.r_pkgs.Racmacs;
    const cliCnt = Object.values(info.cli_tools || {}).filter(Boolean).length;
    const cliTot = Object.keys(info.cli_tools || {}).length || 8;

    $('env-dot').className = 'dot' + (pyOk && rOk ? '' : ' warn');
    $('env-pill-text').textContent = `本地运行 · Python ${pyOk ? '✔' : '!' } · R ${rOk ? '✔' : '!'} · CLI ${cliCnt}/${cliTot}`;
    const wdShort = info.work_dir.split(/[\\/]/).filter(Boolean).pop() || '工作目录';
    $('workdir-short').textContent = wdShort;
    $('btn-pick-workdir').title = `当前工作目录：${info.work_dir}（点击切换）`;

    if (info.logos) {
      $('img-cau-logo').src = info.logos.cau;
      $('img-lab-logo').src = info.logos.lab;
    }

    // Populate Setup Page
    $('setup-workdir').value = info.work_dir;
    $('setup-py-path').value = info.config?.tools?.python || info.python || '';
    $('setup-r-path').value = info.config?.tools?.rscript || info.rscript || '';
    $('setup-wsl-distro').value = info.config?.tools?.wsl_distro || 'Ubuntu-22.04';

    const pyMissing = Object.entries(info.py_pkgs).filter(([, v]) => !v).map(([k]) => k);
    const rList = Object.entries(info.r_pkgs || {}).map(([k, v]) => `${k}:${v ? '✔' : '✖'}`).join('  ');
    const cliHtml = Object.entries(info.cli_tools || {}).map(([k, v]) =>
      `<code>${k}</code>: <span class="${v ? 'badge-ok' : 'badge-miss'}">${v || '未检测到'}</span>`
    ).join(' &nbsp;|&nbsp; ');
    $('setup-env-details').innerHTML = `
      <div><b>Python：</b><code>${info.python || '未找到'}</code> — ${pyMissing.length ? '<span class="badge-miss">缺 ' + pyMissing.join(', ') + '</span>' : '<span class="badge-ok">依赖完整</span>'}</div>
      <div><b>Rscript：</b><code>${info.rscript || '未找到'}</code> — ${rList || '<span class="badge-miss">未检测到 R</span>'}</div>
      <div><b>外部生信/结构工具：</b>${cliHtml}</div>
    `;
  } catch (err) {
    $('env-pill-text').textContent = '环境检测异常';
  }
}

async function refreshWorkspaceFiles() {
  try {
    const data = await apiJson('/api/workspace/files');
    const tb = $('setup-files-tbody');
    if (!data.files.length) {
      tb.innerHTML = '<tr><td colspan="4" style="text-align:center;color:var(--muted);padding:16px">当前工作目录尚无输出文件</td></tr>';
      return;
    }
    tb.innerHTML = data.files.map(f => `
      <tr>
        <td><code>${f.rel}</code></td>
        <td>${f.ext}</td>
        <td>${f.size_kb}</td>
        <td><a href="/api/artifact?path=${encodeURIComponent(f.path)}&download=1"><button class="sm">下载</button></a></td>
      </tr>
    `).join('');
  } catch (e) {}
}

// ==============================================================================
// Citation & Methods Reference Manager (MPI Toolkit / MAFFT / IQ-TREE style)
// ==============================================================================
const CITATION_DB = [
  {
    id: 'cau_workbench', mod: 'platform', tag: '工作台平台',
    authors: 'Animal Influenza Research Laboratory, College of Veterinary Medicine, China Agricultural University',
    year: '2026',
    title: 'CAU Influenza Workbench v1.0: An Integrated Local Interactive Platform for Phylogenetics, Antigenic Cartography, Sequence Variation, and 3D Structural Analysis',
    journal: 'China Agricultural University (Local Software)',
    doi: '',
    url: 'https://github.com/xihaocoa/CAU-Influenza-Workbench',
    bibtex: `@misc{CAU_Influenza_Workbench_2026,\n  author = {{Animal Influenza Research Laboratory, China Agricultural University}},\n  title  = {CAU Influenza Workbench v1.0: An Integrated Local Interactive Platform for Phylogenetics, Antigenic Cartography, Sequence Variation, and 3D Structural Analysis},\n  year   = {2026},\n  url    = {https://github.com/xihaocoa/CAU-Influenza-Workbench},
  note   = {College of Veterinary Medicine, China Agricultural University}\n}`,
    ris: `TY  - COMP\nAU  - Animal Influenza Research Laboratory, China Agricultural University\nPY  - 2026\nTI  - CAU Influenza Workbench v1.0: An Integrated Local Interactive Platform for Phylogenetics, Antigenic Cartography, Sequence Variation, and 3D Structural Analysis\nPB  - China Agricultural University\nER  - `,
  },
  {
    id: 'mafft2013', mod: 'phylo', tag: 'MAFFT 多序列比对',
    authors: 'Katoh K, Standley DM', year: '2013',
    title: 'MAFFT multiple sequence alignment software version 7: improvements in performance and usability',
    journal: 'Molecular Biology and Evolution, 30(4):772–780',
    doi: '10.1093/molbev/mst010',
    bibtex: `@article{Katoh2013MAFFT,\n  author  = {Katoh, Kazutaka and Standley, Daron M.},\n  title   = {MAFFT multiple sequence alignment software version 7: improvements in performance and usability},\n  journal = {Molecular Biology and Evolution},\n  year    = {2013},\n  volume  = {30},\n  number  = {4},\n  pages   = {772--780},\n  doi     = {10.1093/molbev/mst010}\n}`,
    ris: `TY  - JOUR\nAU  - Katoh, Kazutaka\nAU  - Standley, Daron M.\nPY  - 2013\nTI  - MAFFT multiple sequence alignment software version 7: improvements in performance and usability\nJO  - Molecular Biology and Evolution\nVL  - 30\nIS  - 4\nSP  - 772\nEP  - 780\nDO  - 10.1093/molbev/mst010\nER  - `,
  },
  {
    id: 'iqtree2020', mod: 'phylo', tag: 'IQ-TREE 2 建树',
    authors: 'Minh BQ, Schmidt HA, Chernomor O, Schrempf D, Woodhams MD, von Haeseler A, Lanfear R', year: '2020',
    title: 'IQ-TREE 2: New Models and Efficient Methods for Phylogenetic Inference in the Genomic Era',
    journal: 'Molecular Biology and Evolution, 37(5):1530–1534',
    doi: '10.1093/molbev/msaa015',
    bibtex: `@article{Minh2020IQTREE2,\n  author  = {Minh, Bui Quang and Schmidt, Heiko A. and Chernomor, Olga and Schrempf, Dominik and Woodhams, Michael D. and von Haeseler, Arndt and Lanfear, Robert},\n  title   = {IQ-TREE 2: New Models and Efficient Methods for Phylogenetic Inference in the Genomic Era},\n  journal = {Molecular Biology and Evolution},\n  year    = {2020},\n  volume  = {37},\n  number  = {5},\n  pages   = {1530--1534},\n  doi     = {10.1093/molbev/msaa015}\n}`,
    ris: `TY  - JOUR\nAU  - Minh, Bui Quang\nAU  - Schmidt, Heiko A.\nAU  - Chernomor, Olga\nAU  - Lanfear, Robert\nPY  - 2020\nTI  - IQ-TREE 2: New Models and Efficient Methods for Phylogenetic Inference in the Genomic Era\nJO  - Molecular Biology and Evolution\nVL  - 37\nIS  - 5\nSP  - 1530\nEP  - 1534\nDO  - 10.1093/molbev/msaa015\nER  - `,
  },
  {
    id: 'fasttree2010', mod: 'phylo', tag: 'FastTree 2 建树',
    authors: 'Price MN, Dehal PS, Arkin AP', year: '2010',
    title: 'FastTree 2 – Approximately Maximum-Likelihood Trees for Large Alignments',
    journal: 'PLoS ONE, 5(3):e9490',
    doi: '10.1371/journal.pone.0009490',
    bibtex: `@article{Price2010FastTree2,\n  author  = {Price, Morgan N. and Dehal, Paramvir S. and Arkin, Adam P.},\n  title   = {FastTree 2 -- Approximately Maximum-Likelihood Trees for Large Alignments},\n  journal = {PLoS ONE},\n  year    = {2010},\n  volume  = {5},\n  number  = {3},\n  pages   = {e9490},\n  doi     = {10.1371/journal.pone.0009490}\n}`,
    ris: `TY  - JOUR\nAU  - Price, Morgan N.\nAU  - Dehal, Paramvir S.\nAU  - Arkin, Adam P.\nPY  - 2010\nTI  - FastTree 2 -- Approximately Maximum-Likelihood Trees for Large Alignments\nJO  - PLoS ONE\nVL  - 5\nIS  - 3\nSP  - e9490\nDO  - 10.1371/journal.pone.0009490\nER  - `,
  },
  {
    id: 'tempest2016', mod: 'phylo', tag: '时钟回归 (Root-to-Tip)',
    authors: 'Rambaut A, Lam TT, Max Carvalho L, Pybus OG', year: '2016',
    title: 'Exploring the temporal structure of heterochronous sequences using TempEst',
    journal: 'Virus Evolution, 2(1):vew007',
    doi: '10.1093/ve/vew007',
    bibtex: `@article{Rambaut2016TempEst,\n  author  = {Rambaut, Andrew and Lam, Tommy T. and Max Carvalho, Luiz and Pybus, Oliver G.},\n  title   = {Exploring the temporal structure of heterochronous sequences using TempEst},\n  journal = {Virus Evolution},\n  year    = {2016},\n  volume  = {2},\n  number  = {1},\n  pages   = {vew007},\n  doi     = {10.1093/ve/vew007}\n}`,
    ris: `TY  - JOUR\nAU  - Rambaut, Andrew\nAU  - Lam, Tommy T.\nAU  - Pybus, Oliver G.\nPY  - 2016\nTI  - Exploring the temporal structure of heterochronous sequences using TempEst\nJO  - Virus Evolution\nVL  - 2\nIS  - 1\nSP  - vew007\nDO  - 10.1093/ve/vew007\nER  - `,
  },
  {
    id: 'treetime2018', mod: 'phylo', tag: 'TreeTime 分子钟定年',
    authors: 'Sagulenko P, Puller V, Neher RA', year: '2018',
    title: 'TreeTime: Maximum-likelihood phylodynamic analysis',
    journal: 'Virus Evolution, 4(1):vex042',
    doi: '10.1093/ve/vex042',
    bibtex: `@article{Sagulenko2018TreeTime,\n  author  = {Sagulenko, Pavel and Puller, Vadim and Neher, Richard A.},\n  title   = {TreeTime: Maximum-likelihood phylodynamic analysis},\n  journal = {Virus Evolution},\n  year    = {2018},\n  volume  = {4},\n  number  = {1},\n  pages   = {vex042},\n  doi     = {10.1093/ve/vex042}\n}`,
    ris: `TY  - JOUR\nAU  - Sagulenko, Pavel\nAU  - Puller, Vadim\nAU  - Neher, Richard A.\nPY  - 2018\nTI  - TreeTime: Maximum-likelihood phylodynamic analysis\nJO  - Virus Evolution\nVL  - 4\nIS  - 1\nSP  - vex042\nDO  - 10.1093/ve/vex042\nER  - `,
  },
  {
    id: 'lsd2016', mod: 'phylo', tag: 'LSD 最小二乘分子钟',
    authors: 'To TH, Jung M, Lycett S, Gascuel O', year: '2016',
    title: 'Fast Dating Using Least-Squares Criteria and Algorithms',
    journal: 'Systematic Biology, 65(1):82–97',
    doi: '10.1093/sysbio/syv068',
    bibtex: `@article{To2016LSD,\n  author  = {To, Thu-Hien and Jung, Matthieu and Lycett, Samantha and Gascuel, Olivier},\n  title   = {Fast Dating Using Least-Squares Criteria and Algorithms},\n  journal = {Systematic Biology},\n  year    = {2016},\n  volume  = {65},\n  number  = {1},\n  pages   = {82--97},\n  doi     = {10.1093/sysbio/syv068}\n}`,
    ris: `TY  - JOUR\nAU  - To, Thu-Hien\nAU  - Jung, Matthieu\nAU  - Lycett, Samantha\nAU  - Gascuel, Olivier\nPY  - 2016\nTI  - Fast Dating Using Least-Squares Criteria and Algorithms\nJO  - Systematic Biology\nVL  - 65\nIS  - 1\nSP  - 82\nEP  - 97\nDO  - 10.1093/sysbio/syv068\nER  - `,
  },
  {
    id: 'mrbayes2012', mod: 'phylo', tag: 'MrBayes 3.2 贝叶斯建树',
    authors: 'Ronquist F, Teslenko M, van der Mark P, Ayres DL, Darling A, Höhna S, Larget B, Liu L, Suchard MA, Huelsenbeck JP', year: '2012',
    title: 'MrBayes 3.2: Efficient Bayesian Phylogenetic Inference and Model Choice Across a Large Model Space',
    journal: 'Systematic Biology, 61(3):539–542',
    doi: '10.1093/sysbio/sys029',
    bibtex: `@article{Ronquist2012MrBayes,\n  author  = {Ronquist, Fredrik and Teslenko, Maxim and van der Mark, Paul and Ayres, Daniel L. and Darling, Aaron and H{\\"o}hna, Sebastian and Larget, Bret and Liu, Liang and Suchard, Marc A. and Huelsenbeck, John P.},\n  title   = {MrBayes 3.2: Efficient Bayesian Phylogenetic Inference and Model Choice Across a Large Model Space},\n  journal = {Systematic Biology},\n  year    = {2012},\n  volume  = {61},\n  number  = {3},\n  pages   = {539--542},\n  doi     = {10.1093/sysbio/sys029}\n}`,
    ris: `TY  - JOUR\nAU  - Ronquist, Fredrik\nAU  - Teslenko, Maxim\nAU  - Huelsenbeck, John P.\nPY  - 2012\nTI  - MrBayes 3.2: Efficient Bayesian Phylogenetic Inference and Model Choice Across a Large Model Space\nJO  - Systematic Biology\nVL  - 61\nIS  - 3\nSP  - 539\nEP  - 542\nDO  - 10.1093/sysbio/sys029\nER  - `,
  },
  {
    id: 'beast1_2018', mod: 'beast', tag: 'BEAST 1.10',
    authors: 'Suchard MA, Lemey P, Baele G, Ayres DL, Drummond AJ, Rambaut A', year: '2018',
    title: 'Bayesian phylogenetic and phylodynamic data integration using BEAST 1.10',
    journal: 'Virus Evolution, 4(1):vey016',
    doi: '10.1093/ve/vey016',
    bibtex: `@article{Suchard2018BEAST,\n  author  = {Suchard, Marc A. and Lemey, Philippe and Baele, Guy and Ayres, Daniel L. and Drummond, Alexei J. and Rambaut, Andrew},\n  title   = {Bayesian phylogenetic and phylodynamic data integration using BEAST 1.10},\n  journal = {Virus Evolution},\n  year    = {2018},\n  volume  = {4},\n  number  = {1},\n  pages   = {vey016},\n  doi     = {10.1093/ve/vey016}\n}`,
    ris: `TY  - JOUR\nAU  - Suchard, Marc A.\nAU  - Lemey, Philippe\nAU  - Rambaut, Andrew\nPY  - 2018\nTI  - Bayesian phylogenetic and phylodynamic data integration using BEAST 1.10\nJO  - Virus Evolution\nVL  - 4\nIS  - 1\nSP  - vey016\nDO  - 10.1093/ve/vey016\nER  - `,
  },
  {
    id: 'beast2_2019', mod: 'beast', tag: 'BEAST 2',
    authors: 'Bouckaert R, Vaughan TG, Barido-Sottani J, Duchêne S, Fourment M, Gavryushkina A, Heled J, Jones G, Kühnert D, De Maio N, Matschiner M, Mendes FK, Müller NF, Ogilvie HA, du Plessis L, Popinga A, Rambaut A, Rasmussen D, Siveroni I, Suchard MA, Wu CH, Xie D, Zhang C, Stadler T, Drummond AJ', year: '2019',
    title: 'BEAST 2.5: An advanced software platform for Bayesian evolutionary analysis',
    journal: 'PLoS Computational Biology, 15(4):e1006650',
    doi: '10.1371/journal.pcbi.1006650',
    bibtex: `@article{Bouckaert2019BEAST2,\n  author  = {Bouckaert, Remco and Vaughan, Timothy G. and Drummond, Alexei J.},\n  title   = {BEAST 2.5: An advanced software platform for Bayesian evolutionary analysis},\n  journal = {PLoS Computational Biology},\n  year    = {2019},\n  volume  = {15},\n  number  = {4},\n  pages   = {e1006650},\n  doi     = {10.1371/journal.pcbi.1006650}\n}`,
    ris: `TY  - JOUR\nAU  - Bouckaert, Remco\nAU  - Drummond, Alexei J.\nPY  - 2019\nTI  - BEAST 2.5: An advanced software platform for Bayesian evolutionary analysis\nJO  - PLoS Computational Biology\nVL  - 15\nIS  - 4\nSP  - e1006650\nDO  - 10.1371/journal.pcbi.1006650\nER  - `,
  },
  {
    id: 'lemey2014glm', mod: 'beast', tag: 'BEAST GLM 扩散因子',
    authors: 'Lemey P, Rambaut A, Bedford T, Faria N, Bielejec F, Baele G, Russell CA, Smith DJ, Pybus OG, Brockmann D, Suchard MA', year: '2014',
    title: 'Unifying Viral Genetics and Human Transportation Data to Predict the Global Transmission Dynamics of Human Influenza H3N2',
    journal: 'PLoS Pathogens, 10(2):e1003932',
    doi: '10.1371/journal.ppat.1003932',
    bibtex: `@article{Lemey2014GLM,\n  author  = {Lemey, Philippe and Rambaut, Andrew and Bedford, Trevor and Suchard, Marc A.},\n  title   = {Unifying Viral Genetics and Human Transportation Data to Predict the Global Transmission Dynamics of Human Influenza H3N2},\n  journal = {PLoS Pathogens},\n  year    = {2014},\n  volume  = {10},\n  number  = {2},\n  pages   = {e1003932},\n  doi     = {10.1371/journal.ppat.1003932}\n}`,
    ris: `TY  - JOUR\nAU  - Lemey, Philippe\nAU  - Rambaut, Andrew\nAU  - Suchard, Marc A.\nPY  - 2014\nTI  - Unifying Viral Genetics and Human Transportation Data to Predict the Global Transmission Dynamics of Human Influenza H3N2\nJO  - PLoS Pathogens\nVL  - 10\nIS  - 2\nSP  - e1003932\nDO  - 10.1371/journal.ppat.1003932\nER  - `,
  },
  {
    id: 'hyphy2020', mod: 'selection', tag: 'HyPhy 2.5 选择压力引擎',
    authors: 'Kosakovsky Pond SL, Poon AFY, Velazquez R, Weaver S, Hepler NL, Murrell B, Shank SD, Magalis BR, Bouvier D, Nekrutenko A, Wisotsky S, Spielman SJ, Frost SDW, Muse SV', year: '2020',
    title: 'HyPhy 2.5—A Customizable Platform for Evolutionary Hypothesis Testing Using Phylogenies',
    journal: 'Molecular Biology and Evolution, 37(1):295–299',
    doi: '10.1093/molbev/msz197',
    bibtex: `@article{KosakovskyPond2020HyPhy,\n  author  = {Kosakovsky Pond, Sergei L. and Poon, Art F. Y. and Velazquez, Ryan and Weaver, Steven and Hepler, N. Lance and Murrell, Ben and Shank, Stephen D. and Frost, Simon D. W. and Muse, Spencer V.},\n  title   = {HyPhy 2.5--A Customizable Platform for Evolutionary Hypothesis Testing Using Phylogenies},\n  journal = {Molecular Biology and Evolution},\n  year    = {2020},\n  volume  = {37},\n  number  = {1},\n  pages   = {295--299},\n  doi     = {10.1093/molbev/msz197}\n}`,
    ris: `TY  - JOUR\nAU  - Kosakovsky Pond, Sergei L.\nAU  - Poon, Art F. Y.\nAU  - Weaver, Steven\nAU  - Murrell, Ben\nAU  - Frost, Simon D. W.\nPY  - 2020\nTI  - HyPhy 2.5—A Customizable Platform for Evolutionary Hypothesis Testing Using Phylogenies\nJO  - Molecular Biology and Evolution\nVL  - 37\nIS  - 1\nSP  - 295\nEP  - 299\nDO  - 10.1093/molbev/msz197\nER  - `,
  },
  {
    id: 'meme2012', mod: 'selection', tag: 'MEME 偶发正选择',
    authors: 'Murrell B, Wertheim JO, Moola S, Weighill T, Scheffler K, Kosakovsky Pond SL', year: '2012',
    title: 'Detecting Individual Sites Subject to Episodic Diversifying Selection',
    journal: 'PLoS Genetics, 8(7):e1002764',
    doi: '10.1371/journal.pgen.1002764',
    bibtex: `@article{Murrell2012MEME,\n  author  = {Murrell, Ben and Wertheim, Joel O. and Moola, Sasha and Weighill, Thomas and Scheffler, Konrad and Kosakovsky Pond, Sergei L.},\n  title   = {Detecting Individual Sites Subject to Episodic Diversifying Selection},\n  journal = {PLoS Genetics},\n  year    = {2012},\n  volume  = {8},\n  number  = {7},\n  pages   = {e1002764},\n  doi     = {10.1371/journal.pgen.1002764}\n}`,
    ris: `TY  - JOUR\nAU  - Murrell, Ben\nAU  - Wertheim, Joel O.\nAU  - Kosakovsky Pond, Sergei L.\nPY  - 2012\nTI  - Detecting Individual Sites Subject to Episodic Diversifying Selection\nJO  - PLoS Genetics\nVL  - 8\nIS  - 7\nSP  - e1002764\nDO  - 10.1371/journal.pgen.1002764\nER  - `,
  },
  {
    id: 'fubar2013', mod: 'selection', tag: 'FUBAR 贝叶斯选择',
    authors: 'Murrell B, Moola S, Mabona A, Weighill T, Sheward D, Kosakovsky Pond SL, Scheffler K', year: '2013',
    title: 'FUBAR: A Fast, Unconstrained Bayesian AppRoximation for Inferring Selection',
    journal: 'Molecular Biology and Evolution, 30(5):1196–1205',
    doi: '10.1093/molbev/mst030',
    bibtex: `@article{Murrell2013FUBAR,\n  author  = {Murrell, Ben and Moola, Sasha and Mabona, Amandla and Weighill, Thomas and Sheward, Daniel and Kosakovsky Pond, Sergei L. and Scheffler, Konrad},\n  title   = {FUBAR: A Fast, Unconstrained Bayesian AppRoximation for Inferring Selection},\n  journal = {Molecular Biology and Evolution},\n  year    = {2013},\n  volume  = {30},\n  number  = {5},\n  pages   = {1196--1205},\n  doi     = {10.1093/molbev/mst030}\n}`,
    ris: `TY  - JOUR\nAU  - Murrell, Ben\nAU  - Moola, Sasha\nAU  - Kosakovsky Pond, Sergei L.\nAU  - Scheffler, Konrad\nPY  - 2013\nTI  - FUBAR: A Fast, Unconstrained Bayesian AppRoximation for Inferring Selection\nJO  - Molecular Biology and Evolution\nVL  - 30\nIS  - 5\nSP  - 1196\nEP  - 1205\nDO  - 10.1093/molbev/mst030\nER  - `,
  },
  {
    id: 'slac2005', mod: 'selection', tag: 'SLAC & FEL 持续性选择',
    authors: 'Kosakovsky Pond SL, Frost SDW', year: '2005',
    title: 'Not So Different After All: A Comparison of Methods for Detecting Amino Acid Sites Under Selection',
    journal: 'Molecular Biology and Evolution, 22(5):1208–1222',
    doi: '10.1093/molbev/msi105',
    bibtex: `@article{KosakovskyPond2005SLAC,\n  author  = {Kosakovsky Pond, Sergei L. and Frost, Simon D. W.},\n  title   = {Not So Different After All: A Comparison of Methods for Detecting Amino Acid Sites Under Selection},\n  journal = {Molecular Biology and Evolution},\n  year    = {2005},\n  volume  = {22},\n  number  = {5},\n  pages   = {1208--1222},\n  doi     = {10.1093/molbev/msi105}\n}`,
    ris: `TY  - JOUR\nAU  - Kosakovsky Pond, Sergei L.\nAU  - Frost, Simon D. W.\nPY  - 2005\nTI  - Not So Different After All: A Comparison of Methods for Detecting Amino Acid Sites Under Selection\nJO  - Molecular Biology and Evolution\nVL  - 22\nIS  - 5\nSP  - 1208\nEP  - 1222\nDO  - 10.1093/molbev/msi105\nER  - `,
  },
  {
    id: 'busted_absrel2015', mod: 'selection', tag: 'BUSTED & aBSREL 基因/分支偶发选择',
    authors: 'Murrell B et al. (2015, BUSTED); Smith MD et al. (2015, aBSREL)', year: '2015',
    title: 'Gene-Wide Identification of Episodic Selection (Mol Biol Evol 32:1365–1371); Less Is More: An Adaptive Branch-Site Random Effects Model for Efficient Detection of Episodic Diversifying Selection (Mol Biol Evol 32:1342–1353)',
    journal: 'Molecular Biology and Evolution, 32(5)',
    doi: '10.1093/molbev/msv035',
    bibtex: `@article{Murrell2015BUSTED,\n  author  = {Murrell, Ben and Weaver, Steven and Smith, Martin D. and Wertheim, Joel O. and Murrell, Sasha and Aylward, Anthony and Eren, Kemal and Pollner, Tristan and Martin, Darren P. and Smith, Davey M. and Scheffler, Konrad and Kosakovsky Pond, Sergei L.},\n  title   = {Gene-Wide Identification of Episodic Selection},\n  journal = {Molecular Biology and Evolution},\n  year    = {2015},\n  volume  = {32},\n  number  = {5},\n  pages   = {1365--1371},\n  doi     = {10.1093/molbev/msv035}\n}\n@article{Smith2015aBSREL,\n  author  = {Smith, Martin D. and Wertheim, Joel O. and Weaver, Steven and Murrell, Ben and Scheffler, Konrad and Kosakovsky Pond, Sergei L.},\n  title   = {Less Is More: An Adaptive Branch-Site Random Effects Model for Efficient Detection of Episodic Diversifying Selection},\n  journal = {Molecular Biology and Evolution},\n  year    = {2015},\n  volume  = {32},\n  number  = {5},\n  pages   = {1342--1353},\n  doi     = {10.1093/molbev/msv022}\n}`,
    ris: `TY  - JOUR\nAU  - Murrell, Ben\nAU  - Kosakovsky Pond, Sergei L.\nPY  - 2015\nTI  - Gene-Wide Identification of Episodic Selection\nJO  - Molecular Biology and Evolution\nVL  - 32\nIS  - 5\nSP  - 1365\nEP  - 1371\nDO  - 10.1093/molbev/msv035\nER  - \nTY  - JOUR\nAU  - Smith, Martin D.\nAU  - Wertheim, Joel O.\nAU  - Kosakovsky Pond, Sergei L.\nPY  - 2015\nTI  - Less Is More: An Adaptive Branch-Site Random Effects Model for Efficient Detection of Episodic Diversifying Selection\nJO  - Molecular Biology and Evolution\nVL  - 32\nIS  - 5\nSP  - 1342\nEP  - 1353\nDO  - 10.1093/molbev/msv022\nER  - `,
  },
  {
    id: 'neigojobori1986', mod: 'selection', tag: 'Nei-Gojobori dN/dS',
    authors: 'Nei M, Gojobori T', year: '1986',
    title: 'Simple methods for estimating the numbers of synonymous and nonsynonymous nucleotide substitutions',
    journal: 'Molecular Biology and Evolution, 3(5):418–426',
    doi: '10.1093/oxfordjournals.molbev.a040410',
    bibtex: `@article{Nei1986dNdS,\n  author  = {Nei, Masatoshi and Gojobori, Takashi},\n  title   = {Simple methods for estimating the numbers of synonymous and nonsynonymous nucleotide substitutions},\n  journal = {Molecular Biology and Evolution},\n  year    = {1986},\n  volume  = {3},\n  number  = {5},\n  pages   = {418--426},\n  doi     = {10.1093/oxfordjournals.molbev.a040410}\n}`,
    ris: `TY  - JOUR\nAU  - Nei, Masatoshi\nAU  - Gojobori, Takashi\nPY  - 1986\nTI  - Simple methods for estimating the numbers of synonymous and nonsynonymous nucleotide substitutions\nJO  - Molecular Biology and Evolution\nVL  - 3\nIS  - 5\nSP  - 418\nEP  - 426\nDO  - 10.1093/oxfordjournals.molbev.a040410\nER  - `,
  },
  {
    id: 'ggtree2017', mod: 'ggtree', tag: 'ggtree R 可视化',
    authors: 'Yu G, Smith DK, Zhu H, Guan Y, Lam TTY', year: '2017',
    title: 'ggtree: an R package for visualization and annotation of phylogenetic trees with their covariates and other associated data',
    journal: 'Methods in Ecology and Evolution, 8(1):28–36',
    doi: '10.1111/2041-210X.12628',
    bibtex: `@article{Yu2017ggtree,\n  author  = {Yu, Guangchuang and Smith, David K. and Zhu, Huachen and Guan, Yi and Lam, Tommy Tsan-Yuk},\n  title   = {ggtree: an R package for visualization and annotation of phylogenetic trees with their covariates and other associated data},\n  journal = {Methods in Ecology and Evolution},\n  year    = {2017},\n  volume  = {8},\n  number  = {1},\n  pages   = {28--36},\n  doi     = {10.1111/2041-210X.12628}\n}`,
    ris: `TY  - JOUR\nAU  - Yu, Guangchuang\nAU  - Smith, David K.\nAU  - Zhu, Huachen\nAU  - Guan, Yi\nAU  - Lam, Tommy Tsan-Yuk\nPY  - 2017\nTI  - ggtree: an R package for visualization and annotation of phylogenetic trees with their covariates and other associated data\nJO  - Methods in Ecology and Evolution\nVL  - 8\nIS  - 1\nSP  - 28\nEP  - 36\nDO  - 10.1111/2041-210X.12628\nER  - `,
  },
  {
    id: 'weblogo2004', mod: 'variation', tag: 'Sequence Logo 信息熵',
    authors: 'Crooks GE, Hon G, Chandonia JM, Brenner SE', year: '2004',
    title: 'WebLogo: A Sequence Logo Generator',
    journal: 'Genome Research, 14(6):1188–1190',
    doi: '10.1101/gr.849004',
    bibtex: `@article{Crooks2004WebLogo,\n  author  = {Crooks, Gavin E. and Hon, Gary and Chandonia, John-Marc and Brenner, Steven E.},\n  title   = {WebLogo: A Sequence Logo Generator},\n  journal = {Genome Research},\n  year    = {2004},\n  volume  = {14},\n  number  = {6},\n  pages   = {1188--1190},\n  doi     = {10.1101/gr.849004}\n}`,
    ris: `TY  - JOUR\nAU  - Crooks, Gavin E.\nAU  - Hon, Gary\nAU  - Chandonia, John-Marc\nAU  - Brenner, Steven E.\nPY  - 2004\nTI  - WebLogo: A Sequence Logo Generator\nJO  - Genome Research\nVL  - 14\nIS  - 6\nSP  - 1188\nEP  - 1190\nDO  - 10.1101/gr.849004\nER  - `,
  },
  {
    id: 'stevens2006', mod: 'structure', tag: 'H5 HA 晶体结构 (2FK0)',
    authors: 'Stevens J, Blixt O, Tumpey TM, Taubenberger JK, Paulson JC, Wilson IA', year: '2006',
    title: 'Structure and Receptor Specificity of the Hemagglutinin from an H5N1 Influenza Virus',
    journal: 'Science, 312(5772):404–410 (PDB: 2FK0)',
    doi: '10.1126/science.1124513',
    bibtex: `@article{Stevens2006H5HA,\n  author  = {Stevens, James and Blixt, Ola and Tumpey, Terrence M. and Taubenberger, Jeffery K. and Paulson, James C. and Wilson, Ian A.},\n  title   = {Structure and Receptor Specificity of the Hemagglutinin from an H5N1 Influenza Virus},\n  journal = {Science},\n  year    = {2006},\n  volume  = {312},\n  number  = {5772},\n  pages   = {404--410},\n  doi     = {10.1126/science.1124513}\n}`,
    ris: `TY  - JOUR\nAU  - Stevens, James\nAU  - Blixt, Ola\nAU  - Tumpey, Terrence M.\nAU  - Wilson, Ian A.\nPY  - 2006\nTI  - Structure and Receptor Specificity of the Hemagglutinin from an H5N1 Influenza Virus\nJO  - Science\nVL  - 312\nIS  - 5772\nSP  - 404\nEP  - 410\nDO  - 10.1126/science.1124513\nER  - `,
  },
  {
    id: 'pymol', mod: 'structure', tag: 'PyMOL 分子渲染',
    authors: 'Schrödinger, LLC', year: '2015',
    title: 'The PyMOL Molecular Graphics System, Version 2.x',
    journal: 'Schrödinger, LLC',
    doi: '',
    bibtex: `@misc{PyMOL,\n  author = {{Schr\\"odinger, LLC}},\n  title  = {The PyMOL Molecular Graphics System},\n  year   = {2015}\n}`,
    ris: `TY  - COMP\nAU  - Schrodinger, LLC\nPY  - 2015\nTI  - The PyMOL Molecular Graphics System\nER  - `,
  },
  {
    id: 'physchem_scales', mod: 'structure', tag: '理化标度 (KD / Grantham)',
    authors: 'Kyte J, Doolittle RF (1982); Grantham R (1974)', year: '1982',
    title: 'A simple method for displaying the hydropathic character of a protein (J Mol Biol 157:105–132); Amino acid difference formula to help explain protein evolution (Science 185:862–864)',
    journal: 'J Mol Biol (1982) & Science (1974)',
    doi: '10.1016/0022-2836(82)90515-0',
    bibtex: `@article{Kyte1982Hydropathy,\n  author  = {Kyte, Jack and Doolittle, Russell F.},\n  title   = {A simple method for displaying the hydropathic character of a protein},\n  journal = {Journal of Molecular Biology},\n  year    = {1982},\n  volume  = {157},\n  number  = {1},\n  pages   = {105--132},\n  doi     = {10.1016/0022-2836(82)90515-0}\n}\n@article{Grantham1974,\n  author  = {Grantham, R.},\n  title   = {Amino acid difference formula to help explain protein evolution},\n  journal = {Science},\n  year    = {1974},\n  volume  = {185},\n  number  = {4154},\n  pages   = {862--864},\n  doi     = {10.1126/science.185.4154.862}\n}`,
    ris: `TY  - JOUR\nAU  - Kyte, Jack\nAU  - Doolittle, Russell F.\nPY  - 1982\nTI  - A simple method for displaying the hydropathic character of a protein\nJO  - Journal of Molecular Biology\nVL  - 157\nSP  - 105\nEP  - 132\nDO  - 10.1016/0022-2836(82)90515-0\nER  - \nTY  - JOUR\nAU  - Grantham, R.\nPY  - 1974\nTI  - Amino acid difference formula to help explain protein evolution\nJO  - Science\nVL  - 185\nSP  - 862\nEP  - 864\nDO  - 10.1126/science.185.4154.862\nER  - `,
  },
  {
    id: 'smith2004', mod: 'antigenic', tag: '抗原制图核心算法',
    authors: 'Smith DJ, Lapedes AS, de Jong JC, Bestebroer TM, Rimmelzwaan GF, Osterhaus ADME, Fouchier RAM', year: '2004',
    title: 'Mapping the Antigenic and Genetic Evolution of Influenza Virus',
    journal: 'Science, 305(5682):371–376',
    doi: '10.1126/science.1097211',
    bibtex: `@article{Smith2004Antigenic,\n  author  = {Smith, Derek J. and Lapedes, Alan S. and de Jong, Jan C. and Bestebroer, Theo M. and Rimmelzwaan, Guus F. and Osterhaus, Albert D. M. E. and Fouchier, Ron A. M.},\n  title   = {Mapping the Antigenic and Genetic Evolution of Influenza Virus},\n  journal = {Science},\n  year    = {2004},\n  volume  = {305},\n  number  = {5682},\n  pages   = {371--376},\n  doi     = {10.1126/science.1097211}\n}`,
    ris: `TY  - JOUR\nAU  - Smith, Derek J.\nAU  - Lapedes, Alan S.\nAU  - Fouchier, Ron A. M.\nPY  - 2004\nTI  - Mapping the Antigenic and Genetic Evolution of Influenza Virus\nJO  - Science\nVL  - 305\nIS  - 5682\nSP  - 371\nEP  - 376\nDO  - 10.1126/science.1097211\nER  - `,
  },
  {
    id: 'racmacs', mod: 'antigenic', tag: 'Racmacs R 软件包',
    authors: 'Wilks SH', year: '2023',
    title: 'Racmacs: R Antigenic Cartography Macros',
    journal: 'CRAN / GitHub R Package (https://acorg.github.io/Racmacs/)',
    doi: '',
    bibtex: `@manual{WilksRacmacs,\n  author = {Wilks, Samuel H.},\n  title  = {Racmacs: R Antigenic Cartography Macros},\n  year   = {2023},\n  url    = {https://acorg.github.io/Racmacs/}\n}`,
    ris: `TY  - COMP\nAU  - Wilks, Samuel H.\nPY  - 2023\nTI  - Racmacs: R Antigenic Cartography Macros\nUR  - https://acorg.github.io/Racmacs/\nER  - `,
  },
];

function getSelectedCitations() {
  const checked = new Set(Array.from(document.querySelectorAll('#cite-module-checks input:checked')).map(i => i.value));
  return { checked, items: CITATION_DB.filter(c => checked.has(c.mod)) };
}

function renderCitationModal() {
  const { checked, items } = getSelectedCitations();
  $('cite-list-host').innerHTML = items.map((c, idx) => `
    <div class="cite-item">
      <span class="cite-tag">${c.tag}</span>
      <b>[${idx + 1}]</b> ${c.authors} (${c.year}). <i>${c.title}</i>. ${c.journal}.
      ${c.doi ? `<a href="https://doi.org/${c.doi}" target="_blank" rel="noopener">doi:${c.doi}</a>` : ''}
    </div>
  `).join('') || '<div style="color:var(--muted);padding:10px">请至少勾选一个分析模块。</div>';

  // Auto-generate clean ready-to-paste Materials & Methods paragraph
  const sentences = [];
  if (checked.has('platform')) {
    sentences.push('Integrated sequence, phylogenetic, structural, and antigenic analyses were performed using the CAU Influenza Workbench v1.0 (Animal Influenza Research Laboratory, China Agricultural University).');
  }
  if (checked.has('phylo')) {
    sentences.push('Multiple sequence alignment was performed with MAFFT v7 (Katoh & Standley, 2013), and phylogenetic trees were inferred using maximum-likelihood (IQ-TREE 2, Minh et al., 2020; FastTree 2, Price et al., 2010) or Bayesian inference (MrBayes 3.2, Ronquist et al., 2012). Temporal signal and time-scaled phylogenies were inferred using strict/relaxed molecular clocks in TreeTime (Sagulenko et al., 2018), tip-dated least-squares dating (To et al., 2016), and root-to-tip regression (Rambaut et al., 2016).');
  }
  if (checked.has('beast')) {
    sentences.push('Time-scaled maximum clade credibility (MCC) trees, 95% highest posterior density (HPD) intervals, Bayesian Skygrid population dynamics, BSSVS discrete trait transition Bayes factors, and generalized linear model (GLM) diffusion predictors from BEAST 1.10 / BEAST 2 outputs (Suchard et al., 2018; Bouckaert et al., 2019; Lemey et al., 2014) were summarized and visualized natively without Java dependencies.');
  }
  if (checked.has('selection')) {
    sentences.push('Site-level pervasive and episodic diversifying selection pressures were inferred in HyPhy 2.5 (Kosakovsky Pond et al., 2020) using MEME (Murrell et al., 2012), FUBAR (Murrell et al., 2013), FEL, and SLAC (Kosakovsky Pond & Frost, 2005), complemented by gene-wide BUSTED (Murrell et al., 2015) and branch-site aBSREL (Smith et al., 2015) tests; sites supported by at least two methods were prioritized as consensus positively selected sites.');
  }
  if (checked.has('ggtree')) {
    sentences.push('Phylogenetic trees and lineage annotations were visualized using ggtree (Yu et al., 2017).');
  }
  if (checked.has('variation')) {
    sentences.push('Per-site amino-acid variability, Shannon entropy, and information-content sequence logos were generated following the WebLogo formalism (Crooks et al., 2004).');
  }
  if (checked.has('structure')) {
    sentences.push('Substitutions were mapped onto the H5 hemagglutinin biological trimer structure (PDB ID: 2FK0; Stevens et al., 2006) using PyMOL (Schrödinger, LLC), and residue-level physicochemical shifts (Henderson–Hasselbalch net charge, Kyte–Doolittle hydropathy, and Grantham chemical distance) were quantified (Kyte & Doolittle, 1982; Grantham, 1974).');
  }
  if (checked.has('antigenic')) {
    sentences.push('Two- and three-dimensional antigenic cartography was conducted from cross-hemagglutination inhibition (HI) titers using multidimensional scaling as described by Smith et al. (2004) implemented in the R package Racmacs (Wilks, 2023), where 1 antigenic unit (AU) represents a 2-fold difference in HI titer.');
  }
  $('cite-methods-text').value = sentences.join(' ');
}

function copyText(txt, okMsg) {
  if (navigator.clipboard && navigator.clipboard.writeText) {
    navigator.clipboard.writeText(txt).then(() => toast(okMsg)).catch(() => {
      const ta = document.createElement('textarea'); ta.value = txt; document.body.appendChild(ta);
      ta.select(); document.execCommand('copy'); ta.remove(); toast(okMsg);
    });
  } else {
    const ta = document.createElement('textarea'); ta.value = txt; document.body.appendChild(ta);
    ta.select(); document.execCommand('copy'); ta.remove(); toast(okMsg);
  }
}

document.addEventListener('DOMContentLoaded', async () => {
  document.querySelectorAll('.nav-tab').forEach(btn => {
    btn.addEventListener('click', () => switchMainTab(btn.dataset.tab));
  });

  // Citation modal triggers & exports
  function openCite() { renderCitationModal(); $('dlg-cite').showModal(); }
  $('btn-cite-modal').addEventListener('click', openCite);
  $('btn-cite-footer').addEventListener('click', openCite);
  document.querySelectorAll('#cite-module-checks input').forEach(cb => cb.addEventListener('change', renderCitationModal));
  $('cite-btn-copy-methods').addEventListener('click', () => copyText($('cite-methods-text').value, '已复制英文 Materials & Methods 引用段落！'));
  $('cite-btn-copy-plain').addEventListener('click', () => {
    const { items } = getSelectedCitations();
    const txt = items.map((c, i) => `[${i + 1}] ${c.authors} (${c.year}). ${c.title}. ${c.journal}.${c.doi ? ' doi:' + c.doi : ''}`).join('\n');
    copyText(txt, `已复制 ${items.length} 条标准参考文献！`);
  });
  $('cite-btn-dl-bib').addEventListener('click', () => {
    const { items } = getSelectedCitations();
    downloadText(items.map(c => c.bibtex).join('\n\n') + '\n', 'CAU_Workbench_References.bib', 'application/x-bibtex;charset=utf-8');
    toast('已导出 BibTeX (.bib) 文献文件！');
  });
  $('cite-btn-dl-ris').addEventListener('click', () => {
    const { items } = getSelectedCitations();
    downloadText(items.map(c => c.ris).join('\n') + '\n', 'CAU_Workbench_References.ris', 'application/x-research-info-systems;charset=utf-8');
    toast('已导出 EndNote / Zotero (.ris) 文献文件！');
  });

  // Logo modal & upload
  $('btn-logo-modal').addEventListener('click', () => $('dlg-logos').showModal());
  ['cau', 'lab'].forEach(slot => {
    $('up-logo-' + slot).addEventListener('change', async (e) => {
      const file = e.target.files[0];
      if (!file) return;
      const fd = new FormData();
      fd.append('slot', slot);
      fd.append('file', file);
      try {
        const r = await apiForm('/api/logos/upload', fd);
        $(slot === 'cau' ? 'img-cau-logo' : 'img-lab-logo').src = r.url;
        toast('已更换并永久保存机构标识！');
      } catch (err) { toast(err.message, true); }
    });
  });

  // Workspace picker buttons
  async function pickWd() {
    toast('正在打开本机文件夹选择框...');
    const r = await apiJson('/api/workspace', { action: 'pick' });
    if (r.work_dir) {
      $('setup-workdir').value = r.work_dir;
      $('workdir-short').textContent = r.work_dir.split(/[\\/]/).filter(Boolean).pop() || '工作目录';
      $('btn-pick-workdir').title = `当前工作目录：${r.work_dir}`;
      toast(`已切换工作目录：${r.work_dir}`);
      refreshWorkspaceFiles();
    }
  }
  $('btn-pick-workdir').addEventListener('click', pickWd);
  $('setup-browse-wd').addEventListener('click', pickWd);
  $('setup-save-wd').addEventListener('click', async () => {
    const p = $('setup-workdir').value.trim();
    if (!p) return;
    const r = await apiJson('/api/workspace', { action: 'set', path: p });
    $('workdir-short').textContent = r.work_dir.split(/[\\/]/).filter(Boolean).pop();
    toast(`已切换工作目录：${r.work_dir}`);
    refreshWorkspaceFiles();
  });

  $('setup-save-cfg').addEventListener('click', async () => {
    try {
      await apiJson('/api/env/config', {
        python: $('setup-py-path').value.trim(),
        rscript: $('setup-r-path').value.trim(),
        wsl_distro: $('setup-wsl-distro').value.trim(),
      });
      await refreshEnv();
      toast('已保存本机软件路径配置！');
    } catch (err) { toast(err.message, true); }
  });

  async function installDep(target) {
    const logEl = $('setup-install-log');
    logEl.style.display = 'block';
    logEl.textContent = `正在安装 ${target} 依赖，请稍候...`;
    try {
      const r = await apiJson('/api/env/install', { target });
      logEl.textContent = r.log || '完成';
      toast(r.ok ? '依赖安装完成！' : '安装过程有警告，请查看下方日志', !r.ok);
      await refreshEnv();
    } catch (err) {
      logEl.textContent = err.message;
      toast(err.message, true);
    }
  }
  $('setup-install-py').addEventListener('click', () => installDep('python'));
  $('setup-install-r').addEventListener('click', () => installDep('r'));
  $('setup-refresh-env').addEventListener('click', refreshEnv);
  $('setup-refresh-files').addEventListener('click', refreshWorkspaceFiles);
  document.querySelectorAll('[data-copy-target]').forEach(btn => {
    btn.addEventListener('click', () => {
      const target = $(btn.dataset.copyTarget);
      if (target) copyText(target.textContent.trim(), '已复制安装命令到剪贴板！');
    });
  });

  await refreshEnv();
});
