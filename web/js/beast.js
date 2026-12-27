/* beast.js -- Zero-Java BEAST 1 & BEAST 2 Downstream Interactive Analyzer:
 *   1. MCC Time-Scaled Tree Beautifier (Calendar Time Axis, 95% HPD node bars, discrete/rate
 *      branch coloring, posterior badges, tMRCA + 95% HPD query, Rectangular & Fan layouts)
 *   2. GLM Diffusion Driver Plot (Lemey et al. 2014 dual-panel: Inclusion Probability / BF + Conditional Effect 95% HPD Forest Plot)
 *   3. Bayesian Skyline / Skygrid Population Trajectory + MCMC Posterior Density / ESS Table
 *   4. BSSVS Discrete Trait Transition Bayes Factor Matrix
 * All visualizations render as crisp standalone SVG with 1-click SVG / PNG / CSV export!
 */
(() => {
  const B = {
    tree: null,
    log: null,
    skyline: [],
    activeView: 'mcc',
    currentSvg: null,
    nodesById: {},
    highlightIds: new Set(),
    mrcaId: null,
    traitColors: {},
    zoom: 1.0,
    panX: 0,
    panY: 0,
    vbW: 946,
    vbH: 560,
  };

  function applyBeastViewBox() {
    if (!B.currentSvg || B.activeView !== 'mcc') return;
    const w = B.vbW / B.zoom;
    const h = B.vbH / B.zoom;
    const x = (B.vbW - w) / 2 - B.panX;
    const y = (B.vbH - h) / 2 - B.panY;
    B.currentSvg.setAttribute('viewBox', `${x.toFixed(1)} ${y.toFixed(1)} ${w.toFixed(1)} ${h.toFixed(1)}`);
  }

  const TRAIT_PAL = ['#006c66', '#b81d64', '#1f6fa8', '#d97706', '#4d9a2a', '#7c3aed', '#dc2626', '#0284c7', '#b5651d', '#0f766e'];

  function svgEl(tag, attrs = {}) {
    const el = document.createElementNS('http://www.w3.org/2000/svg', tag);
    for (const [k, v] of Object.entries(attrs)) el.setAttribute(k, v);
    return el;
  }

  function onTreeLoaded(data) {
    B.tree = data;
    B.nodesById = {};
    data.nodes.forEach(n => { B.nodesById[n.id] = n; });
    B.highlightIds.clear();
    B.mrcaId = null;

    $('be-empty').style.display = 'none';
    $('be-filename').textContent = `${data.source_name || 'MCC.tree'} [${data.beast_flavor}]`;
    $('be-latest-yr').value = data.latest_tip_date;

    const tips = data.nodes.filter(n => n.is_tip).map(n => n.name);
    $('be-tips-datalist').innerHTML = tips.map(t => `<option value="${t.replace(/"/g, '&quot;')}"></option>`).join('');

    // Populate branch color-by dropdown (all discovered discrete traits + rate!)
    const colSel = $('be-color-by');
    const opts = ['<option value="none">统一深青色</option>'];
    Object.keys(data.discrete_traits || {}).forEach(tr => {
      opts.push(`<option value="discrete:${tr}">离散性状：${tr}</option>`);
    });
    if (data.mean_rate !== null) opts.push('<option value="rate">进化速率热色 (Branch Rate)</option>');
    colSel.innerHTML = opts.join('');
    // Default color by first discrete trait (e.g. location) if available!
    const firstDiscrete = Object.keys(data.discrete_traits || {})[0];
    if (firstDiscrete) colSel.value = 'discrete:' + firstDiscrete;

    // Assign colors per trait state
    B.traitColors = {};
    Object.entries(data.discrete_traits || {}).forEach(([tr, vals]) => {
      vals.forEach((v, idx) => { B.traitColors[`${tr}:${v}`] = TRAIT_PAL[idx % TRAIT_PAL.length]; });
    });

    const hpdTxt = data.root_hpd_year ? `[${data.root_hpd_year[0]} – ${data.root_hpd_year[1]}]` : '—';
    $('be-summary-kv').innerHTML = `
      <span>识别版本</span><span>${data.beast_flavor}</span>
      <span>序列数 / 节点</span><span>${data.n_tips} / ${data.n_nodes}</span>
      <span>根部 tMRCA</span><span><b>${data.root_date} 年</b></span>
      <span>根部 95% HPD</span><span>${hpdTxt}</span>
      <span>平均进化速率</span><span>${data.mean_rate ? data.mean_rate.toExponential(2) + ' s/s/y' : '—'}</span>
    `;

    if (data.demo_log_attached && data.log_data) onLogLoaded(data.log_data);
    renderActiveBeastView();
  }

  function onLogLoaded(data) {
    B.log = data;
    if (data.skygrid && data.skygrid.length) B.skyline = data.skygrid;
    $('be-empty').style.display = 'none';
    $('be-log-status').textContent = `${data.beast_flavor} · 保留 ${data.n_kept_samples}/${data.n_total_samples} 样本 (Burn-in ${data.burnin_pct}%) · GLM因子 ${data.glm.length} · BSSVS ${data.bssvs.length}`;

    // Populate posterior parameter selector
    const pSel = $('be-param-select');
    const keys = Object.keys(data.densities || {});
    pSel.innerHTML = keys.map(k => `<option value="${k}">${k}</option>`).join('');

    renderActiveBeastView();
  }

  function renderActiveBeastView() {
    const host = $('be-svg-host');
    const tblHost = $('be-table-host');
    host.innerHTML = '';
    tblHost.innerHTML = '';

    if (B.activeView === 'mcc') {
      if (!B.tree) { host.innerHTML = '<div class="empty-hint">请上传 BEAST 1/2 MCC 树文件（.tree/.nex）或点击「载入 BEAST 示例」</div>'; return; }
      B.currentSvg = buildBeastMccSvg();
      host.appendChild(B.currentSvg);
      applyBeastViewBox();
    } else if (B.activeView === 'glm') {
      if (!B.log || !B.log.glm.length) {
        host.innerHTML = '<div class="empty-hint">未检测到 GLM 协变量列（BEAST 1 <code>*glmCoefficients*</code> 或 BEAST 2 <code>*b_glm*</code>）。请上传 BEAST GLM .log 文件或点击「载入 BEAST 示例」。</div>';
        return;
      }
      B.currentSvg = buildBeastGlmSvg();
      host.appendChild(B.currentSvg);
      tblHost.innerHTML = buildGlmTableHtml(B.log.glm);
    } else if (B.activeView === 'skyline') {
      if (!B.skyline.length && !B.log) {
        host.innerHTML = '<div class="empty-hint">请上传 BEAST Skygrid .log 文件或 Tracer 导出的天际线表格 (.tsv)，或点击「载入 BEAST 示例」。</div>';
        return;
      }
      if (B.skyline.length) {
        B.currentSvg = buildSkylineSvg();
        host.appendChild(B.currentSvg);
      }
      if (B.log) {
        const densSvg = buildPosteriorDensitySvg();
        if (densSvg) {
          host.appendChild(densSvg);
          if (!B.skyline.length) B.currentSvg = densSvg;
        }
        tblHost.innerHTML = buildEssTableHtml(B.log.params);
      }
    } else if (B.activeView === 'bssvs') {
      if (!B.log || !B.log.bssvs.length) {
        host.innerHTML = '<div class="empty-hint">未检测到 BSSVS 离散迁移指示列（<code>*indicators*</code>）。请上传含离散性状 BSSVS 的 .log 文件或点击「载入 BEAST 示例」。</div>';
        return;
      }
      B.currentSvg = buildBssvsHeatmapSvg();
      host.appendChild(B.currentSvg);
      tblHost.innerHTML = buildBssvsTableHtml(B.log.bssvs);
    }
  }

  // ============================================================================
  // VIEW 1: Publication-Grade BEAST MCC Time-Scaled Tree SVG (with 95% HPD bars!)
  // ============================================================================
  function buildBeastMccSvg() {
    const nodes = B.tree.nodes;
    const showHpd = $('be-show-hpd').checked;
    const hpdCol = $('be-hpd-color').value;
    const showPost = $('be-show-post').checked;
    const postThr = parseFloat($('be-post-thr').value);
    const showNodeYr = $('be-show-node-yr').checked;
    const showZebra = $('be-show-zebra').checked;
    const bw = parseFloat($('be-branch-w').value);
    const fs = parseFloat($('be-font-sz').value);
    const colorBy = $('be-color-by').value;

    const orderedTips = [];
    (function walk(nid) {
      const nd = B.nodesById[nid];
      if (nd.is_tip) orderedTips.push(nd);
      else nd.children.forEach(walk);
    })(0);

    const nTips = orderedTips.length;
    const rowStep = Math.max(15, Math.min(30, 560 / Math.max(nTips, 1)));
    const padL = 56, padT = 32, padB = 58, padR = 230;
    const plotW = 660;
    const plotH = Math.max(440, nTips * rowStep);
    const W = padL + plotW + padR;
    const H = padT + plotH + padB;

    const allDates = nodes.map(n => n.est_date);
    nodes.forEach(n => { if (n.hpd_year) { allDates.push(n.hpd_year[0]); allDates.push(n.hpd_year[1]); } });
    const minYr = Math.floor(Math.min(...allDates)) - 0.3;
    const maxYr = Math.ceil(Math.max(...allDates) * 2) / 2 + 0.1;
    const spanYr = Math.max(0.5, maxYr - minYr);

    const sx = yr => padL + ((yr - minYr) / spanYr) * plotW;
    const coords = {};
    orderedTips.forEach((t, idx) => { coords[t.id] = { x: sx(t.est_date), y: padT + (idx + 0.5) * rowStep }; });
    (function calcY(nid) {
      const nd = B.nodesById[nid];
      if (!nd.is_tip) {
        const ys = nd.children.map(calcY);
        coords[nid] = { x: sx(nd.est_date), y: (Math.min(...ys) + Math.max(...ys)) / 2 };
      }
      return coords[nid].y;
    })(0);

    // Rate range for continuous coloring
    const rates = nodes.map(n => n.rate).filter(r => r !== null);
    const rMin = rates.length ? Math.min(...rates) : 0;
    const rMax = rates.length ? Math.max(...rates) : 1;

    function branchColor(nd) {
      if (B.highlightIds.has(nd.id)) return '#dc2626';
      if (colorBy.startsWith('discrete:')) {
        const tr = colorBy.slice(9);
        const val = nd.traits?.[tr];
        if (val !== undefined) return B.traitColors[`${tr}:${val}`] || '#006c66';
      } else if (colorBy === 'rate' && nd.rate !== null) {
        const t = (nd.rate - rMin) / Math.max(1e-9, rMax - rMin);
        const r = Math.round(30 + 205 * t), g = Math.round(110 - 65 * t), b = Math.round(175 - 140 * t);
        return `rgb(${r},${g},${b})`;
      }
      return '#1f4e5f';
    }

    const svg = svgEl('svg', { viewBox: `0 0 ${W} ${H}`, style: 'width:100%;height:auto;min-height:480px;cursor:grab;user-select:none' });
    B.vbW = W; B.vbH = H;
    svg.appendChild(svgEl('rect', { x: 0, y: 0, width: W, height: H, fill: '#ffffff' }));

    // Adaptive non-overlapping Calendar Time Axis Zebra Bands & Gridlines (Nature / Science BEAST style!)
    const niceSteps = [0.25, 0.5, 1, 2, 5, 10, 20, 50, 100];
    const step = niceSteps.find(st => (st / spanYr) * plotW >= 54) || 100;
    const yrFirst = Math.ceil(minYr / step) * step;
    let bIdx = 0;
    for (let yr = yrFirst; yr <= maxYr + 1e-6; yr = Math.round((yr + step) * 1000) / 1000) {
      const x0 = sx(yr), x1 = sx(Math.min(maxYr, yr + step));
      if (showZebra && bIdx % 2 === 0) {
        svg.appendChild(svgEl('rect', { x: x0, y: padT - 6, width: Math.max(0, x1 - x0), height: plotH + 10, fill: '#f4f8f9' }));
      }
      bIdx++;
      svg.appendChild(svgEl('line', { x1: x0, y1: padT - 6, x2: x0, y2: padT + plotH + 6, stroke: '#dce5ea', 'stroke-width': 0.9 }));
      const tl = svgEl('text', { x: x0, y: padT + plotH + 22, 'text-anchor': 'middle', 'font-size': 11, 'font-weight': 600, fill: '#334155', 'font-family': 'Arial' });
      tl.textContent = Number.isInteger(step) ? String(Math.round(yr)) : yr.toFixed(1);
      svg.appendChild(tl);
    }
    svg.appendChild(svgEl('line', { x1: padL, y1: padT + plotH + 6, x2: padL + plotW, y2: padT + plotH + 6, stroke: '#334155', 'stroke-width': 1.2 }));
    const xTitle = svgEl('text', { x: padL + plotW / 2, y: H - 10, 'text-anchor': 'middle', 'font-size': 12, 'font-weight': 700, fill: '#0f172a', 'font-family': 'Microsoft YaHei, Arial' });
    xTitle.textContent = 'Calendar Time (Year)';
    svg.appendChild(xTitle);

    // 95% HPD Bars (drawn cleanly behind branches/dots!)
    const gHpd = svgEl('g');
    const gBranches = svgEl('g');
    const gNodes = svgEl('g');
    svg.appendChild(gHpd);
    svg.appendChild(gBranches);
    svg.appendChild(gNodes);

    if (showHpd) {
      nodes.filter(n => !n.is_tip && n.hpd_year).forEach(n => {
        if (n.posterior !== null && n.posterior < postThr * 0.8 && n.id !== 0) return;
        const c = coords[n.id];
        const hx0 = sx(n.hpd_year[0]), hx1 = sx(n.hpd_year[1]);
        gHpd.appendChild(svgEl('rect', {
          x: Math.min(hx0, hx1), y: c.y - 3.6, width: Math.max(2, Math.abs(hx1 - hx0)), height: 7.2,
          rx: 3.5, fill: hpdCol, 'fill-opacity': 0.38, stroke: hpdCol, 'stroke-opacity': 0.65, 'stroke-width': 0.6,
        }));
      });
    }

    // Orthogonal Time-Scaled Branches
    nodes.forEach(n => {
      if (n.parent === null) return;
      const p = coords[n.parent], c = coords[n.id];
      const col = branchColor(n);
      gBranches.appendChild(svgEl('path', {
        d: `M${p.x.toFixed(1)},${p.y.toFixed(1)} V${c.y.toFixed(1)} H${c.x.toFixed(1)}`,
        fill: 'none', stroke: col, 'stroke-width': B.highlightIds.has(n.id) ? bw * 1.9 : bw, 'stroke-linecap': 'round',
      }));
    });

    // Nodes, Posterior badges, HPD hover tooltips & Tip Labels
    nodes.forEach(n => {
      const c = coords[n.id];
      const col = branchColor(n);
      if (n.is_tip) {
        const dot = svgEl('circle', { cx: c.x, cy: c.y, r: 3.3, fill: col, stroke: '#0f172a', 'stroke-width': 0.7, style: 'cursor:pointer' });
        const trTxt = Object.entries(n.traits || {}).map(([k, v]) => `${k}: ${v}`).join(' · ');
        dot.addEventListener('mouseenter', e => showTip(e, `${n.name}\n时间: ${n.est_date} 年\n速率: ${n.rate ?? '—'}\n${trTxt}`));
        dot.addEventListener('mouseleave', hideTip);
        dot.addEventListener('click', () => { $('be-q-tip1').value = n.name; });
        gNodes.appendChild(dot);

        const tl = svgEl('text', { x: c.x + 7, y: c.y + fs * 0.35, 'font-size': fs, 'font-weight': B.highlightIds.has(n.id) ? 700 : 400, fill: B.highlightIds.has(n.id) ? '#b91c1c' : '#1e293b', 'font-family': 'Arial, Microsoft YaHei' });
        tl.textContent = n.name;
        gNodes.appendChild(tl);
      } else {
        const hiP = n.posterior !== null && n.posterior >= postThr;
        const isMrca = n.id === B.mrcaId;
        const r = isMrca ? 6 : (showPost && hiP ? 3.5 : 2.0);
        const dot = svgEl('circle', {
          cx: c.x, cy: c.y, r, fill: isMrca ? '#dc2626' : (showPost && hiP ? '#0f172a' : 'transparent'),
          stroke: (isMrca || (showPost && hiP)) ? '#ffffff' : 'none', 'stroke-width': 0.9, style: 'cursor:pointer',
        });
        const hit = svgEl('circle', { cx: c.x, cy: c.y, r: 6, fill: 'transparent', style: 'cursor:pointer' });
        const hpdS = n.hpd_year ? `[${n.hpd_year[0]} – ${n.hpd_year[1]}]` : '—';
        const trS = Object.entries(n.traits || {}).map(([k, v]) => `${k}: ${v}${n.trait_probs?.[k] ? ` (${(n.trait_probs[k]*100).toFixed(0)}%)` : ''}`).join('\n');
        hit.addEventListener('mouseenter', e => showTip(e, `节点 #${n.id} (${n.tip_count} 株)\ntMRCA: ${n.est_date} 年\n95% HPD: ${hpdS}\nPosterior: ${n.posterior ?? '—'}\n速率: ${n.rate ?? '—'}\n${trS}`));
        hit.addEventListener('mouseleave', hideTip);
        gNodes.appendChild(dot);
        gNodes.appendChild(hit);

        if (showNodeYr && (hiP || n.id === 0)) {
          const yt = svgEl('text', { x: c.x - 5, y: c.y - 5, 'text-anchor': 'end', 'font-size': Math.max(8, fs - 1.5), 'font-weight': 600, fill: '#006c66', 'font-family': 'Arial' });
          yt.textContent = `${n.est_date.toFixed(1)}`;
          gNodes.appendChild(yt);
        } else if (showPost && hiP) {
          const pt = svgEl('text', { x: c.x - 5, y: c.y - 4, 'text-anchor': 'end', 'font-size': Math.max(7.5, fs - 2), fill: '#475569', 'font-family': 'Arial' });
          pt.textContent = n.posterior.toFixed(2);
          gNodes.appendChild(pt);
        }
      }
    });

    // Trait Legend Box (upper-left clean!)
    if (colorBy.startsWith('discrete:')) {
      const tr = colorBy.slice(9);
      const vals = B.tree.discrete_traits[tr] || [];
      if (vals.length) {
        const bwL = 138, bhL = vals.length * 18 + 24;
        svg.appendChild(svgEl('rect', { x: padL + 8, y: padT + 4, width: bwL, height: bhL, rx: 4, fill: '#ffffff', 'fill-opacity': 0.92, stroke: '#cbd5e1' }));
        const lt = svgEl('text', { x: padL + 16, y: padT + 19, 'font-size': 10.5, 'font-weight': 700, fill: '#0f172a' });
        lt.textContent = tr;
        svg.appendChild(lt);
        vals.forEach((v, idx) => {
          const ly = padT + 33 + idx * 18;
          svg.appendChild(svgEl('line', { x1: padL + 16, y1: ly, x2: padL + 34, y2: ly, stroke: B.traitColors[`${tr}:${v}`], 'stroke-width': 3 }));
          const t = svgEl('text', { x: padL + 40, y: ly + 3.5, 'font-size': 10.2, fill: '#334155', 'font-family': 'Arial' });
          t.textContent = v;
          svg.appendChild(t);
        });
      }
    }
    return svg;
  }

  // ============================================================================
  // VIEW 2: BEAST GLM Diffusion Driver Dual Plot (Lemey et al. 2014 style!)
  // ============================================================================
  function buildBeastGlmSvg() {
    const rows = B.log.glm;
    const rowH = 34;
    const padL = 175, padT = 46, padB = 48, gap = 36, padR = 32;
    const w1 = 270, w2 = 310;
    const plotH = Math.max(220, rows.length * rowH);
    const W = padL + w1 + gap + w2 + padR;
    const H = padT + plotH + padB;

    const svg = svgEl('svg', { viewBox: `0 0 ${W} ${H}`, width: W, height: H });
    svg.appendChild(svgEl('rect', { x: 0, y: 0, width: W, height: H, fill: '#ffffff' }));

    // Panel A: Inclusion Probability (PIP) + Bayes Factor thresholds
    const tA = svgEl('text', { x: padL + w1 / 2, y: 22, 'text-anchor': 'middle', 'font-size': 12.5, 'font-weight': 700, fill: '#0f172a', 'font-family': 'Microsoft YaHei, Arial' });
    tA.textContent = 'A. 后验包含概率 (PIP) 与 Bayes Factor';
    svg.appendChild(tA);

    const tB = svgEl('text', { x: padL + w1 + gap + w2 / 2, y: 22, 'text-anchor': 'middle', 'font-size': 12.5, 'font-weight': 700, fill: '#0f172a', 'font-family': 'Microsoft YaHei, Arial' });
    tB.textContent = 'B. 条件效应量 β | δ=1 (95% HPD)';
    svg.appendChild(tB);

    const sxA = v => padL + v * w1;
    // BF threshold lines on PIP axis using prior_q
    const q = rows[0]?.prior_q || 0.1;
    const po = q / (1 - q);
    [[3, 'BF=3', '#94a3b8'], [10, 'BF=10', '#d97706'], [100, 'BF=100', '#dc2626']].forEach(([bfV, lbl, col]) => {
      const pipThr = (bfV * po) / (1 + bfV * po);
      const gx = sxA(pipThr);
      svg.appendChild(svgEl('line', { x1: gx, y1: padT, x2: gx, y2: padT + plotH, stroke: col, 'stroke-width': 1, 'stroke-dasharray': '4,3' }));
      const l = svgEl('text', { x: gx, y: padT - 5, 'text-anchor': 'middle', 'font-size': 9.5, 'font-weight': 700, fill: col });
      l.textContent = lbl;
      svg.appendChild(l);
    });

    // Panel B range (symmetric around 0)
    const maxAbsB = Math.max(1.5, ...rows.map(r => Math.max(Math.abs(r.cond_hpd_lo), Math.abs(r.cond_hpd_hi)))) * 1.12;
    const x2Base = padL + w1 + gap;
    const sxB = v => x2Base + ((v + maxAbsB) / (2 * maxAbsB)) * w2;
    svg.appendChild(svgEl('line', { x1: sxB(0), y1: padT, x2: sxB(0), y2: padT + plotH, stroke: '#475569', 'stroke-width': 1.1, 'stroke-dasharray': '4,3' }));

    rows.forEach((r, idx) => {
      const cy = padT + (idx + 0.5) * rowH;
      if (idx % 2 === 0) {
        svg.appendChild(svgEl('rect', { x: padL, y: padT + idx * rowH, width: w1, height: rowH, fill: '#f8fbfb' }));
        svg.appendChild(svgEl('rect', { x: x2Base, y: padT + idx * rowH, width: w2, height: rowH, fill: '#f8fbfb' }));
      }
      const lbl = svgEl('text', { x: padL - 10, y: cy + 4, 'text-anchor': 'end', 'font-size': 11.5, 'font-weight': r.bf >= 10 ? 700 : 500, fill: '#0f172a', 'font-family': 'Arial' });
      lbl.textContent = r.predictor;
      svg.appendChild(lbl);

      // PIP Bar
      const col = r.bf >= 100 ? '#b91c1c' : (r.bf >= 10 ? '#006c66' : (r.bf >= 3 ? '#d97706' : '#94a3b8'));
      const bar = svgEl('rect', { x: padL, y: cy - 9, width: Math.max(2, r.pip * w1), height: 18, rx: 2, fill: col, style: 'cursor:pointer' });
      bar.addEventListener('mouseenter', e => showTip(e, `${r.predictor}\nPIP: ${r.pip} · BF: ${r.bf} (${r.support_tier})\n条件效应量 β: ${r.cond_median} [${r.cond_hpd_lo}, ${r.cond_hpd_hi}]`));
      bar.addEventListener('mouseleave', hideTip);
      svg.appendChild(bar);

      // Conditional Effect Forest Plot (95% HPD whisker + median dot)
      const xLo = sxB(r.cond_hpd_lo), xHi = sxB(r.cond_hpd_hi), xMed = sxB(r.cond_median);
      const effCol = r.bf < 3 ? '#94a3b8' : (r.cond_median >= 0 ? '#006c66' : '#b81d64');
      svg.appendChild(svgEl('line', { x1: xLo, y1: cy, x2: xHi, y2: cy, stroke: effCol, 'stroke-width': 2.2 }));
      svg.appendChild(svgEl('circle', { cx: xMed, cy, r: r.bf >= 10 ? 5.2 : 3.8, fill: effCol, stroke: '#ffffff', 'stroke-width': 1 }));
    });

    // Axes & ticks
    [0, 0.25, 0.5, 0.75, 1.0].forEach(t => {
      const gx = sxA(t);
      svg.appendChild(svgEl('line', { x1: gx, y1: padT + plotH, x2: gx, y2: padT + plotH + 4, stroke: '#334155' }));
      const tl = svgEl('text', { x: gx, y: padT + plotH + 17, 'text-anchor': 'middle', 'font-size': 10.5, fill: '#334155' });
      tl.textContent = t.toFixed(2);
      svg.appendChild(tl);
    });
    const stepB = maxAbsB > 3 ? 1 : 0.5;
    for (let v = -Math.floor(maxAbsB); v <= Math.floor(maxAbsB); v += stepB) {
      const gx = sxB(v);
      svg.appendChild(svgEl('line', { x1: gx, y1: padT + plotH, x2: gx, y2: padT + plotH + 4, stroke: '#334155' }));
      const tl = svgEl('text', { x: gx, y: padT + plotH + 17, 'text-anchor': 'middle', 'font-size': 10.5, fill: '#334155' });
      tl.textContent = v.toFixed(1);
      svg.appendChild(tl);
    }
    svg.appendChild(svgEl('rect', { x: padL, y: padT, width: w1, height: plotH, fill: 'none', stroke: '#334155', 'stroke-width': 1 }));
    svg.appendChild(svgEl('rect', { x: x2Base, y: padT, width: w2, height: plotH, fill: 'none', stroke: '#334155', 'stroke-width': 1 }));
    return svg;
  }

  function buildGlmTableHtml(rows) {
    return `<h4 style="font-size:13px;margin:12px 0 6px">BEAST GLM 驱动因子统计表（Lemey et al. 2014 贝叶斯因子）</h4>
      <table class="data-tbl"><thead><tr><th>驱动因子 (Predictor)</th><th>包含概率 (PIP)</th><th>Bayes Factor</th><th>支持强度</th><th>条件效应中位数 (β|δ=1)</th><th>95% HPD 区间</th></tr></thead>
      <tbody>${rows.map(r => `<tr><td><b>${r.predictor}</b></td><td>${r.pip}</td><td><b>${r.bf}</b></td><td>${r.support_tier}</td><td>${r.cond_median}</td><td>[${r.cond_hpd_lo}, ${r.cond_hpd_hi}]</td></tr>`).join('')}</tbody></table>`;
  }

  // ============================================================================
  // VIEW 3: Bayesian Skyline / Skygrid Trajectory & Posterior Density Plot
  // ============================================================================
  function buildSkylineSvg() {
    const rows = B.skyline;
    const W = 780, H = 310, padL = 68, padR = 26, padT = 36, padB = 46;
    const pW = W - padL - padR, pH = H - padT - padB;
    const ts = rows.map(r => r.time);
    const tMin = Math.min(...ts), tMax = Math.max(...ts);
    const logVals = rows.flatMap(r => [r.median, r.hpd_lo, r.hpd_hi]).filter(v => v && v > 0).map(v => Math.log10(v));
    const yMin = Math.floor(Math.min(...logVals) * 2) / 2 - 0.2;
    const yMax = Math.ceil(Math.max(...logVals) * 2) / 2 + 0.2;

    const sx = t => padL + ((t - tMin) / Math.max(1e-4, tMax - tMin)) * pW;
    const sy = v => padT + pH - ((Math.log10(Math.max(1e-5, v)) - yMin) / Math.max(0.2, yMax - yMin)) * pH;

    const svg = svgEl('svg', { viewBox: `0 0 ${W} ${H}`, width: W, height: H });
    svg.appendChild(svgEl('rect', { x: 0, y: 0, width: W, height: H, fill: '#ffffff' }));

    const title = svgEl('text', { x: padL, y: 22, 'font-size': 13, 'font-weight': 700, fill: '#0f172a', 'font-family': 'Microsoft YaHei, Arial' });
    title.textContent = 'Bayesian Skygrid / Skyline 有效种群规模动态 (Ne·τ 及其 95% HPD)';
    svg.appendChild(title);

    // 95% HPD shaded polygon
    const topPts = rows.map(r => `${sx(r.time).toFixed(1)},${sy(r.hpd_hi ?? r.median).toFixed(1)}`);
    const botPts = [...rows].reverse().map(r => `${sx(r.time).toFixed(1)},${sy(r.hpd_lo ?? r.median).toFixed(1)}`);
    svg.appendChild(svgEl('polygon', { points: [...topPts, ...botPts].join(' '), fill: '#006c66', 'fill-opacity': 0.18, stroke: 'none' }));

    // Median curve
    const medPts = rows.map(r => `${sx(r.time).toFixed(1)},${sy(r.median).toFixed(1)}`).join(' ');
    svg.appendChild(svgEl('polyline', { points: medPts, fill: 'none', stroke: '#006c66', 'stroke-width': 2.5 }));

    rows.forEach(r => {
      const dot = svgEl('circle', { cx: sx(r.time), cy: sy(r.median), r: 3.2, fill: '#006c66', style: 'cursor:pointer' });
      dot.addEventListener('mouseenter', e => showTip(e, `年份: ${r.time}\n中位 Ne·τ: ${r.median}\n95% HPD: [${r.hpd_lo}, ${r.hpd_hi}]`));
      dot.addEventListener('mouseleave', hideTip);
      svg.appendChild(dot);
    });

    svg.appendChild(svgEl('rect', { x: padL, y: padT, width: pW, height: pH, fill: 'none', stroke: '#334155', 'stroke-width': 1.1 }));
    for (let yr = Math.ceil(tMin); yr <= Math.floor(tMax); yr++) {
      const gx = sx(yr);
      svg.appendChild(svgEl('line', { x1: gx, y1: padT + pH, x2: gx, y2: padT + pH + 5, stroke: '#334155' }));
      const tl = svgEl('text', { x: gx, y: padT + pH + 18, 'text-anchor': 'middle', 'font-size': 10.5, fill: '#334155' });
      tl.textContent = String(yr);
      svg.appendChild(tl);
    }
    for (let ly = Math.ceil(yMin); ly <= Math.floor(yMax); ly++) {
      const gy = padT + pH - ((ly - yMin) / (yMax - yMin)) * pH;
      svg.appendChild(svgEl('line', { x1: padL - 5, y1: gy, x2: padL + pW, y2: gy, stroke: '#e2e8f0', 'stroke-dasharray': '3,3' }));
      const tl = svgEl('text', { x: padL - 9, y: gy + 4, 'text-anchor': 'end', 'font-size': 10.5, fill: '#334155' });
      tl.textContent = `10^${ly}`;
      svg.appendChild(tl);
    }
    const xl = svgEl('text', { x: padL + pW / 2, y: H - 8, 'text-anchor': 'middle', 'font-size': 11.5, 'font-weight': 700, fill: '#0f172a' });
    xl.textContent = 'Time (Year)';
    svg.appendChild(xl);
    return svg;
  }

  function buildPosteriorDensitySvg() {
    const pname = $('be-param-select').value;
    const dens = B.log?.densities?.[pname];
    const stat = B.log?.params?.find(p => p.param === pname);
    if (!dens || !dens.xs.length) return null;
    const W = 780, H = 220, padL = 62, padR = 26, padT = 34, padB = 38;
    const pW = W - padL - padR, pH = H - padT - padB;
    const x0 = Math.min(...dens.xs), x1 = Math.max(...dens.xs);
    const yMax = Math.max(...dens.ys) * 1.15;
    const sx = v => padL + ((v - x0) / Math.max(1e-9, x1 - x0)) * pW;
    const sy = v => padT + pH - (v / Math.max(1e-9, yMax)) * pH;

    const svg = svgEl('svg', { viewBox: `0 0 ${W} ${H}`, width: W, height: H, style: 'margin-top:10px' });
    svg.appendChild(svgEl('rect', { x: 0, y: 0, width: W, height: H, fill: '#ffffff' }));
    const title = svgEl('text', { x: padL, y: 20, 'font-size': 12.5, 'font-weight': 700, fill: '#0f172a' });
    title.textContent = `后验密度分布：${pname}（Median = ${stat?.median} · 95% HPD = [${stat?.hpd_lo}, ${stat?.hpd_hi}] · ESS = ${stat?.ess}）`;
    svg.appendChild(title);

    if (stat && stat.hpd_lo !== null) {
      svg.appendChild(svgEl('rect', { x: sx(stat.hpd_lo), y: padT, width: Math.max(2, sx(stat.hpd_hi) - sx(stat.hpd_lo)), height: pH, fill: '#006c66', 'fill-opacity': 0.14 }));
    }
    const pts = [`${sx(dens.xs[0]).toFixed(1)},${(padT + pH).toFixed(1)}`,
      ...dens.xs.map((x, i) => `${sx(x).toFixed(1)},${sy(dens.ys[i]).toFixed(1)}`),
      `${sx(dens.xs[dens.xs.length - 1]).toFixed(1)},${(padT + pH).toFixed(1)}`].join(' ');
    svg.appendChild(svgEl('polygon', { points: pts, fill: '#1f6fa8', 'fill-opacity': 0.25, stroke: '#1f6fa8', 'stroke-width': 2 }));
    svg.appendChild(svgEl('rect', { x: padL, y: padT, width: pW, height: pH, fill: 'none', stroke: '#334155' }));
    return svg;
  }

  function buildEssTableHtml(params) {
    return `<h4 style="font-size:13px;margin:12px 0 6px">MCMC 参数后验汇总（ESS &lt; 200 自动标黄预警）</h4>
      <div style="max-height:240px;overflow:auto"><table class="data-tbl"><thead><tr><th>参数 (Parameter)</th><th>Mean</th><th>Median</th><th>95% HPD</th><th>ESS</th></tr></thead>
      <tbody>${params.slice(0, 45).map(p => `<tr><td><code>${p.param}</code></td><td>${p.mean}</td><td>${p.median}</td><td>[${p.hpd_lo}, ${p.hpd_hi}]</td><td style="font-weight:700;color:${p.ess >= 200 ? '#047857' : '#b45309'}">${p.ess}</td></tr>`).join('')}</tbody></table></div>`;
  }

  // ============================================================================
  // VIEW 4: BSSVS Discrete Trait Transition Bayes Factor Matrix SVG
  // ============================================================================
  function buildBssvsHeatmapSvg() {
    const rows = B.log.bssvs;
    const states = [...new Set(rows.flatMap(r => [r.origin, r.dest]).filter(Boolean))];
    const cell = 58, padL = 135, padT = 95, padR = 32, padB = 26;
    const W = Math.max(620, padL + states.length * cell + padR);
    const H = Math.max(360, padT + states.length * cell + padB);

    const lookup = {};
    rows.forEach(r => { lookup[`${r.origin}|${r.dest}`] = r; });

    const svg = svgEl('svg', { viewBox: `0 0 ${W} ${H}`, width: W, height: H });
    svg.appendChild(svgEl('rect', { x: 0, y: 0, width: W, height: H, fill: '#ffffff' }));
    const title = svgEl('text', { x: padL, y: 22, 'font-size': 13, 'font-weight': 700, fill: '#0f172a', 'font-family': 'Microsoft YaHei, Arial' });
    title.textContent = 'BSSVS 离散性状传播路径 Bayes Factor 热图（行 = 来源 Origin → 列 = 目的地 Dest）';
    svg.appendChild(title);

    states.forEach((st, i) => {
      const y = padT + i * cell + cell / 2 + 4;
      const yl = svgEl('text', { x: padL - 8, y, 'text-anchor': 'end', 'font-size': 11, 'font-weight': 600, fill: '#0f172a' });
      yl.textContent = st;
      svg.appendChild(yl);

      const x = padL + i * cell + cell / 2;
      const xl = svgEl('text', { x, y: padT - 10, 'text-anchor': 'start', 'font-size': 11, 'font-weight': 600, fill: '#0f172a', transform: `rotate(-35 ${x} ${padT - 10})` });
      xl.textContent = st;
      svg.appendChild(xl);

      states.forEach((st2, j) => {
        const cx = padL + j * cell, cy = padT + i * cell;
        const hit = lookup[`${st}|${st2}`];
        if (i === j) {
          svg.appendChild(svgEl('rect', { x: cx, y: cy, width: cell, height: cell, fill: '#f1f5f9', stroke: '#cbd5e1' }));
        } else if (hit) {
          const t = Math.min(1, Math.log10(Math.max(1, hit.bf)) / 2.2);
          const col = hit.bf >= 100 ? '#991b1b' : (hit.bf >= 30 ? '#dc2626' : (hit.bf >= 10 ? '#f59e0b' : (hit.bf >= 3 ? '#fef08a' : '#f8fafc')));
          const rect = svgEl('rect', { x: cx, y: cy, width: cell, height: cell, fill: col, stroke: '#94a3b8', style: 'cursor:pointer' });
          rect.addEventListener('mouseenter', e => showTip(e, `${hit.pair}\nBayes Factor: ${hit.bf}\n包含概率 PIP: ${hit.pip}\n平均速率: ${hit.mean_rate ?? '—'}`));
          rect.addEventListener('mouseleave', hideTip);
          svg.appendChild(rect);
          const txt = svgEl('text', { x: cx + cell / 2, y: cy + cell / 2 + 4, 'text-anchor': 'middle', 'font-size': 11, 'font-weight': hit.bf >= 10 ? 700 : 400, fill: hit.bf >= 30 ? '#ffffff' : '#0f172a' });
          txt.textContent = hit.bf >= 100 ? '>100' : String(Math.round(hit.bf));
          svg.appendChild(txt);
        } else {
          svg.appendChild(svgEl('rect', { x: cx, y: cy, width: cell, height: cell, fill: '#ffffff', stroke: '#e2e8f0' }));
        }
      });
    });
    return svg;
  }

  function buildBssvsTableHtml(rows) {
    return `<h4 style="font-size:13px;margin:12px 0 6px">BSSVS 显著传播路径排序表</h4>
      <table class="data-tbl"><thead><tr><th>迁移路径 (Origin → Dest)</th><th>包含概率 (PIP)</th><th>Bayes Factor</th><th>平均迁移速率</th></tr></thead>
      <tbody>${rows.map(r => `<tr><td><b>${r.pair}</b></td><td>${r.pip}</td><td><b>${r.bf}</b></td><td>${r.mean_rate ?? '—'}</td></tr>`).join('')}</tbody></table>`;
  }

  // ============================================================================
  // Wire up BEAST Events
  // ============================================================================
  document.addEventListener('DOMContentLoaded', () => {
    document.querySelectorAll('[data-be-view]').forEach(btn => {
      btn.addEventListener('click', () => {
        document.querySelectorAll('[data-be-view]').forEach(b => b.classList.toggle('active', b === btn));
        B.activeView = btn.dataset.beView;
        renderActiveBeastView();
      });
    });

    $('be-btn-open-tree').addEventListener('click', () => $('be-file-tree').click());
    $('be-file-tree').addEventListener('change', async e => {
      const f = e.target.files[0]; if (!f) return;
      const fd = new FormData();
      fd.append('tree_file', f);
      fd.append('latest_tip_date', $('be-latest-yr').value);
      try {
        const res = await apiForm('/api/beast/load_tree', fd);
        onTreeLoaded(res);
        toast(`已解析 BEAST MCC 树：${f.name} (${res.n_tips} 株，零 Java 直接解析)`);
      } catch (err) { toast(err.message, true); }
    });

    $('be-btn-open-log').addEventListener('click', () => $('be-file-log').click());
    $('be-file-log').addEventListener('change', async e => {
      const f = e.target.files[0]; if (!f) return;
      const fd = new FormData();
      fd.append('log_file', f);
      fd.append('burnin_pct', $('be-burnin').value);
      try {
        const res = await apiForm('/api/beast/load_log', fd);
        onLogLoaded(res);
        toast(`已解析 BEAST 日志：${f.name}（识别 ${res.glm.length} 个 GLM 因子，${res.bssvs.length} 条 BSSVS 路径）`);
      } catch (err) { toast(err.message, true); }
    });

    $('be-btn-open-sky').addEventListener('click', () => $('be-file-sky').click());
    $('be-file-sky').addEventListener('change', async e => {
      const f = e.target.files[0]; if (!f) return;
      const fd = new FormData();
      fd.append('sky_file', f);
      try {
        const res = await apiForm('/api/beast/load_skyline', fd);
        B.skyline = res.skygrid;
        document.querySelector('[data-be-view="skyline"]').click();
        toast(`已载入天际线轨迹：${f.name} (${res.skygrid.length} 时间点)`);
      } catch (err) { toast(err.message, true); }
    });

    $('be-btn-demo').addEventListener('click', async () => {
      try {
        const res = await apiJson('/api/beast/load_tree', { use_example: true });
        onTreeLoaded(res);
        toast('已载入模拟 BEAST 示例（含 MCC 树 + 8 因子 GLM + BSSVS + Skygrid）！');
      } catch (err) { toast(err.message, true); }
    });

    $('be-btn-recal-yr').addEventListener('click', async () => {
      if (!B.tree) return;
      try {
        const res = await apiJson('/api/beast/load_tree', { latest_tip_date: $('be-latest-yr').value });
        onTreeLoaded(res);
        toast('已按新最新采样年份重新校准 BEAST 时间轴与 95% HPD！');
      } catch (err) { toast(err.message, true); }
    });

    $('be-btn-recal-log').addEventListener('click', async () => {
      if (!B.log) return;
      try {
        const res = await apiJson('/api/beast/load_log', { burnin_pct: parseFloat($('be-burnin').value), prior_null_prob: parseFloat($('be-prior-null').value) });
        onLogLoaded(res);
        toast(`已按 Burn-in ${$('be-burnin').value}% 重新计算 ESS / GLM Bayes Factor！`);
      } catch (err) { toast(err.message, true); }
    });

    $('be-btn-query').addEventListener('click', async () => {
      const t1 = $('be-q-tip1').value.trim(), t2 = $('be-q-tip2').value.trim();
      if (!t1) return toast('请输入目标序列名', true);
      try {
        const r = await apiJson('/api/beast/divergence', { tip1: t1, tip2: t2 });
        B.highlightIds = new Set(r.path_ids || []);
        B.mrcaId = r.mrca ? r.mrca.node_id : null;
        let h = `<div style="background:var(--tint);padding:8px;border-radius:4px;border:1px solid #cce4e0;font-size:12px">
          <b>${r.tip}</b> (${r.tip_date} 年)<br>
          最近父节点 tMRCA：<b>${r.parent_date} 年</b> · 95% HPD：${r.parent_hpd ? `[${r.parent_hpd[0]}–${r.parent_hpd[1]}]` : '—'}<br>
          Posterior：<b>${r.parent_posterior ?? '—'}</b>`;
        if (r.mrca) {
          h += `<hr style="border:0;border-top:1px solid #b4dad4;margin:5px 0">
            与 <b>${r.mrca.ref_tip}</b> 共同祖先 (MRCA)：<br>
            tMRCA：<b>${r.mrca.tmrca_year} 年</b> · 95% HPD：<b>${r.mrca.hpd_year ? `[${r.mrca.hpd_year[0]}–${r.mrca.hpd_year[1]}]` : '—'}</b><br>
            Posterior：<b>${r.mrca.posterior ?? '—'}</b> · 速率：${r.mrca.rate ?? '—'}`;
        }
        h += '</div>';
        $('be-query-result').innerHTML = h;
        renderActiveBeastView();
      } catch (err) { toast(err.message, true); }
    });

    ['be-color-by', 'be-show-hpd', 'be-hpd-color', 'be-show-post', 'be-post-thr', 'be-show-node-yr', 'be-show-zebra', 'be-branch-w', 'be-font-sz', 'be-param-select']
      .forEach(id => $(id).addEventListener('input', () => {
        $('be-post-thr-v').textContent = parseFloat($('be-post-thr').value).toFixed(2);
        renderActiveBeastView();
      }));

    $('be-btn-svg').addEventListener('click', () => downloadSvgElement(B.currentSvg, `BEAST_${B.activeView}.svg`));
    $('be-btn-png').addEventListener('click', () => downloadSvgAsPng(B.currentSvg, `BEAST_${B.activeView}.png`, 3));

    // BEAST MCC Zoom & Drag-to-Pan
    $('be-zoom-in').addEventListener('click', () => { B.zoom = Math.min(8, B.zoom * 1.25); applyBeastViewBox(); });
    $('be-zoom-out').addEventListener('click', () => { B.zoom = Math.max(0.4, B.zoom / 1.25); applyBeastViewBox(); });
    $('be-zoom-fit').addEventListener('click', () => { B.zoom = 1.0; B.panX = 0; B.panY = 0; applyBeastViewBox(); });

    const beStage = $('be-stage');
    let beDrag = null;
    beStage.addEventListener('wheel', e => {
      if (B.activeView !== 'mcc' || !B.currentSvg) return;
      e.preventDefault();
      B.zoom = Math.max(0.4, Math.min(8, B.zoom * (e.deltaY < 0 ? 1.12 : 0.89)));
      applyBeastViewBox();
    }, { passive: false });
    beStage.addEventListener('mousedown', e => {
      if (B.activeView !== 'mcc' || !B.currentSvg || e.button !== 0) return;
      if (e.target.tagName === 'circle') return;
      e.preventDefault();
      beDrag = { x: e.clientX, y: e.clientY };
    });
    window.addEventListener('mousemove', e => {
      if (!beDrag || !B.currentSvg) return;
      const rect = B.currentSvg.getBoundingClientRect();
      const scale = Math.max((B.vbW / B.zoom) / Math.max(1, rect.width), (B.vbH / B.zoom) / Math.max(1, rect.height));
      B.panX += (e.clientX - beDrag.x) * scale;
      B.panY += (e.clientY - beDrag.y) * scale;
      beDrag.x = e.clientX; beDrag.y = e.clientY;
      applyBeastViewBox();
    });
    window.addEventListener('mouseup', () => { beDrag = null; });
  });
})();
