/* phylo.js -- Interactive Rectangular (Image 1), Fan/Circular (Image 2), and Time-Scaled SVG Tree,
 * node click-to-root, sequence divergence time (Age/Time) & MRCA lookup, node bootstrap filter,
 * manual sequence/clade selection & coloring, and built-in R / ggtree workspace!
 */
(() => {
  const S = {
    tree: null,
    nodesById: {},
    rootMode: null,    // 'outgroup' | 'midpoint' | 'rtt' | null
    selectedTips: new Set(),
    regions: [],       // { name, color, style: 'both'|'branch'|'highlight', tips: [...] }
    focusedNodeId: null,
    divPathIds: new Set(),
    mrcaNodeId: null,
    panX: 0, panY: 0, zoom: 1.0,
    vbW: 1120, vbH: 820,
    dragging: false, dragStartX: 0, dragStartY: 0,
    rTemplates: {},
  };

  const DEFAULT_LINEAGE_COLORS = {
    'Branch I':   '#b5651d',
    'Branch II':  '#6b52a1',
    'Branch 3.1': '#0284c7',
    'Branch 3.2': '#4d9a2a',
    'Branch 3.3': '#dc2626',
    'Branch 3.4': '#d99b00',
    'Branch 3.5': '#1f6fa8',
    'Branch 3.6': '#b81d64',
    'Outgroup':   '#64748b',
  };

  function svgEl(tag, attrs = {}) {
    const el = document.createElementNS('http://www.w3.org/2000/svg', tag);
    for (const [k, v] of Object.entries(attrs)) el.setAttribute(k, v);
    return el;
  }

  function getDescendants(nid) {
    const out = [];
    const stack = [nid];
    while (stack.length) {
      const cur = S.nodesById[stack.pop()];
      if (!cur) continue;
      if (cur.is_tip) out.push(cur.name);
      else cur.children.forEach(c => stack.push(c));
    }
    return out;
  }

  function updateTreeState(data) {
    S.tree = data;
    S.nodesById = {};
    data.nodes.forEach(n => { S.nodesById[n.id] = n; });
    S.divPathIds.clear();
    S.mrcaNodeId = null;

    if (data.source_name) $('ph-filename').textContent = `${data.source_name} (${data.n_tips} 株)`;
    $('ph-empty').style.display = 'none';
    $('ph-svg').style.display = 'block';

    // Populate datalist for fast sequence search
    const tips = data.nodes.filter(n => n.is_tip).map(n => n.name);
    $('ph-tips-datalist').innerHTML = tips.map(t => `<option value="${t.replace(/"/g, '&quot;')}"></option>`).join('');

    // Clock & summary info card
    const ck = data.clock || {};
    const spanTxt = (ck.min_tip_date !== null && ck.min_tip_date !== undefined && ck.max_tip_date !== null && ck.max_tip_date !== undefined)
      ? `${ck.min_tip_date} – ${ck.max_tip_date} 年`
      : '未识别';
    const rootCiTxt = Array.isArray(ck.root_ci) ? ` [${ck.root_ci[0]}–${ck.root_ci[1]}]` : '';
    $('ph-clock-kv').innerHTML = `
      <span>毒株 / 节点数</span><span>${data.n_tips} / ${data.n_nodes}</span>
      <span>分子钟模型</span><span style="color:var(--accent)">${ck.model_label || ck.method || '—'}</span>
      <span>识别年代序列</span><span>${ck.n_dated_tips || 0}/${ck.n_total_tips || data.n_tips} 株 (${spanTxt})</span>
      <span>时钟速率</span><span>${ck.clock_rate ? ck.clock_rate.toExponential(2) + ' s/s/y' : '—'}</span>
      <span>RTT 拟合 R²</span><span>${ck.r_squared !== null && ck.r_squared !== undefined ? ck.r_squared : '—'}</span>
      <span>根部 tMRCA</span><span>${ck.root_date ? ck.root_date + ' 年' + rootCiTxt : '—'}</span>
    `;
    if (ck.model && $('ph-clock-model')) $('ph-clock-model').value = ck.model;
    const warnHost = $('ph-clock-warn-box');
    if (warnHost) {
      const ws = ck.warnings || [];
      warnHost.innerHTML = ws.length
        ? `<div class="clock-warn">${ws.map(w => `⚠ ${w}`).join('<br>')}</div>`
        : '';
    }

    // If tree carries lineage annotations & user has no custom regions yet, auto-seed regions cleanly!
    if (S.regions.length === 0 && data.nodes.some(n => n.is_tip && n.lineage && n.lineage !== 'Outgroup')) {
      autoBuildLineageRegions();
    } else {
      resetView();
      renderTree();
    }
  }

  function autoBuildLineageRegions() {
    if (!S.tree) return;
    const byLin = {};
    S.tree.nodes.filter(n => n.is_tip && n.lineage && n.lineage !== 'Outgroup').forEach(n => {
      (byLin[n.lineage] = byLin[n.lineage] || []).push(n.name);
    });
    const order = ['Branch I', 'Branch II', 'Branch 3.1', 'Branch 3.2', 'Branch 3.3', 'Branch 3.4', 'Branch 3.5', 'Branch 3.6'];
    const keys = [...order.filter(k => byLin[k]), ...Object.keys(byLin).filter(k => !order.includes(k))];
    const extraCols = ['#0f766e', '#7c3aed', '#ea580c', '#0369a1', '#be123c'];
    S.regions = keys.map((k, idx) => ({
      name: k,
      color: DEFAULT_LINEAGE_COLORS[k] || extraCols[idx % extraCols.length],
      style: 'both',
      tips: byLin[k],
    }));
    renderRegionList();
    resetView();
    renderTree();
  }

  function buildTipColorMaps() {
    const tipColor = {};
    const tipRegion = {};
    const highlightTips = {};
    S.regions.forEach(reg => {
      reg.tips.forEach(t => {
        if (reg.style === 'highlight') {
          highlightTips[t] = reg;
        } else {
          tipColor[t] = reg.color;
          tipRegion[t] = reg;
        }
      });
    });
    // Propagate uniform clade color up internal nodes
    const nodeColor = {};
    function dfs(nid) {
      const nd = S.nodesById[nid];
      if (nd.is_tip) {
        nodeColor[nid] = tipColor[nd.name] || '#475569';
        return nodeColor[nid];
      }
      const cols = nd.children.map(dfs);
      const uniq = new Set(cols);
      nodeColor[nid] = (uniq.size === 1) ? cols[0] : '#475569';
      return nodeColor[nid];
    }
    if (S.tree) dfs(S.tree.root_id);
    return { tipColor, tipRegion, highlightTips, nodeColor };
  }

  function resetView() {
    S.panX = 0; S.panY = 0; S.zoom = 1.0;
    applyViewBox();
  }

  function applyViewBox() {
    const svg = $('ph-svg');
    const w = S.vbW / S.zoom;
    const h = S.vbH / S.zoom;
    const x = (S.vbW - w) / 2 - S.panX;
    const y = (S.vbH - h) / 2 - S.panY;
    svg.setAttribute('viewBox', `${x.toFixed(1)} ${y.toFixed(1)} ${w.toFixed(1)} ${h.toFixed(1)}`);
  }

  function renderTree() {
    if (!S.tree) return;
    const layout = $('ph-layout').value;
    if (layout === 'fan') renderFanTree();
    else renderRectTree(layout === 'time');
    applyViewBox();
    $('ph-status-right').textContent = `布局: ${layout.toUpperCase()} · ${S.tree.n_tips} 株 · 缩放 ${Math.round(S.zoom * 100)}%`;
  }

  // ============================================================================
  // LAYOUT A: Rectangular & Time-Scaled Tree (Image 1 aesthetic!)
  // ============================================================================
  function renderRectTree(isTime) {
    const svg = $('ph-svg');
    svg.innerHTML = '';
    const nodes = S.tree.nodes;
    const { tipColor, tipRegion, highlightTips, nodeColor } = buildTipColorMaps();

    const bw = parseFloat($('ph-branch-w').value);
    const tipR = parseFloat($('ph-tip-r').value);
    const fs = parseFloat($('ph-font-sz').value);
    const showAllTips = $('ph-show-all-tips').checked;
    const showBars = $('ph-show-bars').checked;
    const showSup = $('ph-show-support').checked;
    const supThr = parseFloat($('ph-support-thr').value);
    const timeMode = $('ph-node-time-mode').value;
    const showScale = $('ph-show-scale').checked;

    // Assign Y coordinates to tips (top -> bottom)
    const orderedTips = [];
    function collectTips(nid) {
      const nd = S.nodesById[nid];
      if (nd.is_tip) orderedTips.push(nd);
      else nd.children.forEach(collectTips);
    }
    collectTips(S.tree.root_id);

    const nTips = orderedTips.length;
    const rowStep = showAllTips ? Math.max(12, fs + 3.5) : Math.max(2.3, Math.min(18, 720 / Math.max(nTips, 1)));
    const padTop = 36, padBot = 58, padLeft = 48;
    const treeW = 540;
    const labelZone = showAllTips ? 240 : (Object.keys(highlightTips).length ? 260 : 80);
    const barZone = showBars && S.regions.some(r => r.style === 'both') ? 190 : 30;
    const W = padLeft + treeW + labelZone + barZone;
    const H = Math.max(660, padTop + nTips * rowStep + padBot);
    S.vbW = W; S.vbH = H;

    const coords = {};
    orderedTips.forEach((t, idx) => { coords[t.id] = { y: padTop + idx * rowStep }; });
    function calcY(nid) {
      const nd = S.nodesById[nid];
      if (!nd.is_tip) {
        const ys = nd.children.map(calcY);
        coords[nid] = { y: (Math.min(...ys) + Math.max(...ys)) / 2 };
      }
      return coords[nid].y;
    }
    calcY(S.tree.root_id);

    // X coordinates (genetic distance OR calibrated calendar year!)
    const maxD = Math.max(1e-5, S.tree.max_dist);
    const showCi = $('ph-show-ci') ? $('ph-show-ci').checked : true;
    const validDates = nodes.map(n => n.est_date).filter(v => v !== null && v !== undefined && Number.isFinite(v));
    const useTime = isTime && validDates.length >= 2;

    let minYr = 0, maxYr = 1, yrSpan = 1;
    if (useTime) {
      const allD = [...validDates];
      if (showCi) {
        nodes.forEach(n => {
          if (Array.isArray(n.hpd) && n.hpd.length === 2 && Number.isFinite(n.hpd[0]) && Number.isFinite(n.hpd[1])) {
            allD.push(n.hpd[0], n.hpd[1]);
          }
        });
      }
      const rawMin = Math.min(...allD);
      const rawMax = Math.max(...allD);
      const rawSpan = Math.max(0.5, rawMax - rawMin);
      minYr = rawMin - rawSpan * 0.03;
      maxYr = rawMax + rawSpan * 0.03;
      yrSpan = Math.max(0.5, maxYr - minYr);
    }

    nodes.forEach(n => {
      if (useTime && n.est_date !== null && n.est_date !== undefined) {
        coords[n.id].x = padLeft + ((n.est_date - minYr) / yrSpan) * treeW;
      } else {
        coords[n.id].x = padLeft + (n.dist_from_root / maxD) * treeW;
      }
    });

    svg.appendChild(svgEl('rect', { x: 0, y: 0, width: W, height: H, fill: '#ffffff' }));

    // Adaptive non-overlapping calendar time axis (NEVER crowds year labels!)
    if (useTime) {
      const niceSteps = [0.25, 0.5, 1, 2, 5, 10, 20, 50, 100];
      const step = niceSteps.find(st => (st / yrSpan) * treeW >= 54) || 100;
      const firstTick = Math.ceil(minYr / step) * step;
      const axisY = H - padBot + 10;

      // Subtle alternating bands + crisp vertical gridlines + spaced year labels
      let bandIdx = 0;
      for (let yr = firstTick; yr <= maxYr + 1e-6; yr = Math.round((yr + step) * 1000) / 1000) {
        const gx = padLeft + ((yr - minYr) / yrSpan) * treeW;
        const gxNext = padLeft + ((Math.min(maxYr, yr + step) - minYr) / yrSpan) * treeW;
        if (bandIdx % 2 === 0 && gxNext > gx) {
          svg.appendChild(svgEl('rect', {
            x: gx, y: padTop - 10, width: gxNext - gx, height: (axisY - (padTop - 10)),
            fill: '#f6f9fa',
          }));
        }
        bandIdx++;
        svg.appendChild(svgEl('line', {
          x1: gx, y1: padTop - 10, x2: gx, y2: axisY,
          stroke: '#dce5ea', 'stroke-width': 1, 'stroke-dasharray': '3,3',
        }));
        svg.appendChild(svgEl('line', {
          x1: gx, y1: axisY, x2: gx, y2: axisY + 5,
          stroke: '#334155', 'stroke-width': 1.1,
        }));
        const tx = svgEl('text', {
          x: gx, y: axisY + 18, 'text-anchor': 'middle', 'font-size': 11,
          'font-weight': 600, fill: '#334155', 'font-family': 'Arial, sans-serif',
        });
        tx.textContent = Number.isInteger(step) ? String(Math.round(yr)) : yr.toFixed(1);
        svg.appendChild(tx);
      }
      // Solid baseline + axis caption
      svg.appendChild(svgEl('line', { x1: padLeft, y1: axisY, x2: padLeft + treeW, y2: axisY, stroke: '#334155', 'stroke-width': 1.2 }));
      const cap = svgEl('text', {
        x: padLeft + treeW / 2, y: axisY + 36, 'text-anchor': 'middle', 'font-size': 11.5,
        'font-weight': 700, fill: '#0f172a', 'font-family': 'Arial, Microsoft YaHei, sans-serif',
      });
      cap.textContent = `Calendar Time (Year) · ${(S.tree.clock && S.tree.clock.model_label) || ''}`;
      svg.appendChild(cap);
    }

    const gCi = svgEl('g');
    const gEdges = svgEl('g');
    const gNodes = svgEl('g');
    const gLabels = svgEl('g');
    svg.appendChild(gCi);
    svg.appendChild(gEdges);
    svg.appendChild(gNodes);
    svg.appendChild(gLabels);

    // Draw 90% CI / HPD node bars when available (TreeTime or BEAST annotations!)
    if (useTime && showCi) {
      nodes.filter(n => !n.is_tip && Array.isArray(n.hpd) && n.hpd.length === 2).forEach(n => {
        const c = coords[n.id];
        const x0 = padLeft + ((n.hpd[0] - minYr) / yrSpan) * treeW;
        const x1 = padLeft + ((n.hpd[1] - minYr) / yrSpan) * treeW;
        gCi.appendChild(svgEl('rect', {
          x: Math.min(x0, x1), y: c.y - 3.2, width: Math.max(2, Math.abs(x1 - x0)), height: 6.4,
          rx: 3, fill: '#0284c7', 'fill-opacity': 0.30, stroke: '#0284c7', 'stroke-opacity': 0.55, 'stroke-width': 0.5,
        }));
      });
    }

    // Draw orthogonal branches
    nodes.forEach(n => {
      if (n.parent === null) return;
      const p = coords[n.parent], c = coords[n.id];
      const onDivPath = S.divPathIds.has(n.id);
      const col = onDivPath ? '#dc2626' : (nodeColor[n.id] || '#475569');
      const sw = onDivPath ? bw * 2.1 : bw;
      gEdges.appendChild(svgEl('path', {
        d: `M${p.x.toFixed(1)},${p.y.toFixed(1)} V${c.y.toFixed(1)} H${c.x.toFixed(1)}`,
        fill: 'none', stroke: col, 'stroke-width': sw, 'stroke-linecap': 'round',
      }));
    });

    // Draw internal nodes (clickable to select entire clade or inspect support/age!)
    nodes.filter(n => !n.is_tip).forEach(n => {
      const c = coords[n.id];
      const isMrca = (n.id === S.mrcaNodeId);
      const highSup = (n.support !== null && n.support >= supThr);
      const r = isMrca ? 6 : (showSup && highSup ? 3.2 : 2.2);
      const fill = isMrca ? '#dc2626' : (showSup && highSup ? '#006c66' : 'transparent');
      const dot = svgEl('circle', {
        cx: c.x.toFixed(1), cy: c.y.toFixed(1), r: Math.max(r, 4.5),
        fill: 'transparent', style: 'cursor:pointer',
      });
      const vis = svgEl('circle', {
        cx: c.x.toFixed(1), cy: c.y.toFixed(1), r,
        fill, stroke: isMrca ? '#ffffff' : (showSup && highSup ? '#ffffff' : 'none'),
        'stroke-width': 0.8, 'pointer-events': 'none',
      });
      dot.addEventListener('mouseenter', e => {
        const ciStr = Array.isArray(n.hpd) ? `\n90% CI / HPD: [${n.hpd[0]} – ${n.hpd[1]}]` : '';
        const rtStr = n.branch_rate ? `\n局部进化速率: ${Number(n.branch_rate).toExponential(2)} s/s/y` : '';
        showTip(e, `内部节点 #${n.id}（包含 ${n.tip_count} 株）\n支持度 (Support): ${n.support ?? '无'}\n估算年份: ${n.est_date ? n.est_date + ' 年' : '—'}${ciStr}\n距今时间 (Age): ${n.age !== null ? n.age + ' 年' : '—'}${rtStr}\n[点击选中该分支全部序列]`);
      });
      dot.addEventListener('mouseleave', hideTip);
      dot.addEventListener('click', () => {
        const desc = getDescendants(n.id);
        S.selectedTips = new Set(desc);
        S.focusedNodeId = n.id;
        $('ph-sel-count').textContent = S.selectedTips.size;
        $('ph-node-info').innerHTML = `
          <h4>已选内部节点 #${n.id}</h4>
          <div class="kv-grid">
            <span>包含序列数</span><span>${n.tip_count} 株</span>
            <span>节点支持度</span><span>${n.support ?? '无'}</span>
            <span>估算年份</span><span>${n.est_date ? n.est_date + ' 年' : '—'}</span>
            <span>距今 Age</span><span>${n.age !== null ? n.age + ' 年' : '—'}</span>
          </div>
          <div style="margin-top:7px;display:flex;gap:5px">
            <button class="sm primary" onclick="window._phRootSelectedClade()">以此分支定根</button>
          </div>`;
        renderTree();
      });
      gNodes.appendChild(vis);
      gNodes.appendChild(dot);

      // Optional text label for support or node time
      if (timeMode !== 'none' && n.tip_count >= Math.max(4, Math.floor(nTips * 0.04))) {
        const txt = timeMode === 'year' ? (n.est_date ? String(n.est_date) : '') : (n.age !== null ? `${n.age}y` : '');
        if (txt) {
          const tl = svgEl('text', { x: c.x - 4, y: c.y - 4, 'text-anchor': 'end', 'font-size': Math.max(8, fs - 1.5), fill: '#006c66', 'font-weight': 600 });
          tl.textContent = txt;
          gLabels.appendChild(tl);
        }
      } else if (showSup && highSup && n.tip_count >= Math.max(5, Math.floor(nTips * 0.05))) {
        const tl = svgEl('text', { x: c.x - 4, y: c.y - 3, 'text-anchor': 'end', 'font-size': Math.max(7.5, fs - 2), fill: '#334155' });
        tl.textContent = String(Math.round(n.support));
        gLabels.appendChild(tl);
      }
    });

    // Draw tip dots & labels (including dashed leader lines for highlighted tips like Image 1!)
    const hlItems = [];
    const alignX = padLeft + treeW + 18;
    orderedTips.forEach(t => {
      const c = coords[t.id];
      const isSel = S.selectedTips.has(t.name);
      const isVac = /re-?14|re-?16/i.test(t.name);
      const hl = highlightTips[t.name];
      const col = hl ? hl.color : (tipColor[t.name] || '#475569');

      if (isVac) {
        // Vaccine diamond marker (Image 1 signature!)
        const d = Math.max(4.5, tipR * 2.1);
        const dia = svgEl('polygon', {
          points: `${c.x},${c.y-d} ${c.x+d},${c.y} ${c.x},${c.y+d} ${c.x-d},${c.y}`,
          fill: '#0284c7', stroke: '#0f172a', 'stroke-width': 1.2, style: 'cursor:pointer',
        });
        dia.addEventListener('mouseenter', e => showTip(e, `${t.name}\n谱系: ${t.lineage || '—'}\n采样年份: ${t.tip_date ?? '—'}\n估算时间: ${t.est_date ?? '—'} (Age: ${t.age ?? '—'})`));
        dia.addEventListener('mouseleave', hideTip);
        dia.addEventListener('click', () => onTipClick(t));
        gNodes.appendChild(dia);
        hlItems.push({ t, c, color: '#0369a1', label: t.name, bold: true });
      } else {
        const dot = svgEl('circle', {
          cx: c.x.toFixed(1), cy: c.y.toFixed(1),
          r: isSel ? Math.max(4.2, tipR + 1.8) : (hl ? Math.max(3.8, tipR + 1.4) : tipR),
          fill: isSel ? '#dc2626' : col,
          stroke: isSel ? '#0f172a' : 'none', 'stroke-width': isSel ? 1.1 : 0,
          style: 'cursor:pointer',
        });
        dot.addEventListener('mouseenter', e => showTip(e, `${t.name}\n谱系: ${t.lineage || '—'}\n采样年份: ${t.tip_date ?? '—'}\n估算时间: ${t.est_date ?? '—'} (Age: ${t.age ?? '—'})\n[点击选中或用于外群定根]`));
        dot.addEventListener('mouseleave', hideTip);
        dot.addEventListener('click', () => onTipClick(t));
        gNodes.appendChild(dot);
        if (hl || S.divPathIds.has(t.id)) {
          hlItems.push({ t, c, color: hl ? hl.color : '#dc2626', label: t.name, bold: true });
        }
      }

      if (showAllTips) {
        const tx = svgEl('text', {
          x: c.x + 5, y: c.y + fs * 0.34, 'font-size': fs,
          fill: isSel ? '#dc2626' : (hl ? hl.color : '#1e293b'),
          'font-weight': (isSel || hl || isVac) ? '700' : '400',
          'font-family': 'Arial, Microsoft YaHei, sans-serif',
        });
        tx.textContent = t.name;
        gLabels.appendChild(tx);
      }
    });

    // Clean non-overlapping dashed leader lines for highlighted tips when not showing all tips (Image 1!)
    if (!showAllTips && hlItems.length) {
      hlItems.sort((a, b) => a.c.y - b.c.y);
      const minGap = Math.max(15, fs + 5);
      const ys = hlItems.map(x => x.c.y);
      for (let i = 1; i < ys.length; i++) if (ys[i] < ys[i - 1] + minGap) ys[i] = ys[i - 1] + minGap;
      hlItems.forEach((it, idx) => {
        const ly = ys[idx];
        gLabels.appendChild(svgEl('line', {
          x1: it.c.x + 4, y1: it.c.y, x2: alignX, y2: it.c.y,
          stroke: it.color, 'stroke-width': 0.9, 'stroke-dasharray': '2,3', opacity: 0.78,
        }));
        gLabels.appendChild(svgEl('line', {
          x1: alignX, y1: it.c.y, x2: alignX + 20, y2: ly,
          stroke: it.color, 'stroke-width': 1.0,
        }));
        const tx = svgEl('text', {
          x: alignX + 25, y: ly + fs * 0.35, 'font-size': fs + 0.5, 'font-weight': '700',
          fill: it.color, 'font-family': 'Arial, Microsoft YaHei, sans-serif',
        });
        tx.textContent = it.label;
        gLabels.appendChild(tx);
      });
    }

    // Right-aligned vertical clade bars (Image 1 signature!)
    if (showBars) {
      const barX = padLeft + treeW + labelZone + 14;
      S.regions.filter(r => r.style === 'both').forEach(reg => {
        const regYs = orderedTips.filter(t => reg.tips.includes(t.name)).map(t => coords[t.id].y);
        if (!regYs.length) return;
        const y0 = Math.min(...regYs) - Math.max(2, rowStep * 0.35);
        const y1 = Math.max(...regYs) + Math.max(2, rowStep * 0.35);
        gLabels.appendChild(svgEl('rect', { x: barX, y: y0, width: 7, height: Math.max(4, y1 - y0), rx: 1, fill: reg.color }));
        const tx = svgEl('text', {
          x: barX + 14, y: (y0 + y1) / 2 + 4, 'font-size': Math.max(10.5, fs + 1.5), 'font-weight': '700',
          fill: reg.color, 'font-family': 'Arial, Microsoft YaHei, sans-serif',
        });
        tx.textContent = reg.name;
        gLabels.appendChild(tx);
      });
    }

    // Crisp 0.01 scale bar
    if (showScale && !isTime) {
      const scaleVal = maxD > 0.08 ? 0.01 : (maxD > 0.015 ? 0.005 : 0.001);
      const pxLen = (scaleVal / maxD) * treeW;
      const sx = padLeft + 24, sy = H - 24;
      gLabels.appendChild(svgEl('line', { x1: sx, y1: sy, x2: sx + pxLen, y2: sy, stroke: '#0f172a', 'stroke-width': 2 }));
      const st = svgEl('text', { x: sx + pxLen / 2, y: sy - 6, 'text-anchor': 'middle', 'font-size': 11, 'font-weight': 600, fill: '#0f172a' });
      st.textContent = String(scaleVal);
      gLabels.appendChild(st);
    }
  }

  // ============================================================================
  // LAYOUT B: Fan / Circular Phylogenetic Tree (Image 2 exact aesthetic!)
  // ============================================================================
  function renderFanTree() {
    const svg = $('ph-svg');
    svg.innerHTML = '';
    const nodes = S.tree.nodes;
    const { tipColor, nodeColor } = buildTipColorMaps();

    const bw = parseFloat($('ph-branch-w').value);
    const tipR = parseFloat($('ph-tip-r').value);
    const fs = parseFloat($('ph-font-sz').value);
    const showBars = $('ph-show-bars').checked;
    const showAllTips = $('ph-show-all-tips').checked;
    const showScale = $('ph-show-scale').checked;
    const openDeg = parseFloat($('ph-fan-open').value);
    const innerR = parseFloat($('ph-fan-inner').value);

    const W = 960, H = 860;
    S.vbW = W; S.vbH = H;
    const cx = W / 2, cy = H / 2;
    const maxR = 295;
    const maxD = Math.max(1e-5, S.tree.max_dist);

    const orderedTips = [];
    (function collect(nid) {
      const nd = S.nodesById[nid];
      if (nd.is_tip) orderedTips.push(nd);
      else nd.children.forEach(collect);
    })(S.tree.root_id);

    const spanRad = (360 - openDeg) * Math.PI / 180;
    const startRad = (openDeg / 2) * Math.PI / 180; // gap centered along +X axis like Image 2!
    const angleOf = {};
    orderedTips.forEach((t, i) => {
      angleOf[t.id] = startRad + (i / Math.max(1, orderedTips.length - 1)) * spanRad;
    });
    (function calcAng(nid) {
      const nd = S.nodesById[nid];
      if (!nd.is_tip) {
        const as = nd.children.map(calcAng);
        angleOf[nid] = (Math.min(...as) + Math.max(...as)) / 2;
      }
      return angleOf[nid];
    })(S.tree.root_id);

    const radOf = nid => innerR + (S.nodesById[nid].dist_from_root / maxD) * (maxR - innerR);
    const polar = (r, a) => [cx + r * Math.cos(a), cy + r * Math.sin(a)];

    svg.appendChild(svgEl('rect', { x: 0, y: 0, width: W, height: H, fill: '#ffffff' }));

    // Pastel clade wedge shading + outer colored arc strips (Image 2 signature!)
    const gWedges = svgEl('g');
    const gTree = svgEl('g');
    const gNodes = svgEl('g');
    svg.appendChild(gWedges);
    svg.appendChild(gTree);
    svg.appendChild(gNodes);

    if (showBars) {
      const outerArcR = maxR + 28;
      S.regions.filter(r => r.style === 'both').forEach(reg => {
        const rAngs = orderedTips.filter(t => reg.tips.includes(t.name)).map(t => angleOf[t.id]);
        if (!rAngs.length) return;
        const a0 = Math.min(...rAngs) - 0.012;
        const a1 = Math.max(...rAngs) + 0.012;
        const largeArc = (a1 - a0) > Math.PI ? 1 : 0;
        const [x0i, y0i] = polar(innerR, a0), [x1i, y1i] = polar(innerR, a1);
        const [x0o, y0o] = polar(outerArcR - 6, a0), [x1o, y1o] = polar(outerArcR - 6, a1);
        // Translucent wedge fill
        gWedges.appendChild(svgEl('path', {
          d: `M${x0i.toFixed(1)},${y0i.toFixed(1)} L${x0o.toFixed(1)},${y0o.toFixed(1)} A${outerArcR-6},${outerArcR-6} 0 ${largeArc} 1 ${x1o.toFixed(1)},${y1o.toFixed(1)} L${x1i.toFixed(1)},${y1i.toFixed(1)} A${innerR},${innerR} 0 ${largeArc} 0 ${x0i.toFixed(1)},${y0i.toFixed(1)} Z`,
          fill: reg.color, 'fill-opacity': 0.10, stroke: 'none',
        }));
        // Outer bold colored arc ring
        const [ax0, ay0] = polar(outerArcR, a0), [ax1, ay1] = polar(outerArcR, a1);
        gWedges.appendChild(svgEl('path', {
          d: `M${ax0.toFixed(1)},${ay0.toFixed(1)} A${outerArcR},${outerArcR} 0 ${largeArc} 1 ${ax1.toFixed(1)},${ay1.toFixed(1)}`,
          fill: 'none', stroke: reg.color, 'stroke-width': 11, 'stroke-linecap': 'butt',
        }));
        // Outer clade label
        const amid = (a0 + a1) / 2;
        const [lx, ly] = polar(outerArcR + 24, amid);
        const anchor = Math.cos(amid) > 0.25 ? 'start' : (Math.cos(amid) < -0.25 ? 'end' : 'middle');
        const tx = svgEl('text', {
          x: lx.toFixed(1), y: (ly + 5).toFixed(1), 'text-anchor': anchor,
          'font-size': Math.max(12, fs + 3), 'font-weight': '700', fill: reg.color,
          'font-family': 'Arial, Microsoft YaHei, sans-serif',
        });
        tx.textContent = reg.name;
        gWedges.appendChild(tx);
      });
    }

    // Concentric subtle guide rings
    for (let k = 1; k <= 4; k++) {
      const rr = innerR + (k / 4) * (maxR - innerR);
      const [sx, sy] = polar(rr, startRad), [ex, ey] = polar(rr, startRad + spanRad);
      gWedges.appendChild(svgEl('path', {
        d: `M${sx.toFixed(1)},${sy.toFixed(1)} A${rr.toFixed(1)},${rr.toFixed(1)} 0 ${spanRad > Math.PI ? 1 : 0} 1 ${ex.toFixed(1)},${ey.toFixed(1)}`,
        fill: 'none', stroke: '#cbd5e1', 'stroke-width': 0.5, 'stroke-dasharray': '2,3', opacity: 0.7,
      }));
    }

    // Draw radial edges + parent arcs
    nodes.forEach(n => {
      if (n.parent === null) return;
      const pr = radOf(n.parent), cr = radOf(n.id);
      const pa = angleOf[n.parent], ca = angleOf[n.id];
      const onDiv = S.divPathIds.has(n.id);
      const col = onDiv ? '#dc2626' : (nodeColor[n.id] || '#2c5364');
      const [px, py] = polar(pr, pa);
      const [mx, my] = polar(pr, ca);
      const [cx2, cy2] = polar(cr, ca);
      const sweep = ca >= pa ? 1 : 0;
      const large = Math.abs(ca - pa) > Math.PI ? 1 : 0;
      gTree.appendChild(svgEl('path', {
        d: `M${px.toFixed(1)},${py.toFixed(1)} A${pr.toFixed(1)},${pr.toFixed(1)} 0 ${large} ${sweep} ${mx.toFixed(1)},${my.toFixed(1)} L${cx2.toFixed(1)},${cy2.toFixed(1)}`,
        fill: 'none', stroke: col, 'stroke-width': onDiv ? bw * 2 : bw,
      }));
    });

    // Tips & clickable internal nodes
    nodes.forEach(n => {
      const r = radOf(n.id), a = angleOf[n.id];
      const [x, y] = polar(r, a);
      if (n.is_tip) {
        const isSel = S.selectedTips.has(n.name);
        const dot = svgEl('circle', {
          cx: x.toFixed(1), cy: y.toFixed(1), r: isSel ? Math.max(4, tipR + 1.5) : tipR,
          fill: isSel ? '#dc2626' : (tipColor[n.name] || '#2c5364'), style: 'cursor:pointer',
        });
        dot.addEventListener('mouseenter', e => showTip(e, `${n.name}\n谱系: ${n.lineage || '—'}\n估算年份: ${n.est_date ?? '—'} (Age: ${n.age ?? '—'})`));
        dot.addEventListener('mouseleave', hideTip);
        dot.addEventListener('click', () => onTipClick(n));
        gNodes.appendChild(dot);

        if (showAllTips) {
          const [tx, ty] = polar(r + 6, a);
          let deg = a * 180 / Math.PI;
          const flip = deg > 90 && deg < 270;
          if (flip) deg += 180;
          const lbl = svgEl('text', {
            x: tx.toFixed(1), y: ty.toFixed(1), 'font-size': Math.max(6.5, fs - 1.5),
            'text-anchor': flip ? 'end' : 'start', fill: '#1e293b',
            transform: `rotate(${deg.toFixed(1)} ${tx.toFixed(1)} ${ty.toFixed(1)})`,
          });
          lbl.textContent = n.name;
          gNodes.appendChild(lbl);
        }
      } else {
        const hit = svgEl('circle', { cx: x.toFixed(1), cy: y.toFixed(1), r: 4, fill: 'transparent', style: 'cursor:pointer' });
        hit.addEventListener('mouseenter', e => showTip(e, `内部节点 #${n.id} (${n.tip_count} 株)\n支持度: ${n.support ?? '无'} · 估算年份: ${n.est_date ?? '—'}\n[点击选中该分支]`));
        hit.addEventListener('mouseleave', hideTip);
        hit.addEventListener('click', () => {
          S.selectedTips = new Set(getDescendants(n.id));
          $('ph-sel-count').textContent = S.selectedTips.size;
          renderTree();
        });
        gNodes.appendChild(hit);
      }
    });

    // Crisp 0.01 scale bar inside the fan opening gap (Image 2 signature!)
    if (showScale) {
      const scaleVal = maxD > 0.08 ? 0.01 : 0.005;
      const pxLen = (scaleVal / maxD) * (maxR - innerR);
      const sx = cx + innerR + 40, sy = cy + 6;
      gNodes.appendChild(svgEl('line', { x1: sx, y1: sy, x2: sx + pxLen, y2: sy, stroke: '#0f172a', 'stroke-width': 2.2 }));
      const st = svgEl('text', { x: sx + pxLen / 2, y: sy - 7, 'text-anchor': 'middle', 'font-size': 12, 'font-weight': 700, fill: '#0f172a' });
      st.textContent = String(scaleVal);
      gNodes.appendChild(st);
    }
  }

  function onTipClick(t) {
    if (S.selectedTips.has(t.name)) S.selectedTips.delete(t.name);
    else S.selectedTips.add(t.name);
    $('ph-sel-count').textContent = S.selectedTips.size;
    $('ph-outgroup-search').value = t.name;
    $('ph-query-tip').value = t.name;
    renderTree();
  }

  function setRootModeUI(mode) {
    S.rootMode = mode || null;
    const btns = {
      outgroup: $('ph-btn-root-outgroup'),
      midpoint: $('ph-btn-root-midpoint'),
      rtt: $('ph-btn-root-rtt'),
    };
    Object.entries(btns).forEach(([k, btn]) => {
      if (!btn) return;
      const active = (k === S.rootMode);
      btn.classList.toggle('primary', active);
      btn.setAttribute('aria-pressed', active ? 'true' : 'false');
    });
  }

  window._phRootSelectedClade = async () => {
    if (!S.selectedTips.size) return;
    try {
      const data = await apiJson('/api/phylo/root', {
        mode: 'outgroup', targets: Array.from(S.selectedTips), ladderize: $('ph-ladderize').value,
      });
      updateTreeState(data);
      setRootModeUI('outgroup');
      toast('已以选中分支重新定根！');
    } catch (e) { toast(e.message, true); }
  };

  function renderRegionList() {
    const host = $('ph-reg-list');
    if (!S.regions.length) {
      host.innerHTML = '<div style="color:var(--muted);font-size:12px">暂无自定义着色区域</div>';
      return;
    }
    host.innerHTML = S.regions.map((r, i) => `
      <div class="item-chip">
        <div style="display:flex;align-items:center;gap:6px;min-width:0">
          <input type="color" value="${r.color}" data-reg-col="${i}" style="width:22px;height:20px">
          <span style="overflow:hidden;text-overflow:ellipsis;white-space:nowrap" title="${r.name}">${r.name} (${r.tips.length})</span>
        </div>
        <button class="sm subtle" data-reg-del="${i}" style="padding:1px 5px">✕</button>
      </div>
    `).join('');
    host.querySelectorAll('[data-reg-col]').forEach(inp => {
      inp.addEventListener('input', e => {
        S.regions[Number(e.target.dataset.regCol)].color = e.target.value;
        renderTree();
      });
    });
    host.querySelectorAll('[data-reg-del]').forEach(btn => {
      btn.addEventListener('click', e => {
        S.regions.splice(Number(e.target.dataset.regDel), 1);
        renderRegionList();
        renderTree();
      });
    });
  }

  // ============================================================================
  // Wire up Phylogeny & R Workspace Events
  // ============================================================================
  document.addEventListener('DOMContentLoaded', async () => {
    // Subtab switch: Interactive SVG vs Built-in R Code Workspace
    document.querySelectorAll('[data-ph-view]').forEach(btn => {
      btn.addEventListener('click', () => {
        document.querySelectorAll('[data-ph-view]').forEach(b => b.classList.toggle('active', b === btn));
        const isR = btn.dataset.phView === 'r';
        $('ph-stage-svg').style.display = isR ? 'none' : 'block';
        $('ph-stage-r').style.display = isR ? 'block' : 'none';
        $('ph-canvas-controls').style.display = isR ? 'none' : 'flex';
      });
    });

    // Load R starter templates
    try {
      const rT = await apiJson('/api/phylo/r_templates');
      S.rTemplates = rT.templates || {};
      $('ph-r-code').value = S.rTemplates.ggtree_rect || '';
    } catch (e) {}

    $('ph-r-load-tpl').addEventListener('click', () => {
      const k = $('ph-r-template').value;
      if (S.rTemplates[k]) $('ph-r-code').value = S.rTemplates[k];
    });

    $('ph-r-run').addEventListener('click', async () => {
      if (!S.tree) return toast('请先在左侧载入系统发育树', true);
      $('ph-r-log').textContent = '正在调用本机 Rscript 运行您的画树代码，请稍候...';
      const regionMap = {};
      S.regions.forEach(reg => reg.tips.forEach(t => { regionMap[t] = { group: reg.name, color: reg.color }; }));
      try {
        const res = await apiJson('/api/phylo/run_r', { code: $('ph-r-code').value, region_map: regionMap });
        $('ph-r-log').textContent = (res.stdout + '\n' + res.stderr).trim() || `退出码 ${res.returncode}`;
        if (res.has_png) {
          $('ph-r-preview').innerHTML = `<img src="${res.png_url}" style="max-width:100%;max-height:100%;object-fit:contain">`;
        }
        ['svg', 'png', 'pdf'].forEach(ext => {
          const a = $('ph-r-dl-' + ext);
          if (res['has_' + ext]) {
            a.style.display = 'inline-block';
            a.href = res[ext + '_url'] + '&download=1';
          } else a.style.display = 'none';
        });
        toast(res.returncode === 0 ? 'R 画树代码运行成功！' : 'R 代码执行有错误，请检查下方控制台日志', res.returncode !== 0);
      } catch (err) {
        $('ph-r-log').textContent = err.message;
        toast(err.message, true);
      }
    });

    // Open tree / Build from FASTA / Load demo
    $('ph-btn-open-tree').addEventListener('click', () => $('ph-file-tree').click());
    $('ph-file-tree').addEventListener('change', async e => {
      const f = e.target.files[0]; if (!f) return;
      const fd = new FormData();
      fd.append('tree_file', f);
      fd.append('ladderize', $('ph-ladderize').value);
      try {
        S.regions = [];
        const data = await apiForm('/api/phylo/load', fd);
        updateTreeState(data);
        setRootModeUI(null);
        toast(`已载入系统发育树：${f.name} (${data.n_tips} 株)`);
      } catch (err) { toast(err.message, true); }
    });

    // Multi-method Alignment -> Tree Builder Dialog (MAFFT/MUSCLE/ClustalO -> IQ-TREE/FastTree/MrBayes/NJ/UPGMA)
    $('ph-btn-build-modal').addEventListener('click', () => $('dlg-build-tree').showModal());
    $('bt-engine').addEventListener('change', () => {
      const eng = $('bt-engine').value;
      const isMb = eng === 'mrbayes';
      const isDist = (eng === 'nj' || eng === 'upgma');
      $('bt-panel-mb').style.display = isMb ? 'grid' : 'none';
      $('bt-btn-export-mb').style.display = isMb ? 'inline-flex' : 'none';
      $('bt-panel-ml').style.display = (isMb || isDist) ? 'none' : 'grid';
      $('bt-row-bb').style.display = eng === 'iqtree' ? 'flex' : 'none';
    });

    async function submitBuildTree(exportMbOnly = false) {
      const f = $('bt-file-fa').files[0];
      const useDemo = $('bt-use-demo').checked;
      if (!f && !useDemo) return toast('请先选择 FASTA 序列文件，或勾选「使用内置 14 株模拟示例」', true);
      const fd = new FormData();
      if (f) fd.append('fasta_file', f);
      fd.append('use_example', useDemo ? 'true' : 'false');
      fd.append('aligner', $('bt-aligner').value);
      const eng = $('bt-engine').value;
      fd.append('engine', eng);
      fd.append('model', eng === 'mrbayes' ? $('bt-mb-model').value : $('bt-model').value);
      fd.append('bootstrap', $('bt-bootstrap').value);
      fd.append('fast_mode', $('bt-fast').checked ? 'true' : 'false');
      fd.append('mb_ngen', $('bt-mb-ngen').value);
      fd.append('mb_samplefreq', $('bt-mb-sfreq').value);
      fd.append('mb_nchains', $('bt-mb-chains').value);
      fd.append('mb_nruns', $('bt-mb-runs').value);
      fd.append('mb_burnin', $('bt-mb-burnin').value);
      if (exportMbOnly) fd.append('export_mb_only', 'true');

      toast(exportMbOnly ? '正在比对并生成标准 MrBayes .nex 脚本...' : `正在执行 ${$('bt-aligner').value} → ${eng.toUpperCase()} 建树流程，请稍候...`);
      try {
        const data = await apiForm('/api/phylo/build', fd);
        if (data.exported_only && data.nexus_url) {
          window.open(data.nexus_url, '_blank');
          toast('已生成并下载标准 MrBayes NEXUS 脚本 (mrbayes_job.nex)！');
          return;
        }
        $('dlg-build-tree').close();
        S.regions = [];
        updateTreeState(data);
        setRootModeUI('midpoint');
        toast(`建树完成（${data.source_name}），共 ${data.n_tips} 株！`);
      } catch (err) { toast(err.message, true); }
    }
    $('bt-btn-start').addEventListener('click', () => submitBuildTree(false));
    $('bt-btn-export-mb').addEventListener('click', () => submitBuildTree(true));

    $('ph-btn-demo').addEventListener('click', async () => {
      try {
        S.regions = [];
        const data = await apiJson('/api/phylo/load', { use_example: true });
        updateTreeState(data);
        setRootModeUI('outgroup');
        toast(`已载入内置 ${data.n_tips} 株模拟 H5 示例进化树！`);
      } catch (err) { toast(err.message, true); }
    });

    // Rooting controls
    const ROOT_MODE_LABELS = {
      outgroup: '外群定根',
      midpoint: '中点定根',
      rtt: '时间最优定根 (RTT)',
    };
    async function doRoot(mode) {
      if (!S.tree) return toast('请先载入系统发育树', true);
      const targets = mode === 'outgroup'
        ? ($('ph-outgroup-search').value.trim() ? [$('ph-outgroup-search').value.trim()] : Array.from(S.selectedTips))
        : [];
      if (mode === 'outgroup' && !targets.length) return toast('请先输入或点击选择外群序列', true);
      try {
        const data = await apiJson('/api/phylo/root', { mode, targets, ladderize: $('ph-ladderize').value });
        updateTreeState(data);
        if (mode !== 'keep') setRootModeUI(mode);
        toast(mode === 'keep' ? '已更新拓扑排序' : `定根完成：${ROOT_MODE_LABELS[mode] || mode}`);
      } catch (err) { toast(err.message, true); }
    }
    $('ph-btn-root-outgroup').addEventListener('click', () => doRoot('outgroup'));
    $('ph-btn-root-midpoint').addEventListener('click', () => doRoot('midpoint'));
    $('ph-btn-root-rtt').addEventListener('click', () => doRoot('rtt'));
    $('ph-ladderize').addEventListener('change', () => doRoot('keep'));

    // Molecular Clock / TreeTime model controls
    $('ph-clock-rate-mode').addEventListener('change', () => {
      $('ph-clock-rate-row').style.display = $('ph-clock-rate-mode').value === 'fixed' ? 'flex' : 'none';
    });

    async function runMolecularClock(datesFile = null) {
      if (!S.tree) return toast('请先载入或构建系统发育树', true);
      const model = $('ph-clock-model').value;
      const fixedRate = $('ph-clock-rate-mode').value === 'fixed' ? $('ph-clock-fixed-rate').value : '';
      const seqLen = $('ph-clock-seqlen').value || '1700';
      const slack = $('ph-clock-slack').value || '1.0';
      const autoReroot = $('ph-clock-reroot').checked;
      const ladderize = $('ph-ladderize').value;

      toast(model.startsWith('treetime')
        ? '正在调用 TreeTime 计算分子钟时间树与 90% CI，请稍候...'
        : '正在按所选分子钟模型重算时间树...');
      try {
        let data;
        if (datesFile) {
          const fd = new FormData();
          fd.append('dates_file', datesFile);
          fd.append('clock_model', model);
          fd.append('fixed_rate', fixedRate);
          fd.append('seq_len', seqLen);
          fd.append('relax_slack', slack);
          fd.append('auto_reroot', autoReroot ? 'true' : 'false');
          fd.append('ladderize', ladderize);
          data = await apiForm('/api/phylo/clock', fd);
        } else {
          data = await apiJson('/api/phylo/clock', {
            clock_model: model,
            fixed_rate: fixedRate ? parseFloat(fixedRate) : null,
            seq_len: parseInt(seqLen, 10),
            relax_slack: parseFloat(slack),
            auto_reroot: autoReroot,
            ladderize,
          });
        }
        // Automatically switch view to Time-Scaled so user immediately sees calibrated calendar axis
        $('ph-layout').value = 'time';
        updateTreeState(data);
        if (autoReroot) setRootModeUI('rtt');
        toast(`时间树定年完成：${data.clock.model_label}（tMRCA = ${data.clock.root_date ?? '—'} 年）`);
      } catch (err) {
        toast(err.message, true);
      }
    }
    $('ph-btn-run-clock').addEventListener('click', () => runMolecularClock(null));
    $('ph-btn-upload-dates').addEventListener('click', () => $('ph-file-dates').click());
    $('ph-file-dates').addEventListener('change', e => {
      const f = e.target.files[0];
      if (f) runMolecularClock(f);
      e.target.value = '';
    });
    $('ph-btn-audit-dates').addEventListener('click', () => {
      if (!S.tree) return toast('请先载入系统发育树', true);
      const tips = S.tree.nodes.filter(n => n.is_tip).slice();
      tips.sort((a, b) => {
        if (a.tip_date === null && b.tip_date === null) return a.name.localeCompare(b.name);
        if (a.tip_date === null) return -1;
        if (b.tip_date === null) return 1;
        return b.tip_date - a.tip_date;
      });
      const ck = S.tree.clock || {};
      $('date-audit-summary').innerHTML =
        `共 <b>${tips.length}</b> 株序列，成功解析采样年代 <b>${ck.n_dated_tips || 0}</b> 株；` +
        `年份范围：<b>${ck.min_tip_date ?? '—'} – ${ck.max_tip_date ?? '—'}</b> 年（按最新→最早排序，便于一眼排查异常年份）。`;
      $('date-audit-tbody').innerHTML = tips.map(t => `
        <tr>
          <td style="font-family:Consolas,monospace;font-size:11.5px">${t.name}</td>
          <td style="font-weight:600;color:${t.tip_date === null ? '#b45309' : 'var(--accent)'}">${t.tip_date !== null ? t.tip_date : '未识别'}</td>
        </tr>
      `).join('');
      $('dlg-date-audit').showModal();
    });

    // Divergence time & node support lookup
    $('ph-btn-query-div').addEventListener('click', async () => {
      const tip = $('ph-query-tip').value.trim();
      const ref = $('ph-query-ref').value.trim();
      if (!tip) return toast('请输入要查询的序列名', true);
      try {
        const res = await apiJson('/api/phylo/divergence', { tip, ref_tip: ref });
        S.divPathIds = new Set([res.node_id, ...res.ancestors.map(a => a.node_id)]);
        S.mrcaNodeId = res.mrca ? res.mrca.mrca_node_id : null;
        let html = `<div style="background:var(--tint);padding:8px;border-radius:4px;border:1px solid #cce4e0">
          <b>${res.tip}</b><br>
          谱系：${res.lineage || '—'} · 采样年：${res.sampling_date ?? '—'}<br>
          估算时间：<b>${res.est_date ? res.est_date + ' 年' : '—'}</b> · Age：<b>${res.age ?? '—'} 年</b><br>
          最近父节点分化：<b>${res.parent_divergence_date ? res.parent_divergence_date + ' 年' : '—'}</b>（支持度：${res.parent_support ?? '无'}）`;
        if (res.mrca) {
          html += `<hr style="border:0;border-top:1px solid #b4dad4;margin:5px 0">
            与 <b>${res.mrca.ref_tip}</b> 共同祖先 (MRCA)：<br>
            分化年代：<b>${res.mrca.mrca_date ? res.mrca.mrca_date + ' 年' : '—'}</b>（Age：${res.mrca.mrca_age ?? '—'} 年）<br>
            节点支持度：<b>${res.mrca.mrca_support ?? '无'}</b> · 遗传距离：${res.mrca.patristic_distance}`;
        }
        const supList = res.ancestors.filter(a => a.support !== null).slice(0, 6).map(a => `#${a.node_id}:${a.support}(${a.est_date ?? ''})`).join(' → ');
        if (supList) html += `<div style="margin-top:4px;font-size:11px;color:var(--muted)">向上祖先节点支持度：${supList}</div>`;
        html += '</div>';
        $('ph-div-result').innerHTML = html;
        renderTree();
      } catch (err) { toast(err.message, true); }
    });

    // Manual sequence selection & custom region coloring
    $('ph-btn-sel-kw').addEventListener('click', () => {
      if (!S.tree) return;
      const kws = $('ph-sel-kw').value.split(/[,，;]+/).map(s => s.trim().toLowerCase()).filter(Boolean);
      if (!kws.length) return;
      S.tree.nodes.filter(n => n.is_tip).forEach(n => {
        const hay = (n.name + ' ' + n.lineage).toLowerCase();
        if (kws.some(k => hay.includes(k))) S.selectedTips.add(n.name);
      });
      $('ph-sel-count').textContent = S.selectedTips.size;
      renderTree();
    });
    $('ph-btn-clear-sel').addEventListener('click', () => {
      S.selectedTips.clear();
      $('ph-sel-count').textContent = '0';
      renderTree();
    });
    $('ph-btn-add-reg').addEventListener('click', () => {
      if (!S.selectedTips.size) return toast('请先点击分支或按关键词选取至少 1 株序列', true);
      const name = $('ph-reg-name').value.trim() || `自定义区 ${S.regions.length + 1}`;
      S.regions.push({ name, color: $('ph-reg-color').value, style: $('ph-reg-style').value, tips: Array.from(S.selectedTips) });
      S.selectedTips.clear();
      $('ph-sel-count').textContent = '0';
      $('ph-reg-name').value = '';
      renderRegionList();
      renderTree();
    });
    $('ph-btn-auto-lineages').addEventListener('click', autoBuildLineageRegions);

    // Live style controls
    ['ph-layout', 'ph-show-support', 'ph-support-thr', 'ph-node-time-mode', 'ph-show-ci', 'ph-branch-w',
     'ph-tip-r', 'ph-font-sz', 'ph-show-all-tips', 'ph-show-bars', 'ph-fan-open', 'ph-fan-inner', 'ph-show-scale']
      .forEach(id => {
        const el = $(id);
        if (el) el.addEventListener('input', () => {
          $('ph-support-thr-v').textContent = $('ph-support-thr').value;
          renderTree();
        });
      });

    // Zoom & Pan on SVG stage (1:1 aspect-accurate dragging, zero text-selection interference!)
    $('ph-zoom-in').addEventListener('click', () => { S.zoom = Math.min(10, S.zoom * 1.25); applyViewBox(); });
    $('ph-zoom-out').addEventListener('click', () => { S.zoom = Math.max(0.35, S.zoom / 1.25); applyViewBox(); });
    $('ph-zoom-fit').addEventListener('click', resetView);

    const stg = $('ph-stage-svg');
    stg.addEventListener('wheel', e => {
      if (!S.tree) return;
      e.preventDefault();
      S.zoom = Math.max(0.35, Math.min(12, S.zoom * (e.deltaY < 0 ? 1.12 : 0.89)));
      applyViewBox();
    }, { passive: false });
    stg.addEventListener('mousedown', e => {
      if (!S.tree || e.button !== 0) return;
      if (e.target.tagName === 'circle' || e.target.tagName === 'polygon') return;
      e.preventDefault();
      S.dragging = true; S.dragStartX = e.clientX; S.dragStartY = e.clientY;
      stg.classList.add('dragging');
    });
    window.addEventListener('mousemove', e => {
      if (!S.dragging) return;
      const sx = (S.vbW / S.zoom) / Math.max(1, stg.clientWidth);
      const sy = (S.vbH / S.zoom) / Math.max(1, stg.clientHeight);
      const scale = Math.max(sx, sy);
      S.panX += (e.clientX - S.dragStartX) * scale;
      S.panY += (e.clientY - S.dragStartY) * scale;
      S.dragStartX = e.clientX; S.dragStartY = e.clientY;
      applyViewBox();
    });
    window.addEventListener('mouseup', () => { S.dragging = false; stg.classList.remove('dragging'); });

    // Exports (SVG, PNG, Rooted Newick)
    $('ph-btn-export-svg').addEventListener('click', () => downloadSvgElement($('ph-svg'), `Phylogeny_${$('ph-layout').value}.svg`));
    $('ph-btn-export-png').addEventListener('click', () => downloadSvgAsPng($('ph-svg'), `Phylogeny_${$('ph-layout').value}.png`, 3));
    $('ph-btn-export-nwk').addEventListener('click', () => {
      if (!S.tree) return toast('尚未载入进化树', true);
      downloadText(S.tree.newick, 'rooted_tree.nwk');
    });
  });
})();
