/* antigenic.js -- Smart Auto-Recognized Cross-HI table, real local Racmacs 2D & 3D cartography,
 * Image-7-style interactive 2D SVG map with MOUSE-DRAGGABLE LABELS & multi-strain 2-AU drift circles,
 * and Image-6-style rotatable 3D antigenic map with vertical floor drop-lines + true SVG/PNG export!
 */
(() => {
  const DEFAULT_GROUP_COLORS = {
    'Branch I':   '#b5651d',
    'Branch II':  '#6b52a1',
    'Branch 3.1': '#0284c7',
    'Branch 3.2': '#4d9a2a',
    'Branch 3.3': '#dc2626',
    'Branch 3.4': '#d99b00',
    'Branch 3.5': '#1f6fa8',
    'Branch 3.6': '#b81d64',
    'Default':    '#1f6fa8',
  };
  const FALLBACK_COLS = ['#1f6fa8', '#b81d64', '#4d9a2a', '#d99b00', '#b5651d', '#7c3aed', '#0284c7', '#dc2626'];

  const AG = {
    parsed: null,
    racmacs: null,
    groupMap: {},
    groupColors: {},
    drifts: [],       // { center: strainName, radius: 2.0, color: '#1f6fa8' }
    labelOffsets: {}, // strainName -> { dx, dy } in AU coords (persisted across re-renders!)
    activeView: '2d',
    elev: 22,
    azim: 42,
    dragging3d: false,
    lastX3: 0, lastY3: 0,
  };

  function svgEl(tag, attrs = {}) {
    const el = document.createElementNS('http://www.w3.org/2000/svg', tag);
    for (const [k, v] of Object.entries(attrs)) el.setAttribute(k, v);
    return el;
  }

  function onHiParsed(data) {
    AG.parsed = data;
    AG.groupMap = { ...(data.group_map || {}) };
    const uniqGrps = [...new Set(Object.values(AG.groupMap))];
    AG.groupColors = {};
    uniqGrps.forEach((g, idx) => {
      AG.groupColors[g] = DEFAULT_GROUP_COLORS[g] || FALLBACK_COLS[idx % FALLBACK_COLS.length];
    });

    // Populate auto-recognition summary banner & HI table
    $('ag-parse-banner').innerHTML = `
      <h4>自动识别结果（${data.source_name || 'HI 矩阵'}）</h4>
      已自动识别 <b>${data.n_antigens} 株抗原（行）</b> × <b>${data.n_sera} 份参考血清（列）</b>，
      含 <b>${data.n_censored}</b> 个左删失滴度（如 <code>&lt;80</code>，已完整保留供 Racmacs 截断优化），
      匹配 <b>${data.homologous.length}</b> 对同源抗原–血清。
      ${data.meta_cols.length ? `已自动剥离元数据列：<code>${data.meta_cols.join(', ')}</code>` : ''}
    `;

    // Render parsed HI table
    const cols = ['Antigen', 'Group', ...data.sera];
    $('ag-hi-tbl').innerHTML =
      `<thead><tr>${cols.map(c => `<th>${c}</th>`).join('')}</tr></thead>` +
      `<tbody>${data.table_rows.map(r => `<tr>${cols.map(c => `<td>${r[c] ?? ''}</td>`).join('')}</tr>`).join('')}</tbody>`;

    // Populate drift center selector & group color pickers
    $('ag-drift-sel').innerHTML = data.antigens.map(a => `<option value="${a.replace(/"/g, '&quot;')}">${a}</option>`).join('');
    renderGroupColors();
  }

  function renderGroupColors() {
    const host = $('ag-group-colors');
    const entries = Object.entries(AG.groupColors);
    if (!entries.length) {
      host.innerHTML = '<div style="color:var(--muted);font-size:12px">载入 HI 表后自动生成分组配色</div>';
      return;
    }
    host.innerHTML = entries.map(([g, col]) => `
      <div class="item-chip">
        <span>${g}</span>
        <input type="color" value="${col}" data-agc="${g}" style="width:26px;height:20px">
      </div>
    `).join('');
    host.querySelectorAll('[data-agc]').forEach(el => el.addEventListener('input', e => {
      AG.groupColors[e.target.dataset.agc] = e.target.value;
      render2DMap();
      draw3DCanvas();
    }));
  }

  function renderDriftList() {
    const host = $('ag-drift-list');
    if (!AG.drifts.length) {
      host.innerHTML = '<div style="color:var(--muted);font-size:12px">未添加漂移圈（可任选疫苗株叠加多个 2 AU 圈）</div>';
      return;
    }
    host.innerHTML = AG.drifts.map((d, i) => `
      <div class="item-chip">
        <div style="display:flex;align-items:center;gap:6px">
          <span class="swatch" style="background:${d.color}"></span>
          <span>${d.center} (${d.radius} AU)</span>
        </div>
        <button class="sm subtle" data-ddel="${i}" style="padding:1px 5px">✕</button>
      </div>
    `).join('');
    host.querySelectorAll('[data-ddel]').forEach(b => b.addEventListener('click', e => {
      AG.drifts.splice(Number(e.target.dataset.ddel), 1);
      renderDriftList();
      render2DMap();
    }));
  }

  function onRacmacsDone(res) {
    AG.racmacs = res;
    AG.labelOffsets = {};
    $('ag-empty').style.display = 'none';
    $('ag-svg-2d').style.display = 'block';

    const m = res.metrics || {};
    $('ag-metrics-inline').textContent = `2D Stress: ${m.Stress_2D ?? '—'}  |  3D Stress: ${m.Stress_3D ?? '—'}`;

    // Auto-seed clean 2 AU drift circles for vaccine reference strains if present
    if (!AG.drifts.length && res.coords_2d.length) {
      const names = new Set(res.coords_2d.filter(r => r.Type === 'Antigen').map(r => r.Name));
      if (names.has('Sim_Vac1_2020')) AG.drifts.push({ center: 'Sim_Vac1_2020', radius: 2.0, color: '#b5651d' });
      if (names.has('Sim_Vac2_2023')) AG.drifts.push({ center: 'Sim_Vac2_2023', radius: 2.0, color: '#1f6fa8' });
      renderDriftList();
    }

    // Populate pairwise AU distance table
    const dist = res.dist_3d || res.dist_2d;
    if (dist) {
      $('ag-dist-tbl').innerHTML =
        `<thead><tr><th>Antigen (AU)</th>${dist.labels.map(l => `<th>${l}</th>`).join('')}</tr></thead>` +
        `<tbody>${dist.labels.map((l, i) => `<tr><td><b>${l}</b></td>${dist.values[i].map(v => `<td>${Number(v).toFixed(2)}</td>`).join('')}</tr>`).join('')}</tbody>`;
    }

    render2DMap();
    draw3DCanvas();
  }

  // ============================================================================
  // 2D Interactive SVG Antigenic Map (Image 7 style + Mouse-Draggable Labels!)
  // ============================================================================
  function render2DMap() {
    if (!AG.racmacs || !AG.racmacs.coords_2d.length) return;
    const svg = $('ag-svg-2d');
    svg.innerHTML = '';

    const all = AG.racmacs.coords_2d;
    const ag = all.filter(r => r.Type === 'Antigen');
    const sr = all.filter(r => r.Type === 'Serum');
    const showGrid = $('ag-show-grid').checked;
    const showScale = $('ag-show-scale').checked;
    const showSera = $('ag-show-sera').checked;
    const showLabels = $('ag-show-labels').checked;
    const showLegend = $('ag-show-legend').checked;
    const ptR = parseFloat($('ag-pt-sz').value);
    const fs = parseFloat($('ag-font-sz').value);
    const xlab = $('ag-xlab').value.trim() || 'MDS1';
    const ylab = $('ag-ylab').value.trim() || 'MDS2';

    const ptsAll = showSera ? all : ag;
    let xmin = Math.floor(Math.min(...ptsAll.map(p => p.X))) - 2;
    let xmax = Math.ceil(Math.max(...ptsAll.map(p => p.X))) + 2;
    let ymin = Math.floor(Math.min(...ptsAll.map(p => p.Y))) - 1.6;
    let ymax = Math.ceil(Math.max(...ptsAll.map(p => p.Y))) + 1.6;

    // Enforce exact 1:1 AU square grid!
    const auPx = 68;
    const padL = 56, padR = 26, padT = 22, padB = 54;
    const plotW = (xmax - xmin) * auPx;
    const plotH = (ymax - ymin) * auPx;
    const W = padL + plotW + padR;
    const H = padT + plotH + padB;
    svg.setAttribute('viewBox', `0 0 ${W} ${H}`);

    const sx = x => padL + (x - xmin) * auPx;
    const sy = y => padT + (ymax - y) * auPx;

    svg.appendChild(svgEl('rect', { x: 0, y: 0, width: W, height: H, fill: '#ffffff' }));

    // Clip path for drift circles & grid inside plot frame
    const defs = svgEl('defs');
    const cp = svgEl('clipPath', { id: 'ag2d-clip' });
    cp.appendChild(svgEl('rect', { x: padL, y: padT, width: plotW, height: plotH }));
    defs.appendChild(cp);
    svg.appendChild(defs);

    const gPlot = svgEl('g', { 'clip-path': 'url(#ag2d-clip)' });
    svg.appendChild(gPlot);

    // 1-AU square grid lines
    if (showGrid) {
      for (let gx = Math.ceil(xmin); gx <= Math.floor(xmax); gx++) {
        gPlot.appendChild(svgEl('line', { x1: sx(gx), y1: padT, x2: sx(gx), y2: padT + plotH, stroke: '#dce5ea', 'stroke-width': 0.9 }));
      }
      for (let gy = Math.ceil(ymin); gy <= Math.floor(ymax); gy++) {
        gPlot.appendChild(svgEl('line', { x1: padL, y1: sy(gy), x2: padL + plotW, y2: sy(gy), stroke: '#dce5ea', 'stroke-width': 0.9 }));
      }
    }

    // Translucent 2-AU (or custom) drift circles (Image 7 signature!)
    AG.drifts.forEach(d => {
      const refPt = ag.find(p => p.Name === d.center);
      if (!refPt) return;
      gPlot.appendChild(svgEl('circle', {
        cx: sx(refPt.X), cy: sy(refPt.Y), r: d.radius * auPx,
        fill: d.color, 'fill-opacity': 0.08, stroke: d.color, 'stroke-opacity': 0.28,
        'stroke-width': 1.3, 'stroke-dasharray': '5,4',
      }));
    });

    // Sera (open squares colored by matching group)
    if (showSera) {
      const sq = ptR * 1.95;
      sr.forEach(s => {
        const col = AG.groupColors[AG.groupMap[s.Name]] || '#334155';
        const r = svgEl('rect', {
          x: sx(s.X) - sq / 2, y: sy(s.Y) - sq / 2, width: sq, height: sq,
          fill: '#ffffff', 'fill-opacity': 0.85, stroke: col, 'stroke-width': 2.0,
        });
        r.addEventListener('mouseenter', e => showTip(e, `参考血清: ${s.Name}\n坐标: (${s.X.toFixed(2)}, ${s.Y.toFixed(2)}) AU`));
        r.addEventListener('mouseleave', hideTip);
        gPlot.appendChild(r);
      });
    }

    // Initialize clean non-overlapping default label offsets in AU coords
    ag.forEach((p, idx) => {
      if (!AG.labelOffsets[p.Name]) {
        const ang = (idx * 2.399) % (Math.PI * 2);
        AG.labelOffsets[p.Name] = { dx: Math.cos(ang) * 0.65, dy: Math.sin(ang) * 0.55 };
      }
    });

    // Leader lines & mouse-draggable labels!
    const gLabels = svgEl('g');
    const gDots = svgEl('g');
    gPlot.appendChild(gLabels);
    gPlot.appendChild(gDots);

    ag.forEach(p => {
      const grp = AG.groupMap[p.Name] || 'Default';
      const col = AG.groupColors[grp] || '#1f6fa8';
      const px = sx(p.X), py = sy(p.Y);
      const isVac = /re-?14|re-?16/i.test(p.Name);

      if (showLabels) {
        const off = AG.labelOffsets[p.Name];
        const lx = sx(p.X + off.dx), ly = sy(p.Y + off.dy);
        const line = svgEl('line', { x1: px, y1: py, x2: lx, y2: ly, stroke: '#64748b', 'stroke-width': 0.9 });
        const txt = svgEl('text', {
          x: lx, y: ly + fs * 0.35, 'text-anchor': off.dx >= 0 ? 'start' : 'end',
          'font-size': fs, 'font-weight': isVac ? 700 : 500,
          fill: isVac ? col : '#1e293b', 'font-family': 'Arial, Microsoft YaHei, sans-serif',
          style: 'cursor:move;user-select:none',
        });
        txt.textContent = p.Name;

        // Drag label directly with mouse!
        txt.addEventListener('mousedown', e => {
          e.stopPropagation();
          const startX = e.clientX, startY = e.clientY;
          const initDx = off.dx, initDy = off.dy;
          const rect = svg.getBoundingClientRect();
          const scaleX = W / rect.width, scaleY = H / rect.height;
          function onMove(ev) {
            off.dx = initDx + ((ev.clientX - startX) * scaleX) / auPx;
            off.dy = initDy - ((ev.clientY - startY) * scaleY) / auPx;
            const nlx = sx(p.X + off.dx), nly = sy(p.Y + off.dy);
            line.setAttribute('x2', nlx); line.setAttribute('y2', nly);
            txt.setAttribute('x', nlx); txt.setAttribute('y', nly + fs * 0.35);
            txt.setAttribute('text-anchor', off.dx >= 0 ? 'start' : 'end');
          }
          function onUp() { window.removeEventListener('mousemove', onMove); window.removeEventListener('mouseup', onUp); }
          window.addEventListener('mousemove', onMove);
          window.addEventListener('mouseup', onUp);
        });
        txt.addEventListener('dblclick', () => {
          delete AG.labelOffsets[p.Name];
          render2DMap();
        });
        gLabels.appendChild(line);
        gLabels.appendChild(txt);
      }

      const dot = svgEl('circle', {
        cx: px, cy: py, r: isVac ? ptR * 1.18 : ptR,
        fill: col, stroke: '#0f172a', 'stroke-width': isVac ? 1.8 : 1.15, style: 'cursor:pointer',
      });
      dot.addEventListener('mouseenter', e => showTip(e, `抗原: ${p.Name}\n分组: ${grp}\n坐标: (${p.X.toFixed(2)}, ${p.Y.toFixed(2)}) AU`));
      dot.addEventListener('mouseleave', hideTip);
      gDots.appendChild(dot);
    });

    // Crisp outer frame & clean MDS1 / MDS2 axis titles (no cluttered numeric ticks!)
    svg.appendChild(svgEl('rect', { x: padL, y: padT, width: plotW, height: plotH, fill: 'none', stroke: '#1e293b', 'stroke-width': 1.3 }));
    const txX = svgEl('text', { x: padL + plotW / 2, y: H - 16, 'text-anchor': 'middle', 'font-size': fs + 2.5, 'font-weight': 700, fill: '#0f172a', 'font-family': 'Arial, Microsoft YaHei' });
    txX.textContent = xlab;
    svg.appendChild(txX);
    const txY = svgEl('text', { x: 20, y: padT + plotH / 2, 'text-anchor': 'middle', 'font-size': fs + 2.5, 'font-weight': 700, fill: '#0f172a', 'font-family': 'Arial, Microsoft YaHei', transform: `rotate(-90 20 ${padT + plotH / 2})` });
    txY.textContent = ylab;
    svg.appendChild(txY);

    // 1 AU Scale bar (bottom-left inside plot, exact Image 7 style!)
    if (showScale) {
      const bx0 = padL + 28, by0 = padT + plotH - 28;
      svg.appendChild(svgEl('line', { x1: bx0, y1: by0, x2: bx0 + auPx, y2: by0, stroke: '#0f172a', 'stroke-width': 2.2 }));
      svg.appendChild(svgEl('line', { x1: bx0, y1: by0 - 6, x2: bx0, y2: by0 + 6, stroke: '#0f172a', 'stroke-width': 1.8 }));
      svg.appendChild(svgEl('line', { x1: bx0 + auPx, y1: by0 - 6, x2: bx0 + auPx, y2: by0 + 6, stroke: '#0f172a', 'stroke-width': 1.8 }));
      const st = svgEl('text', { x: bx0 + auPx / 2, y: by0 - 10, 'text-anchor': 'middle', 'font-size': fs + 0.5, 'font-weight': 700, fill: '#0f172a' });
      st.textContent = '1 AU';
      svg.appendChild(st);
    }

    // Crisp upper-left 2-column legend box (Image 7 style!)
    if (showLegend) {
      const items = Object.entries(AG.groupColors).map(([g, c]) => ({ kind: 'circle', label: g, color: c }));
      if (showSera) items.push({ kind: 'square', label: '参考血清', color: '#334155' });
      if (AG.drifts.length) items.push({ kind: 'dash', label: `${AG.drifts[0].radius} AU 漂移圈`, color: '#475569' });
      const ncols = items.length > 4 ? 2 : 1;
      const nrows = Math.ceil(items.length / ncols);
      const colW = 108, rowH = 19;
      const bw = ncols * colW + 18, bh = nrows * rowH + 14;
      const lx0 = padL + 10, ly0 = padT + 10;
      svg.appendChild(svgEl('rect', { x: lx0, y: ly0, width: bw, height: bh, rx: 5, fill: '#ffffff', 'fill-opacity': 0.92, stroke: '#cbd5e1', 'stroke-width': 1 }));
      items.forEach((it, idx) => {
        const ci = Math.floor(idx / nrows), ri = idx % nrows;
        const ix = lx0 + 14 + ci * colW, iy = ly0 + 16 + ri * rowH;
        if (it.kind === 'circle') svg.appendChild(svgEl('circle', { cx: ix, cy: iy, r: 5, fill: it.color, stroke: '#0f172a', 'stroke-width': 0.9 }));
        else if (it.kind === 'square') svg.appendChild(svgEl('rect', { x: ix - 5, y: iy - 5, width: 10, height: 10, fill: '#fff', stroke: it.color, 'stroke-width': 1.6 }));
        else svg.appendChild(svgEl('line', { x1: ix - 7, y1: iy, x2: ix + 7, y2: iy, stroke: it.color, 'stroke-width': 1.5, 'stroke-dasharray': '3,2' }));
        const lt = svgEl('text', { x: ix + 12, y: iy + 3.5, 'font-size': 10.5, fill: '#1e293b', 'font-family': 'Arial, Microsoft YaHei' });
        lt.textContent = it.label;
        svg.appendChild(lt);
      });
    }
  }

  // ============================================================================
  // Interactive Rotatable 3D Antigenic Canvas (with Vertical Floor Drop-Lines!)
  // ============================================================================
  function draw3DCanvas() {
    if (!AG.racmacs || !AG.racmacs.coords_3d.length) return;
    const cv = $('ag-canvas-3d');
    const W = cv.clientWidth, H = cv.clientHeight;
    if (W < 20 || H < 20) return;
    const dpr = Math.min(window.devicePixelRatio || 1, 2.5);
    const tW = Math.round(W * dpr), tH = Math.round(H * dpr);
    if (cv.width !== tW || cv.height !== tH) { cv.width = tW; cv.height = tH; }
    const ctx = cv.getContext('2d');
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.fillStyle = '#ffffff';
    ctx.fillRect(0, 0, W, H);

    const pts = AG.racmacs.coords_3d;
    const showSera = $('ag-show-sera').checked;
    const showDrop = $('ag-show-drop').checked;
    const showLbl = $('ag-show-labels').checked;

    const xs = pts.map(p => p.X), ys = pts.map(p => p.Y), zs = pts.map(p => p.Z);
    const cx = (Math.min(...xs) + Math.max(...xs)) / 2;
    const cy = (Math.min(...ys) + Math.max(...ys)) / 2;
    const zMin = Math.floor(Math.min(...zs)) - 0.6;
    const cz = (zMin + Math.max(...zs)) / 2;
    const span = Math.max(Math.max(...xs) - Math.min(...xs), Math.max(...ys) - Math.min(...ys), Math.max(...zs) - zMin, 2);
    const sc = Math.min(W, H) * 0.62 / span;

    const az = AG.azim * Math.PI / 180, el = AG.elev * Math.PI / 180;
    const proj = (x, y, z) => {
      const dx = x - cx, dy = y - cy, dz = z - cz;
      const x1 = -dx * Math.sin(az) + dy * Math.cos(az);
      const y1 = -dx * Math.cos(az) * Math.sin(el) - dy * Math.sin(az) * Math.sin(el) + dz * Math.cos(el);
      const depth = dx * Math.cos(az) * Math.cos(el) + dy * Math.sin(az) * Math.cos(el) + dz * Math.sin(el);
      return { sx: W / 2 + x1 * sc, sy: H / 2 - y1 * sc, depth };
    };

    // Draw subtle 1-AU floor grid at z = zMin
    const x0 = Math.floor(Math.min(...xs)) - 1, x1 = Math.ceil(Math.max(...xs)) + 1;
    const y0 = Math.floor(Math.min(...ys)) - 1, y1 = Math.ceil(Math.max(...ys)) + 1;
    ctx.strokeStyle = '#e2e8f0'; ctx.lineWidth = 0.9;
    for (let gx = x0; gx <= x1; gx++) {
      const a = proj(gx, y0, zMin), b = proj(gx, y1, zMin);
      ctx.beginPath(); ctx.moveTo(a.sx, a.sy); ctx.lineTo(b.sx, b.sy); ctx.stroke();
    }
    for (let gy = y0; gy <= y1; gy++) {
      const a = proj(x0, gy, zMin), b = proj(x1, gy, zMin);
      ctx.beginPath(); ctx.moveTo(a.sx, a.sy); ctx.lineTo(b.sx, b.sy); ctx.stroke();
    }

    const items = pts.filter(p => showSera || p.Type === 'Antigen').map(p => ({ p, pr: proj(p.X, p.Y, p.Z), fl: proj(p.X, p.Y, zMin) }));
    items.sort((a, b) => a.pr.depth - b.pr.depth);

    items.forEach(({ p, pr, fl }) => {
      const col = AG.groupColors[AG.groupMap[p.Name]] || '#1f6fa8';
      if (showDrop && p.Type === 'Antigen') {
        ctx.save();
        ctx.strokeStyle = col; ctx.globalAlpha = 0.4; ctx.setLineDash([2, 3]); ctx.lineWidth = 1.1;
        ctx.beginPath(); ctx.moveTo(fl.sx, fl.sy); ctx.lineTo(pr.sx, pr.sy); ctx.stroke();
        ctx.restore();
      }
      if (p.Type === 'Serum') {
        ctx.strokeStyle = col; ctx.lineWidth = 2.0;
        ctx.strokeRect(pr.sx - 6, pr.sy - 6, 12, 12);
      } else {
        ctx.beginPath(); ctx.arc(pr.sx, pr.sy, 7.2, 0, Math.PI * 2);
        ctx.fillStyle = col; ctx.fill();
        ctx.strokeStyle = '#0f172a'; ctx.lineWidth = 1.1; ctx.stroke();
        if (showLbl) {
          ctx.font = '600 10.5px Arial, Microsoft YaHei';
          ctx.fillStyle = '#0f172a'; ctx.textAlign = 'center';
          ctx.fillText(p.Name, pr.sx, pr.sy - 11);
        }
      }
    });

    $('ag-3d-angle-lbl').textContent = `俯仰 ${Math.round(AG.elev)}° · 方位 ${Math.round(AG.azim)}°`;
  }

  // ============================================================================
  // Wire up Antigenic Events
  // ============================================================================
  document.addEventListener('DOMContentLoaded', () => {
    document.querySelectorAll('[data-ag-view]').forEach(btn => {
      btn.addEventListener('click', () => {
        document.querySelectorAll('[data-ag-view]').forEach(b => b.classList.toggle('active', b === btn));
        AG.activeView = btn.dataset.agView;
        $('ag-stage-2d').style.display = AG.activeView === '2d' ? 'block' : 'none';
        $('ag-stage-3d').style.display = AG.activeView === '3d' ? 'block' : 'none';
        $('ag-stage-table').style.display = AG.activeView === 'table' ? 'block' : 'none';
        if (AG.activeView === '3d') setTimeout(draw3DCanvas, 30);
      });
    });

    $('ag-btn-open').addEventListener('click', () => $('ag-file-hi').click());
    $('ag-file-hi').addEventListener('change', async e => {
      const f = e.target.files[0]; if (!f) return;
      const fd = new FormData();
      fd.append('hi_file', f);
      try {
        AG.drifts = [];
        const data = await apiForm('/api/antigenic/parse', fd);
        onHiParsed(data);
        toast(`已自动识别 ${data.n_antigens} 株抗原 × ${data.n_sera} 份血清！点击「▶ 运行 Racmacs」开始制图`);
      } catch (err) { toast(err.message, true); }
    });

    $('ag-btn-demo').addEventListener('click', async () => {
      try {
        AG.drifts = [];
        const data = await apiJson('/api/antigenic/parse', { use_example: true });
        onHiParsed(data);
        toast('已载入模拟 14×8 交叉 HI 示例，正在自动运行 Racmacs 2D + 3D...');
        const rac = await apiJson('/api/antigenic/run', {
          dims_mode: $('ag-dims').value,
          n_opt: parseInt($('ag-restarts').value, 10),
          min_col_basis: $('ag-min-basis').value,
          run_dim_test: $('ag-dimtest').checked,
        });
        onRacmacsDone(rac);
        toast('Racmacs 2D + 3D 抗原图谱计算完成！可拖动 2D 标签或切换 3D 旋转');
      } catch (err) { toast(err.message, true); }
    });

    $('ag-btn-run').addEventListener('click', async () => {
      if (!AG.parsed) return toast('请先上传 HI 表格或载入示例', true);
      toast('正在调用本地 R Racmacs 优化抗原图谱，请稍候...');
      try {
        const rac = await apiJson('/api/antigenic/run', {
          dims_mode: $('ag-dims').value,
          n_opt: parseInt($('ag-restarts').value, 10),
          min_col_basis: $('ag-min-basis').value,
          run_dim_test: $('ag-dimtest').checked,
        });
        onRacmacsDone(rac);
        toast('Racmacs 抗原图谱优化完成！');
      } catch (err) { toast(err.message, true); }
    });

    $('ag-btn-render-3d').addEventListener('click', async () => {
      if (!AG.racmacs || !AG.racmacs.coords_3d.length) return toast('请先运行包含 3D 的 Racmacs 计算', true);
      toast('正在按当前 3D 旋转视角生成图六样式高清矢量 SVG/PNG...');
      try {
        const res = await apiJson('/api/antigenic/render_3d', {
          group_map: AG.groupMap,
          group_colors: AG.groupColors,
          elev: AG.elev,
          azim: AG.azim,
          show_sera: $('ag-show-sera').checked,
          show_droplines: $('ag-show-drop').checked,
          show_labels: $('ag-show-labels').checked,
          point_size: parseFloat($('ag-pt-sz').value) * 15,
          font_size: parseFloat($('ag-font-sz').value) * 0.88,
        });
        $('ag-3d-img-box').innerHTML = `<img src="${res.png_url}" style="max-width:100%;max-height:100%;object-fit:contain">`;
        $('ag-3d-dl-svg').style.display = 'inline-block';
        $('ag-3d-dl-svg').href = res.svg_url + '&download=1';
        $('ag-3d-dl-png').style.display = 'inline-block';
        $('ag-3d-dl-png').href = res.png_url + '&download=1';
        toast('高清 3D 抗原图（图六样式）已生成！');
      } catch (err) { toast(err.message, true); }
    });

    $('ag-btn-add-drift').addEventListener('click', () => {
      const c = $('ag-drift-sel').value;
      if (!c) return;
      AG.drifts.push({ center: c, radius: parseFloat($('ag-drift-r').value) || 2.0, color: $('ag-drift-col').value });
      renderDriftList();
      render2DMap();
    });

    ['ag-restarts', 'ag-xlab', 'ag-ylab', 'ag-show-grid', 'ag-show-scale', 'ag-show-sera',
     'ag-show-labels', 'ag-show-drop', 'ag-show-legend', 'ag-pt-sz', 'ag-font-sz']
      .forEach(id => $(id).addEventListener('input', () => {
        $('ag-restarts-v').textContent = $('ag-restarts').value;
        render2DMap();
        draw3DCanvas();
      }));

    // 3D canvas pointer drag rotation + ResizeObserver + tab-switch redraw
    const cv3 = $('ag-canvas-3d');
    cv3.addEventListener('pointerdown', e => {
      e.preventDefault();
      cv3.setPointerCapture(e.pointerId);
      AG.dragging3d = true; AG.lastX3 = e.clientX; AG.lastY3 = e.clientY;
      cv3.style.cursor = 'grabbing';
    });
    cv3.addEventListener('pointermove', e => {
      if (!AG.dragging3d) return;
      AG.azim = (AG.azim - (e.clientX - AG.lastX3) * 0.65 + 360) % 360;
      AG.elev = Math.max(-85, Math.min(85, AG.elev + (e.clientY - AG.lastY3) * 0.5));
      AG.lastX3 = e.clientX; AG.lastY3 = e.clientY;
      draw3DCanvas();
    });
    const endAg3 = e => {
      if (!AG.dragging3d) return;
      AG.dragging3d = false; cv3.style.cursor = 'grab';
      try { cv3.releasePointerCapture(e.pointerId); } catch (_) {}
    };
    cv3.addEventListener('pointerup', endAg3);
    cv3.addEventListener('pointercancel', endAg3);
    window.addEventListener('cau:tab-switched', e => {
      if (e.detail && e.detail.tab === 'antigenic' && AG.activeView === '3d') {
        requestAnimationFrame(() => draw3DCanvas());
      }
    });
    if (window.ResizeObserver) {
      new ResizeObserver(() => {
        if (AG.racmacs && AG.activeView === '3d') draw3DCanvas();
      }).observe(cv3.parentElement);
    }

    $('ag-btn-svg').addEventListener('click', () => {
      if (AG.activeView === '3d' && $('ag-3d-dl-svg').style.display !== 'none') {
        window.open($('ag-3d-dl-svg').href, '_blank');
      } else {
        downloadSvgElement($('ag-svg-2d'), 'Antigenic_Map_2D.svg');
      }
    });
    $('ag-btn-png').addEventListener('click', () => {
      if (AG.activeView === '3d' && $('ag-3d-dl-png').style.display !== 'none') {
        window.open($('ag-3d-dl-png').href, '_blank');
      } else {
        downloadSvgAsPng($('ag-svg-2d'), 'Antigenic_Map_2D.png', 3);
      }
    });
  });
})();
