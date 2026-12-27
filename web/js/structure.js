/* structure.js -- Zero-atom-limit interactive 3D crystal structure viewer (360° drag-rotate +
 * free canvas pan + wheel zoom + click-to-pick), interactive PyMOL molecular surface viewport
 * (pan/zoom + live 3D drag-to-rotate with auto PyMOL re-render), and A->B mutation physicochemical simulator!
 */
(() => {
  const AA20 = 'ACDEFGHIKLMNPQRSTVWY'.split('');
  const ST = {
    parsed: null,
    activeView: 'interactive', // 'interactive' | 'surface' | 'physchem'
    interactMode: 'rotate',    // 'rotate' | 'pan'
    rotY: 16,
    rotX: 0,
    zoom: 1.0,
    panX: 0,
    panY: 0,
    // Interactive PyMOL surface viewport transform state
    surfZoom: 1.0,
    surfPanX: 0,
    surfPanY: 0,
    surfRendered: false,
    surfBusy: false,
    // Runtime caches
    rafPending: false,
    projected2D: [],
    regions: [],
    markers: [],     // { pos, label, color }
    simQueue: [],    // { pos, wt_aa, mut_aa }
    lastPcResult: null,
  };

  function wrapAngle(deg) {
    let a = ((deg + 180) % 360 + 360) % 360 - 180;
    return a;
  }

  function parseRanges(str) {
    const out = new Set();
    String(str || '').split(/[,;\s]+/).forEach(tok => {
      if (!tok) return;
      if (tok.includes('-')) {
        let [a, b] = tok.split('-').map(Number);
        if (!Number.isFinite(a) || !Number.isFinite(b)) return;
        if (a > b) [a, b] = [b, a];
        for (let p = a; p <= b; p++) out.add(p);
      } else {
        const p = Number(tok);
        if (Number.isFinite(p)) out.add(p);
      }
    });
    return out;
  }

  function syncAngleReadout() {
    const ry = Math.round(ST.rotY);
    const rx = Math.round(ST.rotX);
    if ($('st-rot-y')) $('st-rot-y').value = ry;
    if ($('st-rot-x')) $('st-rot-x').value = rx;
    const zPct = Math.round((ST.activeView === 'surface' ? ST.surfZoom : ST.zoom) * 100);
    if ($('st-rot-readout')) {
      $('st-rot-readout').textContent = `Y: ${ry}° · X: ${rx}° · ${zPct}%`;
    }
  }

  function setInteractMode(mode) {
    ST.interactMode = mode === 'pan' ? 'pan' : 'rotate';
    $('st-mode-rotate').classList.toggle('active', ST.interactMode === 'rotate');
    $('st-mode-pan').classList.toggle('active', ST.interactMode === 'pan');
    const s3 = $('st-stage-3d');
    s3.classList.toggle('rotate-mode', ST.interactMode === 'rotate');
    const sv = $('st-surface-viewport');
    sv.classList.toggle('rotate-mode', ST.interactMode === 'rotate');
    sv.classList.toggle('pan-mode', ST.interactMode === 'pan');
  }

  function loadSubtypeRegions(sub) {
    const p = (window.CAU.presets && window.CAU.presets[sub]) || {
      regions: [
        { name: 'Site A', ranges: '116-143', header_color: '#B9EA5B' },
        { name: 'Site B', ranges: '152-158, 184-192, 194-197', header_color: '#E598EC' },
        { name: 'Site C', ranges: '39-40, 43-44, 268-274, 276', header_color: '#F3A333' },
        { name: 'Site D', ranges: '165, 199-206, 212, 214-218, 220-225, 240', header_color: '#6CE0EE' },
        { name: 'Site E', ranges: '53-54, 66, 68-73, 83-85', header_color: '#9FB8E3' },
      ],
    };
    ST.regions = p.regions.map(r => ({ name: r.name, ranges: r.ranges, color: r.header_color || r.color || '#B9EA5B' }));
    renderStRegionsList();
  }

  function renderStRegionsList() {
    const host = $('st-regions-list');
    host.innerHTML = ST.regions.map((r, i) => `
      <div class="item-chip">
        <div style="display:flex;align-items:center;gap:6px;flex:1;min-width:0">
          <input type="color" value="${r.color}" data-str-col="${i}" style="width:22px;height:20px">
          <span style="font-weight:600">${r.name}</span>
          <input type="text" value="${r.ranges}" data-str-rng="${i}" style="flex:1;min-height:22px;padding:1px 5px;font-size:11px;font-family:Consolas">
        </div>
      </div>
    `).join('');
    host.querySelectorAll('[data-str-col]').forEach(el => el.addEventListener('input', e => {
      ST.regions[Number(e.target.dataset.strCol)].color = e.target.value;
      scheduleDraw3D();
    }));
    host.querySelectorAll('[data-str-rng]').forEach(el => el.addEventListener('change', e => {
      ST.regions[Number(e.target.dataset.strRng)].ranges = e.target.value;
      scheduleDraw3D();
    }));
  }

  function renderMarkersList() {
    const host = $('st-mk-list');
    if (!ST.markers.length) {
      host.innerHTML = '<div style="color:var(--muted);font-size:12px">暂无手动标记位点（可点击 3D 结构或手动输入添加）</div>';
      return;
    }
    host.innerHTML = ST.markers.map((m, i) => `
      <div class="item-chip">
        <div style="display:flex;align-items:center;gap:6px">
          <input type="color" value="${m.color}" data-mk-col="${i}" style="width:22px;height:20px">
          <b>${m.label}</b> <span style="color:var(--muted)">(pos ${m.pos})</span>
        </div>
        <button class="sm subtle" data-mk-del="${i}" style="padding:1px 5px">✕</button>
      </div>
    `).join('');
    host.querySelectorAll('[data-mk-col]').forEach(el => el.addEventListener('input', e => {
      ST.markers[Number(e.target.dataset.mkCol)].color = e.target.value;
      scheduleDraw3D();
    }));
    host.querySelectorAll('[data-mk-del]').forEach(el => el.addEventListener('click', e => {
      ST.markers.splice(Number(e.target.dataset.mkDel), 1);
      renderMarkersList();
      scheduleDraw3D();
    }));
  }

  function onStructureLoaded(parsed) {
    ST.parsed = parsed;
    ST.panX = 0; ST.panY = 0; ST.zoom = 1.0;
    ST.rotY = 16; ST.rotX = 0;
    const sm = parsed.summary;
    $('st-filename').textContent = `${sm.file_name} (${sm.total_atoms_in_file.toLocaleString()} 原子 → ${sm.assembly_residues_rendered} 残基高速渲染)`;
    $('st-empty').style.display = 'none';
    $('st-canvas').style.display = 'block';

    $('st-summary-kv').innerHTML = `
      <span>结构文件</span><span>${sm.file_name}</span>
      <span>原始 PDB 原子数</span><span>${sm.total_atoms_in_file.toLocaleString()}</span>
      <span>三聚体渲染残基</span><span>${sm.assembly_residues_rendered}</span>
      <span>主链 / 链列表</span><span>${sm.primary_chain} (${sm.chains.join(',')})</span>
      <span>分子量 / 等电点</span><span>${sm.mw_kda} kDa · pI ${sm.pi}</span>
      <span>pH 7.4 净电荷</span><span>${sm.net_charge > 0 ? '+' : ''}${sm.net_charge}</span>
    `;

    $('st-base-metrics').innerHTML = [
      ['主链长度', `${sm.length} aa`, `链 ${sm.primary_chain}`],
      ['分子量 (MW)', `${sm.mw_kda} kDa`, '精确残基加和'],
      ['理论等电点 (pI)', `${sm.pi}`, 'Henderson-Hasselbalch'],
      ['净电荷 (pH 7.4)', `${sm.net_charge > 0 ? '+' : ''}${sm.net_charge}`, `K/R=${sm.n_basic_KR} · D/E=${sm.n_acidic_DE}`],
      ['疏水性 (GRAVY)', `${sm.gravy}`, `疏水占比 ${sm.hydrophobic_pct}%`],
      ['脂肪族指数', `${sm.aliphatic_index}`, `芳香族 ${sm.aromatic_pct}%`],
    ].map(([l, v, s]) => `<div class="metric-box"><div class="m-lbl">${l}</div><div class="m-val">${v}</div><div class="m-sub">${s}</div></div>`).join('');

    $('st-sim-pos').innerHTML = parsed.primary_residues.map(r => {
      const pShow = r.mature_pos !== null ? r.mature_pos : r.pdb_resid;
      return `<option value="${pShow}" data-aa="${r.aa}">${pShow} (${r.aa} · PDB ${r.pdb_resid} · ${r.exposure.split(' ')[0]})</option>`;
    }).join('');
    updateSimWtLabel();

    if (!ST.regions.length) loadSubtypeRegions($('st-subtype').value);
    syncAngleReadout();
    requestAnimationFrame(() => drawInteractive3D());
  }

  function updateSimWtLabel() {
    const sel = $('st-sim-pos');
    const opt = sel.options[sel.selectedIndex];
    $('st-sim-wt').textContent = opt ? opt.dataset.aa : '—';
  }

  // ============================================================================
  // Ultra-Fast Centered 3D Residue Renderer (Zero DPI Drift, Smooth 360° + Pan!)
  // ============================================================================
  function render3DToCanvas(cv, opts = {}) {
    if (!ST.parsed || !cv) return;
    const W = cv.clientWidth;
    const H = cv.clientHeight;
    if (W < 20 || H < 20) return;

    const dpr = Math.min(window.devicePixelRatio || 1, 2.5);
    const targetW = Math.round(W * dpr);
    const targetH = Math.round(H * dpr);
    if (cv.width !== targetW || cv.height !== targetH) {
      cv.width = targetW;
      cv.height = targetH;
    }

    const ctx = cv.getContext('2d');
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    const ghostMode = Boolean(opts.ghostMode);
    if (ghostMode) {
      ctx.clearRect(0, 0, W, H);
    } else {
      ctx.fillStyle = '#ffffff';
      ctx.fillRect(0, 0, W, H);
    }

    const regPosColor = {};
    ST.regions.forEach(reg => parseRanges(reg.ranges).forEach(p => { regPosColor[String(p)] = reg.color; }));
    const mkColor = {}, mkLabel = {};
    ST.markers.forEach(m => { mkColor[String(m.pos)] = m.color; mkLabel[String(m.pos)] = m.label; });

    const ty = ST.rotY * Math.PI / 180;
    const tx = ST.rotX * Math.PI / 180;
    const cy = Math.cos(ty), sy = Math.sin(ty);
    const cx = Math.cos(tx), sx = Math.sin(tx);

    const ca = ST.parsed.trimer_ca;
    const trimerOn = $('st-trimer').checked;
    const primCh = ST.parsed.summary.primary_chain;
    const activePts = trimerOn ? ca : ca.filter(r => r.chain === 'A' || r.chain === 'B' || r.orig_chain === primCh);
    if (!activePts.length) return;

    // Exact bounding-sphere centering so molecule ALWAYS stays dead-center & never wobbles when rotating!
    let mx = 0, my = 0, mz = 0;
    for (let i = 0; i < activePts.length; i++) {
      mx += activePts[i].x; my += activePts[i].y; mz += activePts[i].z;
    }
    mx /= activePts.length; my /= activePts.length; mz /= activePts.length;

    let boundR = 12;
    const proj = new Array(activePts.length);
    for (let i = 0; i < activePts.length; i++) {
      const r = activePts[i];
      const dx = r.x - mx, dy = r.y - my, dz = r.z - mz;
      const dist = Math.hypot(dx, dy, dz);
      if (dist > boundR) boundR = dist;
      // Rotate Y (horizontal yaw) then X (vertical pitch)
      const x1 = dx * cy + dz * sy;
      const z1 = -dx * sy + dz * cy;
      const y2 = dy * cx - z1 * sx;
      const z2 = dy * sx + z1 * cx;
      proj[i] = { r, x: x1, y: y2, z: z2 };
    }

    const zoom = opts.zoom !== undefined ? opts.zoom : ST.zoom;
    const panX = opts.panX !== undefined ? opts.panX : ST.panX;
    const panY = opts.panY !== undefined ? opts.panY : ST.panY;

    const scale = (Math.min(W, H) * 0.43 / boundR) * zoom;
    const midX = W / 2 + panX;
    const midY = H / 2 + panY;

    let zMin = Infinity, zMax = -Infinity;
    for (let i = 0; i < proj.length; i++) {
      if (proj[i].z < zMin) zMin = proj[i].z;
      if (proj[i].z > zMax) zMax = proj[i].z;
    }
    const zSpan = Math.max(1e-4, zMax - zMin);

    proj.sort((a, b) => a.z - b.z);
    if (!ghostMode) ST.projected2D = [];

    for (let i = 0; i < proj.length; i++) {
      const p = proj[i];
      const px = midX + p.x * scale;
      const py = midY - p.y * scale;
      const zn = (p.z - zMin) / zSpan;
      const mKey = p.r.mature_pos !== null && p.r.mature_pos !== undefined ? String(p.r.mature_pos) : p.r.resid;

      let baseCol = '#dce3ea';
      let rad = Math.max(3.8, 2.35 * scale);
      let isMarked = false;

      if (p.r.orig_chain === primCh && mkColor[mKey]) {
        baseCol = mkColor[mKey];
        rad = Math.max(5.5, 3.05 * scale);
        isMarked = true;
      } else if (p.r.orig_chain === primCh && regPosColor[mKey]) {
        baseCol = regPosColor[mKey];
        rad = Math.max(4.4, 2.55 * scale);
      } else if (p.r.orig_chain !== primCh) {
        baseCol = '#cbd5e1';
        rad = Math.max(3.6, 2.2 * scale);
      }

      const grad = ctx.createRadialGradient(px - rad * 0.32, py - rad * 0.32, rad * 0.1, px, py, rad);
      grad.addColorStop(0, '#ffffff');
      grad.addColorStop(0.28, baseCol);
      grad.addColorStop(1, isMarked ? '#7f1d1d' : '#64748b');

      ctx.globalAlpha = (ghostMode ? 0.72 : 1.0) * (0.62 + 0.38 * zn);
      ctx.beginPath();
      ctx.arc(px, py, rad, 0, Math.PI * 2);
      ctx.fillStyle = grad;
      ctx.fill();
      if (isMarked) {
        ctx.strokeStyle = '#0f172a';
        ctx.lineWidth = 1.2;
        ctx.stroke();
      }
      if (!ghostMode) ST.projected2D.push({ px, py, rad, r: p.r, z: p.z, mKey, isMarked });
    }

    ctx.globalAlpha = 1.0;
    if (!ghostMode) {
      const bestFront = {};
      ST.projected2D.filter(d => d.isMarked).forEach(d => {
        if (!bestFront[d.mKey] || d.z > bestFront[d.mKey].z) bestFront[d.mKey] = d;
      });
      Object.values(bestFront).forEach(d => {
        const lbl = mkLabel[d.mKey] || d.mKey;
        const isLeft = d.px < midX;
        const tx2 = isLeft ? d.px - 44 : d.px + 44;
        ctx.strokeStyle = '#0f172a';
        ctx.lineWidth = 1.4;
        ctx.beginPath(); ctx.moveTo(d.px, d.py); ctx.lineTo(tx2, d.py); ctx.stroke();
        ctx.beginPath(); ctx.arc(d.px, d.py, 4, 0, Math.PI * 2);
        ctx.fillStyle = '#0f172a'; ctx.fill();
        ctx.strokeStyle = '#ffffff'; ctx.lineWidth = 1.5; ctx.stroke();
        ctx.font = '700 12.5px Arial, Microsoft YaHei';
        ctx.fillStyle = '#0f172a';
        ctx.textAlign = isLeft ? 'right' : 'left';
        ctx.textBaseline = 'middle';
        ctx.fillText(lbl, isLeft ? tx2 - 6 : tx2 + 6, d.py);
      });
    }
    syncAngleReadout();
  }

  function drawInteractive3D() {
    render3DToCanvas($('st-canvas'), { ghostMode: false });
  }

  function scheduleDraw3D() {
    if (ST.rafPending) return;
    ST.rafPending = true;
    requestAnimationFrame(() => {
      ST.rafPending = false;
      drawInteractive3D();
    });
  }

  // ============================================================================
  // Interactive PyMOL Molecular Surface Renderer + Pan/Zoom + Drag-to-Rotate!
  // ============================================================================
  function applySurfaceTransform() {
    const img = $('st-surface-img');
    if (!img) return;
    img.style.transform = `translate(${ST.surfPanX.toFixed(1)}px, ${ST.surfPanY.toFixed(1)}px) scale(${ST.surfZoom.toFixed(3)})`;
    syncAngleReadout();
  }

  async function renderPyMolSurface(switchTab = true) {
    if (!ST.parsed) return toast('请先载入晶体结构（可点击「载入内置 2FK0 三聚体」）', true);
    if (ST.surfBusy) return;
    ST.surfBusy = true;

    if (switchTab && ST.activeView !== 'surface') {
      document.querySelector('[data-st-view="surface"]').click();
    }
    const img = $('st-surface-img');
    const ph = $('st-surface-placeholder');
    const hud = $('st-surface-hud');
    const meta = $('st-surface-meta');

    if (ST.surfRendered) {
      img.style.opacity = '0.45';
    } else {
      ph.style.display = 'block';
      ph.innerHTML = '<div style="color:var(--accent);font-weight:600">正在调用本地 PyMOL 进行正交光线追踪与零交叉引线排版（约 3–6 秒）...</div>';
    }
    hud.style.display = 'flex';
    meta.textContent = `正在渲染 PyMOL (Y=${Math.round(ST.rotY)}°, X=${Math.round(ST.rotX)}°)...`;

    try {
      const res = await apiJson('/api/structure/render_surface', {
        regions: ST.regions,
        markers: ST.markers,
        rot_y: ST.rotY,
        rot_x: ST.rotX,
        quality: $('st-quality').value,
        representation: $('st-rep').value,
        trimer_mode: $('st-trimer').checked,
        show_legend: $('st-legend').checked,
      });
      ST.surfRendered = true;
      ph.style.display = 'none';
      img.src = res.png_url;
      img.style.display = 'block';
      img.style.opacity = '1';
      applySurfaceTransform();
      meta.textContent = `${res.used_pymol ? 'PyMOL 光线追踪' : 'Python 回退'} · Y:${Math.round(ST.rotY)}° X:${Math.round(ST.rotX)}° · 锚定 ${res.n_anchored_markers}/${res.total_markers} · 左键按当前模式旋转/平移 · 右键切换`;
      $('st-dl-svg').style.display = 'inline-block';
      $('st-dl-svg').href = res.svg_url + '&download=1';
      $('st-dl-png').style.display = 'inline-block';
      $('st-dl-png').href = res.png_url + '&download=1';
      toast(`PyMOL 表面图渲染完成（Y=${Math.round(ST.rotY)}°, X=${Math.round(ST.rotX)}°）`);
    } catch (err) {
      if (!ST.surfRendered) {
        ph.style.display = 'block';
        ph.innerHTML = `<div style="color:var(--danger)">${err.message}</div>`;
      } else {
        img.style.opacity = '1';
      }
      meta.textContent = `渲染失败：${err.message}`;
      toast(err.message, true);
    } finally {
      ST.surfBusy = false;
    }
  }

  // ============================================================================
  // Physicochemical Mutation Simulator Runner
  // ============================================================================
  async function runPhysicochemSim() {
    if (!ST.parsed || !ST.simQueue.length) {
      $('st-pc-tbody').innerHTML = '<tr><td colspan="13" style="text-align:center;color:var(--muted);padding:18px">在右侧选择位点与突变后点击「＋ 加入突变并计算」</td></tr>';
      $('st-pc-chain-delta').innerHTML = '';
      return;
    }
    try {
      const res = await apiJson('/api/structure/physicochem', {
        ph: parseFloat($('st-sim-ph').value),
        mutations: ST.simQueue,
      });
      ST.lastPcResult = res;
      const cd = res.chain_delta;
      const fmtS = v => (v > 0 ? `+${v}` : String(v));
      $('st-pc-chain-delta').innerHTML = `
        <div class="info-card" style="margin:0;display:flex;gap:18px;flex-wrap:wrap;align-items:center">
          <strong>累积突变对整条链的影响（pH ${res.ph}）：</strong>
          <span>净电荷：${res.chain_before.net_charge} → <b>${res.chain_after.net_charge}</b> (<b style="color:${cd.delta_net_charge !== 0 ? '#b91c1c' : 'var(--accent)'}">Δ = ${fmtS(cd.delta_net_charge)}</b>)</span>
          <span>等电点 pI：${res.chain_before.pi} → <b>${res.chain_after.pi}</b> (Δ = ${fmtS(cd.delta_pi)})</span>
          <span>GRAVY 疏水性：${res.chain_before.gravy} → <b>${res.chain_after.gravy}</b> (Δ = ${fmtS(cd.delta_gravy)})</span>
          <span>分子量变化：<b>${fmtS(cd.delta_mw_da)} Da</b></span>
        </div>`;

      $('st-pc-tbody').innerHTML = res.per_site.map(r => `
        <tr>
          <td><b>${r.mutation}</b></td>
          <td>${r.pdb_resid}</td>
          <td>${r.wt_class} → ${r.mut_class}</td>
          <td style="font-weight:700;color:${r.delta_charge > 0 ? '#1d4ed8' : (r.delta_charge < 0 ? '#dc2626' : '#475569')}">${r.charge_wt} → ${r.charge_mut} (${fmtS(r.delta_charge)})</td>
          <td>${r.hydropathy_wt} → ${r.hydropathy_mut} (${fmtS(r.delta_hydropathy)})</td>
          <td>${fmtS(r.delta_volume)}</td>
          <td>${fmtS(r.delta_asa)}</td>
          <td>${fmtS(r.delta_mw)}</td>
          <td><b>${r.grantham_dist}</b> (${r.grantham_class.split(' ')[0]})</td>
          <td>${r.blosum62}</td>
          <td>${r.exposure} (${r.neighbors_10A})</td>
          <td style="font-size:11px">Σq=${r.local_env_charge_10A}; ${r.nearby_charged}</td>
          <td>${r.glycan_effect}</td>
        </tr>
      `).join('');
    } catch (err) { toast(err.message, true); }
  }

  // ============================================================================
  // Wire up Structure & Physicochem Events
  // ============================================================================
  document.addEventListener('DOMContentLoaded', () => {
    $('st-sim-mut').innerHTML = AA20.map(a => `<option value="${a}">${a}</option>`).join('');

    // Subtab switcher
    document.querySelectorAll('[data-st-view]').forEach(btn => {
      btn.addEventListener('click', () => {
        document.querySelectorAll('[data-st-view]').forEach(b => b.classList.toggle('active', b === btn));
        const v = btn.dataset.stView;
        ST.activeView = v;
        $('st-stage-3d').style.display = v === 'interactive' ? 'block' : 'none';
        $('st-stage-surface').style.display = v === 'surface' ? 'block' : 'none';
        $('st-stage-physchem').style.display = v === 'physchem' ? 'block' : 'none';
        $('st-canvas-toolbar').style.display = v === 'physchem' ? 'none' : 'flex';
        if (v === 'interactive') requestAnimationFrame(() => drawInteractive3D());
        if (v === 'surface') applySurfaceTransform();
      });
    });

    // Redraw cleanly whenever main tab switches back to structure or stage resizes!
    window.addEventListener('cau:tab-switched', e => {
      if (e.detail && e.detail.tab === 'structure' && ST.activeView === 'interactive') {
        requestAnimationFrame(() => drawInteractive3D());
      }
    });
    if (window.ResizeObserver) {
      const ro = new ResizeObserver(() => {
        if (ST.parsed && ST.activeView === 'interactive') scheduleDraw3D();
      });
      ro.observe($('st-stage-3d'));
    }

    // Mode toggle & quick view presets (works on BOTH 3D Preview and PyMOL Surface!)
    $('st-mode-rotate').addEventListener('click', () => setInteractMode('rotate'));
    $('st-mode-pan').addEventListener('click', () => setInteractMode('pan'));

    function applyPresetAngle(ry, rx) {
      ST.rotY = ry; ST.rotX = rx;
      if (ST.activeView === 'surface') {
        ST.surfPanX = 0; ST.surfPanY = 0; ST.surfZoom = 1.0;
        applySurfaceTransform();
        if (ST.parsed) renderPyMolSurface(false);
      } else {
        ST.panX = 0; ST.panY = 0;
        drawInteractive3D();
      }
    }
    $('st-view-front').addEventListener('click', () => applyPresetAngle(16, 0));
    $('st-view-side').addEventListener('click', () => applyPresetAngle(90, 0));
    $('st-view-top').addEventListener('click', () => applyPresetAngle(0, 90));
    $('st-view-reset').addEventListener('click', () => {
      ST.rotY = 16; ST.rotX = 0;
      ST.zoom = 1.0; ST.panX = 0; ST.panY = 0;
      ST.surfZoom = 1.0; ST.surfPanX = 0; ST.surfPanY = 0;
      if (ST.activeView === 'surface') {
        applySurfaceTransform();
      } else {
        drawInteractive3D();
      }
    });
    $('st-zoom-in').addEventListener('click', () => {
      if (ST.activeView === 'surface') {
        ST.surfZoom = Math.min(5.0, ST.surfZoom * 1.25);
        applySurfaceTransform();
      } else {
        ST.zoom = Math.min(5.0, ST.zoom * 1.25);
        drawInteractive3D();
      }
    });
    $('st-zoom-out').addEventListener('click', () => {
      if (ST.activeView === 'surface') {
        ST.surfZoom = Math.max(0.35, ST.surfZoom / 1.25);
        applySurfaceTransform();
      } else {
        ST.zoom = Math.max(0.35, ST.zoom / 1.25);
        drawInteractive3D();
      }
    });

    // Open PDB / Demo
    $('st-btn-open').addEventListener('click', () => $('st-file-pdb').click());
    $('st-file-pdb').addEventListener('change', async e => {
      const f = e.target.files[0]; if (!f) return;
      const fd = new FormData();
      fd.append('pdb_file', f);
      fd.append('subtype', $('st-subtype').value);
      try {
        const res = await apiForm('/api/structure/load', fd);
        onStructureLoaded(res);
        toast(`已高速解析 ${f.name}（${res.summary.total_atoms_in_file.toLocaleString()} 原子无卡顿！）`);
      } catch (err) { toast(err.message, true); }
    });

    $('st-btn-demo').addEventListener('click', async () => {
      $('st-subtype').value = 'H5';
      loadSubtypeRegions('H5');
      try {
        const res = await apiJson('/api/structure/load', { use_example: true, subtype: 'H5' });
        onStructureLoaded(res);
        if (!ST.markers.length) {
          ST.markers = [
            { pos: '123', label: 'P123S', color: '#e11d48' },
            { pos: '195', label: 'T195A', color: '#e11d48' },
            { pos: '83',  label: 'A83D',  color: '#e11d48' },
            { pos: '188', label: 'I188A', color: '#e11d48' },
            { pos: '136', label: 'P136S', color: '#e11d48' },
            { pos: '268', label: 'G268E', color: '#e11d48' },
            { pos: '273', label: 'H273Q', color: '#e11d48' },
          ];
          renderMarkersList();
          drawInteractive3D();
        }
        toast('已载入 H5 生物三聚体晶体结构 (2FK0)！');
      } catch (err) { toast(err.message, true); }
    });

    $('st-subtype').addEventListener('change', async () => {
      loadSubtypeRegions($('st-subtype').value);
      if (ST.parsed) {
        const res = await apiJson('/api/structure/load', { use_example: false, subtype: $('st-subtype').value });
        onStructureLoaded(res);
      }
    });

    // Manual marker add / demo / drag-and-drop site file import / cross-module linking
    async function importMarkersAndRender(rawSites, opts = {}) {
      const items = (rawSites || []).filter(s => s && String(s.pos || '').trim());
      if (!items.length) return toast('未在文件中解析到有效位点（需含 pos/位点号 或 P136S 突变标签）', true);

      const replace = opts.replace !== undefined ? opts.replace : $('st-import-replace').checked;
      const autoRender = opts.autoRender !== undefined ? opts.autoRender : $('st-import-autorender').checked;
      const sub = opts.subtype || $('st-subtype').value || 'H5';

      // Auto-load built-in crystal structure (2FK0) if none loaded yet so workflow is truly one-click!
      if (!ST.parsed) {
        try {
          if (['H5', 'H3', 'H9', 'Custom'].includes(sub)) $('st-subtype').value = sub;
          loadSubtypeRegions($('st-subtype').value);
          const res = await apiJson('/api/structure/load', { use_example: true, subtype: $('st-subtype').value });
          onStructureLoaded(res);
        } catch (err) {
          toast('自动载入内置晶体结构失败：' + err.message, true);
          return;
        }
      }

      if (replace) {
        ST.markers = [];
      }
      const existingByPos = new Map(ST.markers.map((m, idx) => [String(m.pos), idx]));
      items.forEach(s => {
        const mk = {
          pos: String(s.pos).trim(),
          label: String(s.label || s.pos).trim(),
          color: /^#[0-9a-fA-F]{6}$/.test(String(s.color || '')) ? s.color : '#e11d48',
          wt_aa: s.wt_aa || '',
          mut_aa: s.mut_aa || '',
        };
        if (existingByPos.has(mk.pos)) {
          ST.markers[existingByPos.get(mk.pos)] = mk;
        } else {
          existingByPos.set(mk.pos, ST.markers.length);
          ST.markers.push(mk);
        }
      });

      renderMarkersList();
      drawInteractive3D();
      const srcTxt = opts.sourceLabel ? `（来源：${opts.sourceLabel}）` : '';
      toast(`已导入 ${items.length} 个位点标记${srcTxt}${autoRender ? '，正在自动渲染 PyMOL 高清晶体图...' : ''}`);

      if (autoRender) {
        await renderPyMolSurface(true);
      }
    }

    function handleSiteFileObject(file) {
      if (!file) return;
      const reader = new FileReader();
      reader.onload = () => {
        const parsed = window.CAU.parseSitesFileText(reader.result, file.name);
        importMarkersAndRender(parsed, {
          replace: $('st-import-replace').checked,
          autoRender: $('st-import-autorender').checked,
          sourceLabel: file.name,
        });
      };
      reader.onerror = () => toast('读取位点文件失败', true);
      reader.readAsText(file, 'utf-8');
    }

    // Drag-and-drop & click upload zone
    const dz = $('st-site-dropzone');
    const fi = $('st-file-sites');
    if (dz && fi) {
      dz.addEventListener('click', () => fi.click());
      fi.addEventListener('change', e => {
        handleSiteFileObject(e.target.files[0]);
        e.target.value = '';
      });
      ['dragenter', 'dragover'].forEach(ev => dz.addEventListener(ev, e => {
        e.preventDefault(); e.stopPropagation();
        dz.classList.add('drag-over');
      }));
      ['dragleave', 'drop'].forEach(ev => dz.addEventListener(ev, e => {
        e.preventDefault(); e.stopPropagation();
        dz.classList.remove('drag-over');
      }));
      dz.addEventListener('drop', e => {
        const f = e.dataTransfer && e.dataTransfer.files && e.dataTransfer.files[0];
        if (f) handleSiteFileObject(f);
      });
    }
    // Also allow dropping a site CSV/JSON file directly onto the 3D preview or PyMOL surface stage!
    ['st-stage-3d', 'st-stage-surface'].forEach(stageId => {
      const el = $(stageId);
      if (!el) return;
      el.addEventListener('dragover', e => { e.preventDefault(); });
      el.addEventListener('drop', e => {
        e.preventDefault();
        const f = e.dataTransfer && e.dataTransfer.files && e.dataTransfer.files[0];
        if (f && /\.(csv|tsv|json|txt)$/i.test(f.name)) {
          handleSiteFileObject(f);
        }
      });
    });

    // Listen for one-click cross-module pushes from Variation / Selection modules
    window.addEventListener('cau:import-sites', e => {
      if (!e.detail) return;
      importMarkersAndRender(e.detail.sites, {
        subtype: e.detail.subtype,
        sourceLabel: e.detail.sourceLabel,
        replace: e.detail.replace,
        autoRender: e.detail.autoRender,
      });
    });

    $('st-btn-export-mks').addEventListener('click', () => {
      if (!ST.markers.length) return toast('当前没有标记位点可保存', true);
      const rows = ST.markers.map(m => {
        const mt = String(m.label || '').match(/^([A-Za-z])(\d+[A-Za-z]?)([A-Za-z])$/);
        return {
          pos: m.pos,
          label: m.label,
          color: m.color,
          wt_aa: m.wt_aa || (mt ? mt[1].toUpperCase() : ''),
          mut_aa: m.mut_aa || (mt ? mt[3].toUpperCase() : ''),
          region: '',
          source: 'Crystal Structure Markers',
          note: '',
        };
      });
      window.CAU.saveSitesFile(rows, `Crystal_Markers_${$('st-subtype').value}.csv`, '03_structure');
    });

    $('st-btn-mks-to-sim').addEventListener('click', () => {
      if (!ST.parsed) return toast('请先载入晶体结构', true);
      let added = 0;
      ST.markers.forEach(m => {
        let wt = m.wt_aa || '', mut = m.mut_aa || '';
        const mt = String(m.label || '').match(/^([A-Za-z])(\d+[A-Za-z]?)([A-Za-z])$/);
        if (mt) { wt = mt[1].toUpperCase(); mut = mt[3].toUpperCase(); }
        if (mut && /^[ACDEFGHIKLMNPQRSTVWY]$/.test(mut)) {
          ST.simQueue.push({ pos: String(m.pos), wt_aa: wt, mut_aa: mut });
          added++;
        }
      });
      if (!added) return toast('当前标记中未检测到 A136B 形式的氨基酸替换（请确保标签如 P136S）', true);
      document.querySelector('[data-st-view="physchem"]').click();
      runPhysicochemSim();
      toast(`已将 ${added} 个突变导入理化模拟器并完成计算！`);
    });

    $('st-btn-clear-mks').addEventListener('click', () => {
      ST.markers = [];
      renderMarkersList();
      scheduleDraw3D();
      toast('已清空全部位点标记');
    });

    $('st-btn-add-mk').addEventListener('click', () => {
      const pos = $('st-mk-pos').value.trim();
      if (!pos) return toast('请输入要标记的残基位点编号', true);
      const lbl = $('st-mk-label').value.trim() || pos;
      ST.markers.push({ pos, label: lbl, color: $('st-mk-color').value });
      $('st-mk-pos').value = '';
      $('st-mk-label').value = '';
      renderMarkersList();
      scheduleDraw3D();
    });
    $('st-btn-demo-mks').addEventListener('click', () => {
      ST.markers = [
        { pos: '83', label: 'A83N', color: '#e11d48' },
        { pos: '120', label: 'S120N', color: '#e11d48' },
        { pos: '136', label: 'P136S', color: '#e11d48' },
        { pos: '138', label: 'Q138K', color: '#e11d48' },
        { pos: '154', label: 'N154D', color: '#e11d48' },
        { pos: '189', label: 'K189N', color: '#e11d48' },
        { pos: '268', label: 'E268R', color: '#e11d48' },
        { pos: '273', label: 'N273Q', color: '#e11d48' },
      ];
      renderMarkersList();
      scheduleDraw3D();
    });

    $('st-btn-render-img4').addEventListener('click', () => renderPyMolSurface(true));

    // Physicochemical mutation simulator controls
    $('st-sim-pos').addEventListener('change', updateSimWtLabel);
    $('st-sim-ph').addEventListener('input', () => {
      $('st-sim-ph-v').textContent = parseFloat($('st-sim-ph').value).toFixed(1);
      if (ST.simQueue.length) runPhysicochemSim();
    });
    $('st-btn-sim-add').addEventListener('click', () => {
      if (!ST.parsed) return toast('请先载入晶体结构', true);
      const pos = $('st-sim-pos').value;
      const wt = $('st-sim-wt').textContent;
      const mut = $('st-sim-mut').value;
      ST.simQueue.push({ pos, wt_aa: wt, mut_aa: mut });
      document.querySelector('[data-st-view="physchem"]').click();
      runPhysicochemSim();
    });
    $('st-btn-sim-clear').addEventListener('click', () => { ST.simQueue = []; runPhysicochemSim(); });
    $('st-btn-sim-batch').addEventListener('click', () => {
      if (!ST.parsed) return toast('请先载入晶体结构', true);
      const tokens = $('st-sim-batch').value.split(/[,，;\s]+/).filter(Boolean);
      tokens.forEach(tok => {
        const m = tok.match(/^([A-Za-z])?(\d+[A-Za-z]?)([A-Za-z])$/);
        if (m) ST.simQueue.push({ wt_aa: m[1] ? m[1].toUpperCase() : '', pos: m[2], mut_aa: m[3].toUpperCase() });
      });
      document.querySelector('[data-st-view="physchem"]').click();
      runPhysicochemSim();
    });
    $('st-btn-export-pc-csv').addEventListener('click', () => {
      if (!ST.lastPcResult || !ST.lastPcResult.per_site.length) return toast('暂无可导出的理化计算结果', true);
      const cols = Object.keys(ST.lastPcResult.per_site[0]);
      const csv = [cols.join(','), ...ST.lastPcResult.per_site.map(r => cols.map(c => `"${String(r[c]).replace(/"/g, '""')}"`).join(','))].join('\n');
      downloadText('\uFEFF' + csv, 'mutation_physicochem_deltas.csv', 'text/csv;charset=utf-8');
    });

    // Right-hand rotation sliders (synced with BOTH 3D Preview and PyMOL Surface!)
    $('st-rot-y').addEventListener('input', e => { ST.rotY = parseFloat(e.target.value); scheduleDraw3D(); });
    $('st-rot-x').addEventListener('input', e => { ST.rotX = parseFloat(e.target.value); scheduleDraw3D(); });
    $('st-rot-y').addEventListener('change', () => { if (ST.activeView === 'surface' && ST.surfRendered) renderPyMolSurface(false); });
    $('st-rot-x').addEventListener('change', () => { if (ST.activeView === 'surface' && ST.surfRendered) renderPyMolSurface(false); });
    $('st-trimer').addEventListener('change', () => {
      scheduleDraw3D();
      if (ST.activeView === 'surface' && ST.surfRendered) renderPyMolSurface(false);
    });

    // ==========================================================================
    // Pointer Drag (Rotate 360° + Pan) & Wheel Zoom on View A (3D Preview Canvas)
    // ==========================================================================
    const cv = $('st-canvas');
    let dragA = null;
    cv.addEventListener('contextmenu', e => e.preventDefault());
    cv.addEventListener('pointerdown', e => {
      if (!ST.parsed) return;
      e.preventDefault();
      cv.setPointerCapture(e.pointerId);
      const invertMode = (e.button === 2 || e.shiftKey);
      const action = invertMode
        ? (ST.interactMode === 'rotate' ? 'pan' : 'rotate')
        : ST.interactMode;
      dragA = { id: e.pointerId, action, lastX: e.clientX, lastY: e.clientY, dist: 0, button: e.button };
      $('st-stage-3d').classList.add('dragging');
    });
    cv.addEventListener('pointermove', e => {
      if (!dragA || e.pointerId !== dragA.id) return;
      const dx = e.clientX - dragA.lastX;
      const dy = e.clientY - dragA.lastY;
      dragA.dist += Math.abs(dx) + Math.abs(dy);
      dragA.lastX = e.clientX;
      dragA.lastY = e.clientY;
      if (dragA.action === 'pan') {
        ST.panX += dx;
        ST.panY += dy;
      } else {
        ST.rotY = wrapAngle(ST.rotY + dx * 0.65);
        ST.rotX = wrapAngle(ST.rotX + dy * 0.65);
      }
      scheduleDraw3D();
    });
    function endDragA(e) {
      if (!dragA || e.pointerId !== dragA.id) return;
      const wasClick = (dragA.dist < 5 && dragA.button === 0);
      dragA = null;
      $('st-stage-3d').classList.remove('dragging');
      try { cv.releasePointerCapture(e.pointerId); } catch (_) {}

      if (wasClick && ST.projected2D.length) {
        const rect = cv.getBoundingClientRect();
        const mx = e.clientX - rect.left;
        const my = e.clientY - rect.top;
        let hit = null;
        for (let i = ST.projected2D.length - 1; i >= 0; i--) {
          const d = ST.projected2D[i];
          if (Math.hypot(d.px - mx, d.py - my) <= d.rad + 4) { hit = d; break; }
        }
        if (hit) {
          const pos = hit.mKey;
          $('st-mk-pos').value = pos;
          $('st-mk-label').value = `${hit.r.aa}${pos}`;
          $('st-sim-pos').value = pos;
          updateSimWtLabel();
          toast(`已点选残基：${hit.r.aa}${pos}（链 ${hit.r.chain} · PDB ${hit.r.resid}），可直接标记或模拟突变`);
        }
      }
    }
    cv.addEventListener('pointerup', endDragA);
    cv.addEventListener('pointercancel', endDragA);
    cv.addEventListener('wheel', e => {
      if (!ST.parsed) return;
      e.preventDefault();
      ST.zoom = Math.max(0.35, Math.min(5.0, ST.zoom * (e.deltaY < 0 ? 1.12 : 0.89)));
      scheduleDraw3D();
    }, { passive: false });

    // ==========================================================================
    // Pointer Drag (Pan/Zoom + Live 3D Ghost Rotate → Auto PyMOL Re-Render!) on View B
    // ==========================================================================
    const vp = $('st-surface-viewport');
    const ghost = $('st-surface-ghost');
    let dragB = null;
    vp.addEventListener('contextmenu', e => e.preventDefault());
    vp.addEventListener('pointerdown', e => {
      if (!ST.parsed) return;
      e.preventDefault();
      vp.setPointerCapture(e.pointerId);
      const invertMode = (e.button === 2 || e.shiftKey);
      const action = invertMode
        ? (ST.interactMode === 'rotate' ? 'pan' : 'rotate')
        : ST.interactMode;
      dragB = { id: e.pointerId, action, lastX: e.clientX, lastY: e.clientY, dist: 0 };
      vp.classList.add('dragging');
      if (action === 'rotate') {
        ghost.style.display = 'block';
        if (ST.surfRendered) $('st-surface-img').style.opacity = '0.25';
        render3DToCanvas(ghost, { ghostMode: true, panX: 0, panY: 0, zoom: 1.0 });
        $('st-surface-hud').style.display = 'flex';
        $('st-surface-meta').textContent = `拖动旋转视角中（松手自动调用 PyMOL 重渲染）· Y:${Math.round(ST.rotY)}° X:${Math.round(ST.rotX)}°`;
      }
    });
    vp.addEventListener('pointermove', e => {
      if (!dragB || e.pointerId !== dragB.id) return;
      const dx = e.clientX - dragB.lastX;
      const dy = e.clientY - dragB.lastY;
      dragB.dist += Math.abs(dx) + Math.abs(dy);
      dragB.lastX = e.clientX;
      dragB.lastY = e.clientY;
      if (dragB.action === 'pan') {
        ST.surfPanX += dx;
        ST.surfPanY += dy;
        applySurfaceTransform();
      } else {
        ST.rotY = wrapAngle(ST.rotY + dx * 0.65);
        ST.rotX = wrapAngle(ST.rotX + dy * 0.65);
        render3DToCanvas(ghost, { ghostMode: true, panX: 0, panY: 0, zoom: 1.0 });
        $('st-surface-meta').textContent = `拖动旋转视角中（松手自动调用 PyMOL 重渲染）· Y:${Math.round(ST.rotY)}° X:${Math.round(ST.rotX)}°`;
      }
    });
    function endDragB(e) {
      if (!dragB || e.pointerId !== dragB.id) return;
      const wasRotate = (dragB.action === 'rotate' && dragB.dist >= 6);
      dragB = null;
      vp.classList.remove('dragging');
      ghost.style.display = 'none';
      if (ST.surfRendered && !wasRotate) $('st-surface-img').style.opacity = '1';
      try { vp.releasePointerCapture(e.pointerId); } catch (_) {}
      if (wasRotate) {
        renderPyMolSurface(false);
      }
    }
    vp.addEventListener('pointerup', endDragB);
    vp.addEventListener('pointercancel', endDragB);
    vp.addEventListener('wheel', e => {
      if (!ST.surfRendered) return;
      e.preventDefault();
      ST.surfZoom = Math.max(0.35, Math.min(5.0, ST.surfZoom * (e.deltaY < 0 ? 1.12 : 0.89)));
      applySurfaceTransform();
    }, { passive: false });
  });
})();
