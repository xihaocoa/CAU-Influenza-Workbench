/* variation.js -- Multi-subtype (H5 / H3 / H9 / H1 / H7 / Custom) variation analyzer:
 *   1. Image-3-style editable antigenic site comparison table (SVG + PNG + Excel)
 *   2. WebLogo-style Sequence Logo (amino-acid letter heights proportional to frequency or bits!)
 *   3. Full-length HA1 variability heatmap & Shannon entropy bar chart (SVG + PNG)
 */
(() => {
  const V = {
    presets: {},
    data: null,
    regions: [],
    activeView: 'table',
    currentSvg: null,
  };

  // Classic WebLogo / RasMol chemistry colors for amino acid letters
  const AA_LOGO_COLORS = {
    K: '#1d4ed8', R: '#1d4ed8', H: '#2563eb',             // Basic (+) -> Blue
    D: '#dc2626', E: '#dc2626',                           // Acidic (-) -> Red
    N: '#059669', Q: '#059669', S: '#10b981', T: '#10b981', // Polar -> Green
    G: '#d97706', P: '#d97706', C: '#b45309',             // Special -> Amber
    A: '#1e293b', V: '#1e293b', I: '#1e293b', L: '#1e293b', M: '#334155', // Hydrophobic -> Dark Slate
    F: '#6d28d9', W: '#6d28d9', Y: '#7c3aed',             // Aromatic -> Purple
  };

  function svgEl(tag, attrs = {}) {
    const el = document.createElementNS('http://www.w3.org/2000/svg', tag);
    for (const [k, v] of Object.entries(attrs)) el.setAttribute(k, v);
    return el;
  }

  function parseRangesClient(str) {
    const out = [], seen = new Set();
    String(str || '').split(/[,;\s]+/).forEach(tok => {
      if (!tok) return;
      if (tok.includes('-')) {
        let [a, b] = tok.split('-').map(Number);
        if (!Number.isFinite(a) || !Number.isFinite(b)) return;
        if (a > b) [a, b] = [b, a];
        for (let p = a; p <= b; p++) if (!seen.has(p)) { seen.add(p); out.push(p); }
      } else {
        const p = Number(tok);
        if (Number.isFinite(p) && !seen.has(p)) { seen.add(p); out.push(p); }
      }
    });
    return out;
  }

  function hexToSoftTint(hex) {
    const h = hex.replace('#', '');
    if (h.length !== 6) return '#f1f5f9';
    const r = Math.round(255 - (255 - parseInt(h.slice(0, 2), 16)) * 0.24);
    const g = Math.round(255 - (255 - parseInt(h.slice(2, 4), 16)) * 0.24);
    const b = Math.round(255 - (255 - parseInt(h.slice(4, 6), 16)) * 0.24);
    return '#' + [r, g, b].map(x => x.toString(16).padStart(2, '0')).join('');
  }

  function renderRegionsEditor() {
    const host = $('var-regions-editor');
    host.innerHTML = V.regions.map((r, i) => `
      <div style="border:1px solid var(--line);border-radius:4px;padding:6px 8px;background:#fff;display:grid;gap:4px">
        <div style="display:flex;align-items:center;gap:5px">
          <input type="color" value="${r.header_color}" data-vr-col="${i}" style="width:24px;height:22px" title="表头颜色">
          <input type="text" value="${r.name}" data-vr-name="${i}" style="flex:1;min-height:24px;padding:2px 6px;font-weight:600">
          <button class="sm subtle" data-vr-del="${i}" style="padding:1px 5px">✕</button>
        </div>
        <input type="text" value="${r.ranges}" data-vr-rng="${i}" placeholder="如 116-143, 152-158" style="min-height:24px;padding:2px 6px;font-family:Consolas,monospace;font-size:11.5px">
      </div>
    `).join('');

    host.querySelectorAll('[data-vr-col]').forEach(el => el.addEventListener('input', e => {
      const i = Number(e.target.dataset.vrCol);
      V.regions[i].header_color = e.target.value;
      V.regions[i].cell_color = hexToSoftTint(e.target.value);
      renderCurrentView();
    }));
    host.querySelectorAll('[data-vr-name]').forEach(el => el.addEventListener('input', e => {
      V.regions[Number(e.target.dataset.vrName)].name = e.target.value;
      renderCurrentView();
    }));
    host.querySelectorAll('[data-vr-rng]').forEach(el => el.addEventListener('change', e => {
      V.regions[Number(e.target.dataset.vrRng)].ranges = e.target.value;
      renderCurrentView();
    }));
    host.querySelectorAll('[data-vr-del]').forEach(el => el.addEventListener('click', e => {
      V.regions.splice(Number(e.target.dataset.vrDel), 1);
      renderRegionsEditor();
      renderCurrentView();
    }));
  }

  function applySubtypePreset(sub) {
    const p = V.presets[sub] || V.presets.Custom;
    if (!p) return;
    $('var-start-offset').value = p.sigpep;
    $('var-ha1-end').value = p.ha1_len;
    V.regions = p.regions.map(r => ({ ...r }));
    renderRegionsEditor();
  }

  function handleAnalysisResult(data) {
    V.data = data;
    $('var-empty').style.display = 'none';
    $('var-start-offset').value = data.start_offset;
    $('var-ha1-end').value = data.ha1_len;
    $('var-meta-badge').textContent = `${data.subtype} · ${data.n_seqs} 株 · 起始偏移 ${data.start_offset} aa (自动检测 ${data.auto_offset}) · 长度 ${data.ha1_len} aa`;

    // Populate reference sequence dropdown & target strain comparison dropdown
    $('var-ref-select').innerHTML = data.sequences.map(s =>
      `<option value="${s.name.replace(/"/g, '&quot;')}" ${s.is_ref ? 'selected' : ''}>${s.name}</option>`
    ).join('');
    const nonRef = data.sequences.filter(s => !s.is_ref);
    const strainSel = $('var-export-strain');
    if (strainSel) {
      const opts = nonRef.length ? nonRef : data.sequences;
      strainSel.innerHTML = opts.map(s =>
        `<option value="${s.name.replace(/"/g, '&quot;')}">${s.name} (差异 ${s.diffs_vs_ref ?? 0} 位点)</option>`
      ).join('');
    }

    renderCurrentView();
    updateVariationExportPreview();
  }

  function getExportableVariationSites() {
    if (!V.data) return [];
    const seqs = V.data.sequences || [];
    const refRec = seqs.find(s => s.is_ref) || seqs[0];
    const mode = $('var-export-mode')?.value || 'strain';
    const regOnly = $('var-export-regions-only')?.checked ?? true;
    const siteByPos = {};
    (V.data.sites || []).forEach(s => { siteByPos[s.pos] = s; });

    const posToRegion = {};
    const regAllowed = new Set();
    V.regions.forEach(reg => {
      parseRangesClient(reg.ranges).forEach(p => {
        regAllowed.add(p);
        if (!posToRegion[p]) posToRegion[p] = reg.name;
      });
    });

    const mutFg = $('var-mut-fg')?.value || '#e11d48';
    const out = [];

    if (mode === 'strain') {
      const targetNm = $('var-export-strain')?.value;
      const targetRec = seqs.find(s => s.name === targetNm) || seqs.find(s => !s.is_ref) || refRec;
      if (!targetRec || !refRec) return [];
      const L = Math.min(refRec.seq.length, targetRec.seq.length);
      for (let i = 0; i < L; i++) {
        const pos = i + 1;
        if (regOnly && !regAllowed.has(pos)) continue;
        const wt = refRec.seq[i];
        const mt = targetRec.seq[i];
        if (!mt || mt === '?' || !wt || wt === '?' || mt === wt) continue;
        out.push({
          pos: String(pos),
          label: `${wt}${pos}${mt}`,
          color: mutFg,
          wt_aa: wt,
          mut_aa: mt,
          region: posToRegion[pos] || '',
          source: `Variation (${targetRec.name} vs ${refRec.name})`,
          note: `Entropy=${siteByPos[pos]?.entropy ?? ''}`,
        });
      }
      return out;
    }

    const entThr = parseFloat($('var-ent-thr')?.value || '0.60');
    (V.data.sites || []).forEach(s => {
      if (regOnly && !regAllowed.has(s.pos)) return;
      if (mode === 'table' && !s.has_var) return;
      if (mode === 'entropy' && s.entropy < entThr) return;
      // Pick dominant non-reference AA
      let altAa = '';
      Object.entries(s.freqs || {}).forEach(([aa, fr]) => {
        if (!altAa && aa !== s.ref_aa && /^[A-Z]$/.test(aa)) altAa = aa;
      });
      out.push({
        pos: String(s.pos),
        label: altAa ? `${s.ref_aa}${s.pos}${altAa}` : `${s.ref_aa}${s.pos}`,
        color: s.is_key ? '#b91c1c' : mutFg,
        wt_aa: s.ref_aa || '',
        mut_aa: altAa,
        region: posToRegion[s.pos] || '',
        source: mode === 'entropy' ? `High-Entropy (H≥${entThr})` : `Variation Table (${V.data.subtype})`,
        note: `H=${s.entropy}; NonCons=${s.non_cons_pct}%`,
      });
    });
    return out;
  }

  function updateVariationExportPreview() {
    const el = $('var-export-preview');
    if (!el) return;
    if (!V.data) {
      el.textContent = '载入序列后即可自动汇总差异位点';
      return;
    }
    const sites = getExportableVariationSites();
    if (!sites.length) {
      el.textContent = '当前筛选条件下无差异位点（可取消「仅限抗原区域」或切换提取方式）';
      return;
    }
    const sample = sites.slice(0, 7).map(s => s.label).join(', ');
    el.textContent = `已匹配 ${sites.length} 个差异位点：${sample}${sites.length > 7 ? ' ...' : ''}`;
  }

  function renderCurrentView() {
    if (!V.data) return;
    const host = $('var-svg-host');
    host.innerHTML = '';
    if (V.activeView === 'table') V.currentSvg = buildComparisonTableSvg();
    else if (V.activeView === 'logo') V.currentSvg = buildSequenceLogoSvg();
    else V.currentSvg = buildHeatmapEntropySvg();
    host.appendChild(V.currentSvg);
  }

  // ============================================================================
  // VIEW 1: Colored Antigenic Site Comparison Table (Matches Image 3!)
  // ============================================================================
  function buildComparisonTableSvg() {
    const seqs = V.data.sequences;
    const refRec = seqs.find(s => s.is_ref) || seqs[0];
    const ordered = [refRec, ...seqs.filter(s => s !== refRec)];
    const siteByPos = {};
    V.data.sites.forEach(s => { siteByPos[s.pos] = s; });

    const onlyChg = $('var-only-changed').checked;
    const cellW = parseFloat($('var-cell-w').value);
    const mutBg = $('var-mut-bg').value;
    const mutFg = $('var-mut-fg').value;

    const groups = [];
    const flatCols = [];
    V.regions.forEach(reg => {
      let plist = parseRangesClient(reg.ranges).filter(p => siteByPos[p]);
      if (onlyChg) plist = plist.filter(p => siteByPos[p].has_var);
      if (!plist.length) plist = ['CONSERVED'];
      groups.push({ reg, plist });
      plist.forEach(p => flatCols.push({ reg, p }));
    });

    const nameW = Math.min(340, Math.max(195, Math.max(...ordered.map(r => r.name.length)) * 7.2 + 24));
    const cntW = 62;
    const hGrp = 30, hPos = 28, hRow = 29;
    const totW = nameW + flatCols.length * cellW + cntW + 2;
    const totH = hGrp + hPos + ordered.length * hRow + 2;

    const svg = svgEl('svg', { viewBox: `0 0 ${totW} ${totH}`, width: totW, height: totH });
    svg.appendChild(svgEl('rect', { x: 0, y: 0, width: totW, height: totH, fill: '#ffffff' }));

    // Left header: 毒株名称
    svg.appendChild(svgEl('rect', { x: 1, y: 1, width: nameW, height: hGrp + hPos, fill: '#f1f5f9', stroke: '#334155', 'stroke-width': 1 }));
    const tName = svgEl('text', { x: 1 + nameW / 2, y: 1 + (hGrp + hPos) / 2 + 5, 'text-anchor': 'middle', 'font-size': 13, 'font-weight': 700, fill: '#0f172a', 'font-family': 'Microsoft YaHei, Arial, sans-serif' });
    tName.textContent = '毒株名称';
    svg.appendChild(tName);

    // Region group headers & position subheaders
    let cx = 1 + nameW;
    groups.forEach(({ reg, plist }) => {
      const gw = plist.length * cellW;
      svg.appendChild(svgEl('rect', { x: cx, y: 1, width: gw, height: hGrp, fill: reg.header_color, stroke: '#334155', 'stroke-width': 1 }));
      const tg = svgEl('text', { x: cx + gw / 2, y: 1 + hGrp / 2 + 5, 'text-anchor': 'middle', 'font-size': 12.5, 'font-weight': 700, fill: '#0f172a', 'font-family': 'Arial, Microsoft YaHei' });
      tg.textContent = reg.name;
      svg.appendChild(tg);

      plist.forEach((p, idx) => {
        const px = cx + idx * cellW;
        svg.appendChild(svgEl('rect', { x: px, y: 1 + hGrp, width: cellW, height: hPos, fill: reg.header_color, stroke: '#334155', 'stroke-width': 0.9 }));
        const isKey = p !== 'CONSERVED' && siteByPos[p]?.is_key;
        const tp = svgEl('text', {
          x: px + cellW / 2, y: 1 + hGrp + hPos / 2 + 4.5, 'text-anchor': 'middle',
          'font-size': p === 'CONSERVED' ? 10 : 12, 'font-weight': 700,
          fill: isKey ? '#b91c1c' : '#0f172a', 'font-family': 'Arial, Microsoft YaHei',
        });
        tp.textContent = p === 'CONSERVED' ? '无变异' : (isKey ? `${p}*` : String(p));
        svg.appendChild(tp);
      });
      cx += gw;
    });

    // Rightmost header: 差异位点数
    svg.appendChild(svgEl('rect', { x: cx, y: 1, width: cntW, height: hGrp + hPos, fill: '#e2e8f0', stroke: '#334155', 'stroke-width': 1 }));
    ['差异', '位点数'].forEach((line, k) => {
      const tc = svgEl('text', { x: cx + cntW / 2, y: 24 + k * 17, 'text-anchor': 'middle', 'font-size': 12, 'font-weight': 700, fill: '#0f172a', 'font-family': 'Microsoft YaHei' });
      tc.textContent = line;
      svg.appendChild(tc);
    });

    // Data rows
    ordered.forEach((rec, rIdx) => {
      const y0 = 1 + hGrp + hPos + rIdx * hRow;
      const isRef = rIdx === 0;
      svg.appendChild(svgEl('rect', { x: 1, y: y0, width: nameW, height: hRow, fill: isRef ? '#e2e8f0' : (rIdx % 2 === 1 ? '#ffffff' : '#f8fafc'), stroke: '#475569', 'stroke-width': 0.85 }));
      const tn = svgEl('text', { x: 10, y: y0 + hRow / 2 + 4.5, 'font-size': 11.5, 'font-weight': isRef ? 700 : 400, fill: '#0f172a', 'font-family': 'Arial, Microsoft YaHei' });
      tn.textContent = rec.name;
      svg.appendChild(tn);

      let diffCnt = 0;
      let jx = 1 + nameW;
      flatCols.forEach(({ reg, p }) => {
        if (p === 'CONSERVED') {
          svg.appendChild(svgEl('rect', { x: jx, y: y0, width: cellW, height: hRow, fill: isRef ? reg.header_color : reg.cell_color, stroke: '#64748b', 'stroke-width': 0.7 }));
          const t = svgEl('text', { x: jx + cellW / 2, y: y0 + hRow / 2 + 4, 'text-anchor': 'middle', 'font-size': 11, 'font-weight': isRef ? 700 : 400, fill: '#0f766e', 'font-family': 'Microsoft YaHei' });
          t.textContent = isRef ? '保守' : '—';
          svg.appendChild(t);
        } else {
          const aa = rec.seq[p - 1];
          const raa = refRec.seq[p - 1];
          const isChg = !isRef && aa !== '?' && aa !== raa;
          if (isChg) diffCnt++;
          svg.appendChild(svgEl('rect', {
            x: jx, y: y0, width: cellW, height: hRow,
            fill: isChg ? mutBg : (isRef ? reg.header_color : reg.cell_color),
            stroke: isChg ? mutFg : '#64748b', 'stroke-width': isChg ? 1.5 : 0.65,
          }));
          const t = svgEl('text', {
            x: jx + cellW / 2, y: y0 + hRow / 2 + 4.5, 'text-anchor': 'middle',
            'font-size': isChg ? 13.5 : 12, 'font-weight': (isChg || isRef) ? 700 : 400,
            fill: isChg ? mutFg : (isRef ? '#0f172a' : '#475569'), 'font-family': 'Arial',
          });
          t.textContent = aa === '?' ? '—' : aa;
          svg.appendChild(t);
        }
        jx += cellW;
      });

      const cBg = isRef ? '#e2e8f0' : (diffCnt >= 6 ? '#fef2f2' : (diffCnt >= 3 ? '#fffbeb' : '#f0fdf4'));
      svg.appendChild(svgEl('rect', { x: jx, y: y0, width: cntW, height: hRow, fill: cBg, stroke: '#334155', 'stroke-width': 0.85 }));
      const td = svgEl('text', { x: jx + cntW / 2, y: y0 + hRow / 2 + 4.5, 'text-anchor': 'middle', 'font-size': 12.5, 'font-weight': 700, fill: (!isRef && diffCnt >= 6) ? '#991b1b' : '#0f172a', 'font-family': 'Arial, Microsoft YaHei' });
      td.textContent = isRef ? '对照' : String(diffCnt);
      svg.appendChild(td);

      if (isRef) svg.appendChild(svgEl('line', { x1: 1, y1: y0 + hRow, x2: totW - 1, y2: y0 + hRow, stroke: '#0f172a', 'stroke-width': 2 }));
    });

    svg.appendChild(svgEl('rect', { x: 1, y: 1, width: totW - 2, height: totH - 2, fill: 'none', stroke: '#0f172a', 'stroke-width': 1.6 }));
    $('var-status-right').textContent = `对比表：${ordered.length} 株 × ${flatCols.length} 列`;
    return svg;
  }

  // ============================================================================
  // VIEW 2: TRUE WebLogo-Style Sequence Logo (Letter Height = Frequency / Bits!)
  // ============================================================================
  function buildSequenceLogoSvg() {
    const mode = $('var-logo-mode').value;
    const scaleMode = $('var-logo-scale').value; // 'freq' or 'bits'
    let sites = V.data.sites;

    if (mode === 'variable') {
      sites = sites.filter(s => s.n_alleles > 1 || s.has_var);
    } else if (mode === 'range') {
      const a = Number($('var-logo-start').value) || 1;
      const b = Number($('var-logo-end').value) || 200;
      sites = sites.filter(s => s.pos >= a && s.pos <= b);
    } else if (mode === 'regions') {
      const allowed = new Set();
      V.regions.forEach(r => parseRangesClient(r.ranges).forEach(p => allowed.add(p)));
      sites = sites.filter(s => allowed.has(s.pos));
    }
    if (!sites.length) sites = V.data.sites.slice(0, 40);

    const colW = Math.max(24, parseFloat($('var-cell-w').value) * 0.95);
    const padL = 62, padR = 24, padT = 36, padB = 72;
    const plotH = 260;
    const totW = Math.max(620, padL + sites.length * colW + padR);
    const totH = padT + plotH + padB;
    const maxY = scaleMode === 'bits' ? 4.322 : 1.0;

    const svg = svgEl('svg', { viewBox: `0 0 ${totW} ${totH}`, width: totW, height: totH });
    svg.appendChild(svgEl('rect', { x: 0, y: 0, width: totW, height: totH, fill: '#ffffff' }));

    // Title + chemistry color legend
    const title = svgEl('text', { x: padL, y: 22, 'font-size': 13.5, 'font-weight': 700, fill: '#0f172a', 'font-family': 'Microsoft YaHei, Arial' });
    title.textContent = scaleMode === 'bits' ? '氨基酸序列 Logo（信息熵 Bits 高度）' : '氨基酸序列 Logo（字母高度 = 残基出现频率，出现越多越大）';
    svg.appendChild(title);

    // Y axis & ticks
    svg.appendChild(svgEl('line', { x1: padL, y1: padT, x2: padL, y2: padT + plotH, stroke: '#334155', 'stroke-width': 1.2 }));
    svg.appendChild(svgEl('line', { x1: padL, y1: padT + plotH, x2: totW - padR, y2: padT + plotH, stroke: '#334155', 'stroke-width': 1.2 }));
    const yTicks = scaleMode === 'bits' ? [0, 1, 2, 3, 4] : [0, 0.25, 0.5, 0.75, 1.0];
    yTicks.forEach(tv => {
      const y = padT + plotH - (tv / maxY) * plotH;
      svg.appendChild(svgEl('line', { x1: padL - 5, y1: y, x2: totW - padR, y2: y, stroke: '#e2e8f0', 'stroke-width': 0.8, 'stroke-dasharray': tv === 0 ? 'none' : '3,3' }));
      const tl = svgEl('text', { x: padL - 9, y: y + 4, 'text-anchor': 'end', 'font-size': 11, fill: '#475569', 'font-family': 'Arial' });
      tl.textContent = scaleMode === 'bits' ? String(tv) : `${Math.round(tv * 100)}%`;
      svg.appendChild(tl);
    });

    const yLbl = svgEl('text', { x: 18, y: padT + plotH / 2, 'text-anchor': 'middle', 'font-size': 12, 'font-weight': 700, fill: '#0f172a', transform: `rotate(-90 18 ${padT + plotH / 2})` });
    yLbl.textContent = scaleMode === 'bits' ? 'Information (bits)' : 'Residue Frequency';
    svg.appendChild(yLbl);

    // Draw stacked scaled amino acid letters per column!
    sites.forEach((s, idx) => {
      const xCenter = padL + (idx + 0.5) * colW;
      const entries = Object.entries(s.freqs || {}).sort((a, b) => a[1] - b[1]); // smallest at bottom, largest on top!
      const colTotal = scaleMode === 'bits' ? s.ic_bits : 1.0;

      let yCursor = padT + plotH;
      entries.forEach(([aa, freq]) => {
        const hVal = freq * colTotal;
        const hPx = (hVal / maxY) * plotH;
        if (hPx < 2.2) return;
        const col = AA_LOGO_COLORS[aa] || '#334155';
        // Render letter at baseline font-size 100 and scale precisely to (colW*0.86, hPx)!
        const gL = svgEl('g', {
          transform: `translate(${xCenter.toFixed(1)}, ${yCursor.toFixed(1)}) scale(${(colW * 0.0112).toFixed(3)}, ${(hPx / 72.5).toFixed(3)})`,
        });
        const t = svgEl('text', {
          x: 0, y: 0, 'text-anchor': 'middle', 'font-family': 'Arial Black, Impact, Arial, sans-serif',
          'font-size': '100', 'font-weight': '900', fill: col,
        });
        t.textContent = aa;
        gL.appendChild(t);
        svg.appendChild(gL);
        yCursor -= hPx;
      });

      // Invisible interactive hit column for exact percentage tooltip!
      const hit = svgEl('rect', { x: padL + idx * colW, y: padT, width: colW, height: plotH, fill: 'transparent', style: 'cursor:crosshair' });
      const tipTxt = `位点 ${s.pos} (前体 ${s.precursor_pos})\nShannon 熵: ${s.entropy} bits · 变异度: ${s.non_cons_pct}%\n` +
        Object.entries(s.freqs || {}).map(([a, f]) => `  ${a}: ${(f * 100).toFixed(1)}%`).join('\n');
      hit.addEventListener('mouseenter', e => showTip(e, tipTxt));
      hit.addEventListener('mouseleave', hideTip);
      svg.appendChild(hit);

      // X-axis position label
      const xl = svgEl('text', {
        x: xCenter, y: padT + plotH + 16, 'text-anchor': 'middle',
        'font-size': Math.min(11, colW * 0.36), 'font-weight': s.is_key ? 700 : 500,
        fill: s.is_key ? '#b91c1c' : '#1e293b', 'font-family': 'Arial',
      });
      xl.textContent = String(s.pos);
      svg.appendChild(xl);
    });

    // Bottom chemistry legend
    const leg = [['碱性正电 (K/R/H)', '#1d4ed8'], ['酸性负电 (D/E)', '#dc2626'], ['极性 (N/Q/S/T)', '#059669'], ['芳香族 (F/W/Y)', '#6d28d9'], ['疏水 (A/V/I/L/M)', '#1e293b'], ['特殊 (G/P/C)', '#d97706']];
    let lx = padL;
    leg.forEach(([txt, col]) => {
      svg.appendChild(svgEl('rect', { x: lx, y: totH - 22, width: 12, height: 12, rx: 2, fill: col }));
      const t = svgEl('text', { x: lx + 16, y: totH - 12, 'font-size': 11, fill: '#334155', 'font-family': 'Microsoft YaHei, Arial' });
      t.textContent = txt;
      svg.appendChild(t);
      lx += txt.length * 7.8 + 30;
    });

    $('var-status-right').textContent = `序列 Logo：展示 ${sites.length} 个位点`;
    return svg;
  }

  // ============================================================================
  // VIEW 3: Full-Length Variability Heatmap + Shannon Entropy SVG
  // ============================================================================
  function buildHeatmapEntropySvg() {
    const sites = V.data.sites;
    const thr = parseFloat($('var-ent-thr').value);
    const L = sites.length;
    const padL = 62, padR = 28, padT = 36, entH = 210, gap = 22, hmH = 38, ribH = 14, padB = 48;
    const plotW = Math.max(820, L * 2.9);
    const totW = padL + plotW + padR;
    const totH = padT + ribH + 6 + entH + gap + hmH + padB;
    const maxEnt = Math.max(thr + 0.3, ...sites.map(s => s.entropy), 1.0);
    const dx = plotW / L;

    const svg = svgEl('svg', { viewBox: `0 0 ${totW} ${totH}`, width: totW, height: totH });
    svg.appendChild(svgEl('rect', { x: 0, y: 0, width: totW, height: totH, fill: '#ffffff' }));

    // Top antigenic site ribbon
    const ribY = padT;
    V.regions.forEach(reg => {
      parseRangesClient(reg.ranges).forEach(p => {
        if (p < 1 || p > L) return;
        svg.appendChild(svgEl('rect', { x: padL + (p - 1) * dx, y: ribY, width: Math.max(1.5, dx), height: ribH, fill: reg.header_color }));
      });
    });

    // Entropy bar chart
    const entY0 = ribY + ribH + 6;
    const entBase = entY0 + entH;
    svg.appendChild(svgEl('line', { x1: padL, y1: entY0, x2: padL, y2: entBase, stroke: '#334155', 'stroke-width': 1.1 }));
    svg.appendChild(svgEl('line', { x1: padL, y1: entBase, x2: padL + plotW, y2: entBase, stroke: '#334155', 'stroke-width': 1.1 }));
    const thrY = entBase - (thr / maxEnt) * entH;
    svg.appendChild(svgEl('line', { x1: padL, y1: thrY, x2: padL + plotW, y2: thrY, stroke: '#dc2626', 'stroke-width': 1, 'stroke-dasharray': '5,4' }));

    sites.forEach((s, idx) => {
      const bx = padL + idx * dx;
      const bh = (s.entropy / maxEnt) * entH;
      const col = s.entropy >= thr ? '#dc2626' : (s.entropy >= thr * 0.45 ? '#f59e0b' : '#64748b');
      if (bh > 0.5) {
        svg.appendChild(svgEl('rect', { x: bx, y: entBase - bh, width: Math.max(1.5, dx * 0.9), height: bh, fill: col }));
      }
      if (s.entropy >= thr) {
        const lbl = svgEl('text', { x: bx + dx / 2, y: entBase - bh - 4, 'text-anchor': 'middle', 'font-size': 9.5, 'font-weight': 700, fill: '#991b1b' });
        lbl.textContent = String(s.pos);
        svg.appendChild(lbl);
      }

      // Aligned full-length variability heatmap cell (0..100% non-consensus -> white to crimson)
      const hmY = entBase + gap;
      const v = Math.min(1, s.non_cons_pct / 60.0);
      const r = Math.round(255 - v * 35);
      const g = Math.round(255 - v * 215);
      const b = Math.round(255 - v * 225);
      const cell = svgEl('rect', {
        x: bx, y: hmY, width: Math.max(1.6, dx + 0.2), height: hmH,
        fill: `rgb(${r},${g},${b})`, style: 'cursor:crosshair',
      });
      cell.addEventListener('mouseenter', e => {
        showTip(e, `位点 ${s.pos} (参考 ${s.ref_aa})\nShannon 熵: ${s.entropy} bits\n非共识比例: ${s.non_cons_pct}%\n残基分布: ${Object.entries(s.freqs).map(([a, f]) => `${a}:${(f*100).toFixed(0)}%`).join(', ')}`);
      });
      cell.addEventListener('mouseleave', hideTip);
      svg.appendChild(cell);
    });

    // Heatmap border & X ticks every 25 aa
    const hmY = entBase + gap;
    svg.appendChild(svgEl('rect', { x: padL, y: hmY, width: plotW, height: hmH, fill: 'none', stroke: '#334155', 'stroke-width': 1 }));
    for (let p = 1; p <= L; p += 25) {
      const tx = padL + (p - 0.5) * dx;
      svg.appendChild(svgEl('line', { x1: tx, y1: hmY + hmH, x2: tx, y2: hmY + hmH + 5, stroke: '#334155' }));
      const tl = svgEl('text', { x: tx, y: hmY + hmH + 18, 'text-anchor': 'middle', 'font-size': 10.5, fill: '#334155' });
      tl.textContent = String(p);
      svg.appendChild(tl);
    }
    const xl = svgEl('text', { x: padL + plotW / 2, y: totH - 8, 'text-anchor': 'middle', 'font-size': 12.5, 'font-weight': 700, fill: '#0f172a', 'font-family': 'Microsoft YaHei, Arial' });
    xl.textContent = `${V.data.subtype} HA1 蛋白位点（成熟编号 1–${L}）`;
    svg.appendChild(xl);

    const yl = svgEl('text', { x: 18, y: entY0 + entH / 2, 'text-anchor': 'middle', 'font-size': 11.5, 'font-weight': 700, fill: '#0f172a', transform: `rotate(-90 18 ${entY0 + entH / 2})` });
    yl.textContent = 'Shannon 熵 (bits)';
    svg.appendChild(yl);
    const yl2 = svgEl('text', { x: padL - 8, y: hmY + hmH / 2 + 4, 'text-anchor': 'end', 'font-size': 11, 'font-weight': 700, fill: '#0f172a' });
    yl2.textContent = '变异度';
    svg.appendChild(yl2);

    $('var-status-right').textContent = `全长变异性热图：${L} 个位点`;
    return svg;
  }

  // ============================================================================
  // Wire up Variation Module Events
  // ============================================================================
  document.addEventListener('DOMContentLoaded', async () => {
    try {
      const p = await apiJson('/api/variation/presets');
      V.presets = p.presets || {};
      window.CAU.presets = V.presets;
      applySubtypePreset('H5');
    } catch (e) {}

    document.querySelectorAll('[data-var-view]').forEach(btn => {
      btn.addEventListener('click', () => {
        document.querySelectorAll('[data-var-view]').forEach(b => b.classList.toggle('active', b === btn));
        V.activeView = btn.dataset.varView;
        renderCurrentView();
      });
    });

    $('var-subtype').addEventListener('change', async () => {
      const sub = $('var-subtype').value;
      applySubtypePreset(sub);
      if (V.data) {
        // Re-run with new subtype preset automatically!
        try {
          const res = await apiJson('/api/variation/analyze', {
            subtype: sub, start_offset: '', ha1_end: '', regions: V.regions, trim_edges: $('var-trim-edges').checked,
          });
          handleAnalysisResult(res);
          toast(`已切换至 ${sub} 工作区并自动校准编号起点！`);
        } catch (err) { toast(err.message, true); }
      }
    });

    $('var-btn-open').addEventListener('click', () => $('var-file-fa').click());
    $('var-file-fa').addEventListener('change', async e => {
      const f = e.target.files[0]; if (!f) return;
      const fd = new FormData();
      fd.append('fasta_file', f);
      fd.append('subtype', $('var-subtype').value);
      fd.append('regions', JSON.stringify(V.regions));
      fd.append('trim_edges', $('var-trim-edges').checked ? 'true' : 'false');
      try {
        const res = await apiForm('/api/variation/analyze', fd);
        handleAnalysisResult(res);
        toast(`已分析 ${res.n_seqs} 条序列（自动检测起始氨基酸偏移：${res.auto_offset}）`);
      } catch (err) { toast(err.message, true); }
    });

    $('var-btn-demo').addEventListener('click', async () => {
      $('var-subtype').value = 'H5';
      applySubtypePreset('H5');
      try {
        const res = await apiJson('/api/variation/analyze', { use_example: true, subtype: 'H5', regions: V.regions });
        handleAnalysisResult(res);
        toast(`已载入模拟 H5 示例（${res.n_seqs} 株）`);
      } catch (err) { toast(err.message, true); }
    });

    $('var-btn-recalc').addEventListener('click', async () => {
      if (!V.data) return toast('请先上传 FASTA 或载入示例', true);
      try {
        const res = await apiJson('/api/variation/analyze', {
          subtype: $('var-subtype').value,
          start_offset: $('var-start-offset').value,
          ha1_end: $('var-ha1-end').value,
          ref_name: $('var-ref-select').value,
          regions: V.regions,
          trim_edges: $('var-trim-edges').checked,
        });
        handleAnalysisResult(res);
        toast('已按手动编号设置刷新变异分析！');
      } catch (err) { toast(err.message, true); }
    });

    $('var-btn-add-region').addEventListener('click', () => {
      V.regions.push({ name: `Custom ${V.regions.length + 1}`, ranges: '180-195', header_color: '#60a5fa', cell_color: '#dbeafe' });
      renderRegionsEditor();
      renderCurrentView();
    });
    $('var-btn-reset-regions').addEventListener('click', () => {
      applySubtypePreset($('var-subtype').value);
      renderCurrentView();
    });

    ['var-only-changed', 'var-mut-bg', 'var-mut-fg', 'var-logo-mode', 'var-logo-start', 'var-logo-end', 'var-logo-scale', 'var-ent-thr', 'var-cell-w']
      .forEach(id => $(id).addEventListener('input', () => {
        $('var-ent-thr-v').textContent = parseFloat($('var-ent-thr').value).toFixed(2);
        $('var-logo-range-row').style.display = $('var-logo-mode').value === 'range' ? 'flex' : 'none';
        renderCurrentView();
        updateVariationExportPreview();
      }));

    // Diff-site extraction & 3D crystal linking controls
    $('var-export-mode').addEventListener('change', () => {
      $('var-export-strain-row').style.display = $('var-export-mode').value === 'strain' ? 'grid' : 'none';
      updateVariationExportPreview();
    });
    $('var-export-strain').addEventListener('change', updateVariationExportPreview);
    $('var-export-regions-only').addEventListener('change', updateVariationExportPreview);

    function doSaveVarSites() {
      if (!V.data) return toast('请先运行变异位点分析', true);
      const sites = getExportableVariationSites();
      const mode = $('var-export-mode').value;
      const suffix = mode === 'strain'
        ? ($('var-export-strain').value || 'strain').replace(/[^A-Za-z0-9_\-\u4e00-\u9fff]+/g, '_').slice(0, 32)
        : mode;
      window.CAU.saveSitesFile(sites, `DiffSites_${V.data.subtype}_${suffix}.csv`, '02_variation');
    }
    function doSendVarToCrystal() {
      if (!V.data) return toast('请先运行变异位点分析', true);
      const sites = getExportableVariationSites();
      window.CAU.sendSitesToStructure(sites, {
        subtype: V.data.subtype || 'H5',
        sourceLabel: '变异位点模块',
        replace: true,
        autoRender: $('var-crystal-autorender').checked,
      });
    }
    $('var-btn-save-sites').addEventListener('click', doSaveVarSites);
    $('var-btn-save-sites-side').addEventListener('click', doSaveVarSites);
    $('var-btn-to-crystal').addEventListener('click', doSendVarToCrystal);
    $('var-btn-to-crystal-side').addEventListener('click', doSendVarToCrystal);

    $('var-btn-svg').addEventListener('click', () => downloadSvgElement(V.currentSvg, `Variation_${V.activeView}_${$('var-subtype').value}.svg`));
    $('var-btn-png').addEventListener('click', () => downloadSvgAsPng(V.currentSvg, `Variation_${V.activeView}_${$('var-subtype').value}.png`, 3));
    $('var-btn-xlsx').addEventListener('click', async () => {
      if (!V.data) return toast('请先运行变异位点分析', true);
      try {
        const res = await fetch('/api/variation/export_excel', {
          method: 'POST', headers: { 'Content-Type': 'application/json' },
          body: JSON.stringify({ regions: V.regions, variable_only: $('var-only-changed').checked }),
        });
        if (!res.ok) throw new Error('Excel 导出失败');
        downloadBlob(await res.blob(), `Variation_Table_${V.data.subtype}.xlsx`);
        toast('已导出带颜色格式的 Excel 对比表！');
      } catch (err) { toast(err.message, true); }
    });
  });
})();
