/* selection.js -- Dual-Engine Codon Selection Pressure Analyzer:
 *   1. Official Local HyPhy 2.5 Engine (Datamonkey-equivalent):
 *      MEME (episodic), FUBAR (Bayesian), FEL (ML LRT), SLAC (phylogenetic ancestor counting),
 *      BUSTED (gene-wide), and aBSREL (branch-site) with live async progress & consensus synthesis.
 *   2. Fast Tree-Free Screening Engine (2-3s rapid kappa-weighted approx + sliding window + staged omega).
 *   3. Site export (.csv) & one-click linking to 3D Crystal Structure module!
 */
(() => {
  const SL = {
    data: null,          // Fast or HyPhy result (for window/staged/fast sites)
    hyphyData: null,     // Official HyPhy multi-method result
    activeView: 'consensus', // 'consensus' | 'sites' | 'window' | 'staged'
    currentSvg: null,
    activeJobId: null,
    pollTimer: null,
    uploadedFastaFile: null,
    uploadedTreeFile: null,
    demoMode: null,      // null | 'small' | 'full'
    hyphyInfo: null,
  };

  function svgEl(tag, attrs = {}) {
    const el = document.createElementNS('http://www.w3.org/2000/svg', tag);
    for (const [k, v] of Object.entries(attrs)) el.setAttribute(k, v);
    return el;
  }

  function parseRanges(str) {
    const out = [];
    String(str || '').split(/[,;\s]+/).forEach(tok => {
      if (!tok) return;
      if (tok.includes('-')) {
        let [a, b] = tok.split('-').map(Number);
        if (Number.isFinite(a) && Number.isFinite(b)) {
          if (a > b) [a, b] = [b, a];
          for (let p = a; p <= b; p++) out.push(p);
        }
      } else {
        const p = Number(tok);
        if (Number.isFinite(p)) out.push(p);
      }
    });
    return out;
  }

  function setSubtab(viewName) {
    SL.activeView = viewName;
    document.querySelectorAll('[data-sl-view]').forEach(b => b.classList.toggle('active', b.dataset.slView === viewName));
    renderActiveSelView();
  }

  // Re-evaluate consensus calls dynamically on client when alpha / FUBAR PP sliders change (zero recompute!)
  function evalConsensusSites() {
    if (!SL.hyphyData || !SL.hyphyData.consensus_sites) return [];
    const pThr = parseFloat($('sl-hyphy-alpha').value || '0.10');
    const ppThr = parseFloat($('sl-hyphy-pp').value || '0.90');
    const siteMs = SL.hyphyData.site_methods_run || [];

    return SL.hyphyData.consensus_sites.map(r => {
      const posM = [], purM = [];
      let bestP = 1.0;

      if (siteMs.includes('meme') && r.meme) {
        const pv = r.meme.p_value;
        if (pv < bestP) bestP = pv;
        if (pv <= pThr && r.meme.beta_plus > r.meme.alpha) posM.push('MEME');
      }
      if (siteMs.includes('fubar') && r.fubar) {
        if (r.fubar.pp_pos >= ppThr) posM.push('FUBAR');
        else if (r.fubar.pp_neg >= ppThr) purM.push('FUBAR');
      }
      if (siteMs.includes('fel') && r.fel) {
        const pv = r.fel.p_value;
        if (pv < bestP) bestP = pv;
        if (pv <= pThr && r.fel.beta > r.fel.alpha) posM.push('FEL');
        else if (pv <= pThr && r.fel.beta < r.fel.alpha) purM.push('FEL');
      }
      if (siteMs.includes('slac') && r.slac) {
        const pmin = Math.min(r.slac.p_pos, r.slac.p_neg);
        if (pmin < bestP) bestP = pmin;
        if (r.slac.p_pos <= pThr) posM.push('SLAC');
        else if (r.slac.p_neg <= pThr) purM.push('SLAC');
      }
      return {
        ...r,
        _posMethods: posM,
        _purMethods: purM,
        _nPos: posM.length,
        _nPur: purM.length,
        _bestP: bestP,
      };
    });
  }

  function getExportableSelectionSites() {
    const minCons = parseInt($('sl-min-consensus')?.value || '2', 10);
    // Prefer official HyPhy consensus results if available
    if (SL.hyphyData && SL.hyphyData.consensus_sites) {
      const rows = evalConsensusSites();
      const nSiteMethods = (SL.hyphyData.site_methods_run || []).length || 1;
      const effMin = Math.min(minCons, nSiteMethods);
      const hits = rows.filter(r => r._nPos >= effMin);
      const colorFor = n => (n >= 3 ? '#b91c1c' : (n === 2 ? '#dc2626' : '#ea580c'));
      return hits.map(r => {
        const mutLbl = (r.ref_aa && r.alt_aa) ? `${r.ref_aa}${r.pos}${r.alt_aa}` : `${r.ref_aa || ''}${r.pos}`;
        const notes = [];
        if (r.meme && r._posMethods.includes('MEME')) notes.push(`MEME p=${r.meme.p_value}`);
        if (r.fubar && r._posMethods.includes('FUBAR')) notes.push(`FUBAR PP=${r.fubar.pp_pos}`);
        if (r.fel && r._posMethods.includes('FEL')) notes.push(`FEL p=${r.fel.p_value}`);
        if (r.slac && r._posMethods.includes('SLAC')) notes.push(`SLAC p=${r.slac.p_pos}`);
        return {
          pos: String(r.pos),
          label: mutLbl,
          color: colorFor(r._nPos),
          wt_aa: r.ref_aa || '',
          mut_aa: r.alt_aa || '',
          region: r.region || '',
          source: `HyPhy (${r._nPos}/${nSiteMethods}: ${r._posMethods.join('+')})`,
          note: `${notes.join('; ')} | ${r.alleles || ''}`.trim(),
        };
      });
    }
    // Fallback to fast screening positive sites
    if (SL.data && SL.data.sites) {
      const hits = SL.data.sites.filter(s => s.selection === 'Positive');
      return hits.map(s => {
        // Pick first non-ref AA from alleles string (e.g. "T:210, A:95")
        let altAa = '';
        String(s.alleles || '').split(',').forEach(tok => {
          const a = tok.trim().split(':')[0]?.trim();
          if (!altAa && a && a !== s.ref_aa && /^[A-Z]$/.test(a)) altAa = a;
        });
        return {
          pos: String(s.pos),
          label: altAa ? `${s.ref_aa}${s.pos}${altAa}` : `${s.ref_aa}${s.pos}`,
          color: '#e11d48',
          wt_aa: s.ref_aa || '',
          mut_aa: altAa,
          region: s.region || '',
          source: 'Fast-SLAC Screening',
          note: `p=${s.p_value}; dN-dS=${s.dN_minus_dS} | ${s.alleles || ''}`,
        };
      });
    }
    return [];
  }

  function updateExportPreview() {
    const el = $('sl-export-preview');
    if (!el) return;
    if (!SL.hyphyData && !SL.data) {
      el.textContent = '请先运行分析以提取显著正选择位点';
      return;
    }
    const sites = getExportableSelectionSites();
    if (!sites.length) {
      el.textContent = SL.hyphyData
        ? '当前共识阈值下暂无正选择位点（可将上方「共识筛选」调为 ≥1 种方法）'
        : '当前初筛阈值下暂无正选择位点（可适当调大 α 或运行正式 HyPhy）';
      return;
    }
    const sample = sites.slice(0, 6).map(s => s.label).join(', ');
    el.textContent = `已提取 ${sites.length} 个正选择位点：${sample}${sites.length > 6 ? ' ...' : ''}`;
  }

  function renderMetricsStrip() {
    const host = $('sl-metrics-strip');
    if (SL.hyphyData) {
      const rows = evalConsensusSites();
      const nSiteM = (SL.hyphyData.site_methods_run || []).length;
      const n1 = rows.filter(r => r._nPos >= 1).length;
      const n2 = rows.filter(r => r._nPos >= 2).length;
      const nPur = rows.filter(r => r._nPur >= 1).length;
      const g = SL.hyphyData.global_stats || {};
      const ep = SL.hyphyData.epitope_stats || {};
      const boxes = [
        ['正式 HyPhy 引擎', `${SL.hyphyData.methods_run.map(m => m.toUpperCase()).join('+')}`, `${SL.hyphyData.n_unique_seqs} 唯一株 · ${SL.hyphyData.n_codons} 密码子`],
        ['共识正选择 (≥2法)', `${n2} 个`, `≥1 方法共 ${n1} 个 (共 ${nSiteM} 位点法)`],
        ['纯化选择位点', `${nPur} 个`, `p≤${$('sl-hyphy-alpha').value} / PP≥${$('sl-hyphy-pp').value}`],
        ['表位区 vs 全局 ω', `${ep.omega ?? '—'} / ${g.omega ?? '—'}`, `${SL.hyphyData.tree_source || 'ML 进化树'}`],
      ];
      if (SL.hyphyData.busted) {
        boxes.push([
          'BUSTED 基因检验',
          `p = ${SL.hyphyData.busted.p_value}`,
          SL.hyphyData.busted.significant ? '✔ 显著受偶发正选择' : '未达 0.05 显著',
        ]);
      }
      if (SL.hyphyData.absrel) {
        boxes.push([
          'aBSREL 分支检验',
          `${SL.hyphyData.absrel.n_positive_branches}/${SL.hyphyData.absrel.tested} 支`,
          '校正 p ≤ 0.05 正选择分支',
        ]);
      }
      host.innerHTML = boxes.map(([l, v, s]) =>
        `<div class="metric-box"><div class="m-lbl">${l}</div><div class="m-val">${v}</div><div class="m-sub">${s}</div></div>`
      ).join('');
      return;
    }
    if (SL.data) {
      const g = SL.data.global_stats, ep = SL.data.epitope_stats, ne = SL.data.non_epitope_stats;
      host.innerHTML = [
        ['模式', '⚡ 极速初筛', '无树近似（发表请用 HyPhy）'],
        ['全局 ω (dN/dS)', `${g.omega ?? '—'}`, `dN=${g.dN} · dS=${g.dS}`],
        ['抗原表位区 ω', `${ep.omega ?? '—'}`, `非表位 ω=${ne.omega ?? '—'}`],
        ['初筛正选择 (p≤α)', `${SL.data.n_positive} 个`, `α = ${SL.data.alpha}`],
        ['初筛纯化选择', `${SL.data.n_purifying} 个`, `κ (Ts/Tv) = ${SL.data.kappa}`],
      ].map(([l, v, s]) => `<div class="metric-box"><div class="m-lbl">${l}</div><div class="m-val">${v}</div><div class="m-sub">${s}</div></div>`).join('');
    }
  }

  function renderJsonDownloadChips() {
    const host = $('sl-json-links');
    if (!host) return;
    if (!SL.hyphyData || !SL.hyphyData.json_urls) {
      host.innerHTML = '';
      return;
    }
    const items = Object.entries(SL.hyphyData.json_urls).map(([m, url]) =>
      `<a href="${url}" style="text-decoration:none"><button class="sm" title="下载原始 HyPhy ${m.toUpperCase()} JSON（可导入 Datamonkey Vision）">⬇ ${m.toUpperCase()}.json</button></a>`
    );
    if (SL.hyphyData.csv_url) {
      items.unshift(`<a href="${SL.hyphyData.csv_url}" style="text-decoration:none"><button class="sm">⬇ HyPhy 汇总表.csv</button></a>`);
    }
    host.innerHTML = items.join('');
  }

  function onFastLoaded(data) {
    SL.data = data;
    $('sl-empty').style.display = 'none';
    if (!SL.hyphyData) {
      $('sl-filename').textContent = `${data.source_name || 'CDS.fasta'} (${data.n_seqs} 株 · ${data.subtype} · 极速初筛)`;
    }
    renderMetricsStrip();
    updateExportPreview();
    renderActiveSelView();
  }

  function onHyphyLoaded(data) {
    SL.hyphyData = data;
    SL.data = data;
    $('sl-empty').style.display = 'none';
    $('sl-filename').textContent = `${data.source_name || 'CDS.fasta'} (${data.n_unique_seqs}/${data.n_seqs} 株 · ${data.subtype} · ${data.hyphy_version})`;
    renderMetricsStrip();
    renderJsonDownloadChips();
    updateExportPreview();
    setSubtab('consensus');
  }

  function renderActiveSelView() {
    const host = $('sl-svg-host');
    const tblHost = $('sl-table-host');
    const busHost = $('sl-busted-host');
    host.innerHTML = '';
    tblHost.innerHTML = '';
    busHost.innerHTML = '';

    if (!SL.data && !SL.hyphyData) return;

    if (SL.activeView === 'consensus') {
      if (!SL.hyphyData) {
        host.innerHTML = `<div class="info-card" style="margin:0 0 12px 0">
          <h4>尚未运行正式 HyPhy 多方法分析</h4>
          <div>当前已载入「<b>极速初筛</b>」结果（可切到第 2 个页签查看）。点击右侧 <b>「▶ 启动正式 HyPhy 多方法分析」</b> 即可用本机 <b>HYPHY 2.5</b> 同步运行 <b>MEME + FUBAR + FEL + SLAC</b>（及可选 BUSTED / aBSREL），生成可直接用于论文发表的多方法交叉验证图与汇总表！</div>
        </div>`;
        SL.currentSvg = null;
        return;
      }
      busHost.innerHTML = buildBustedAbsrelHtml();
      SL.currentSvg = buildHyphyConsensusSvg();
      host.appendChild(SL.currentSvg);
      tblHost.innerHTML = buildHyphyConsensusTableHtml();
    } else if (SL.activeView === 'sites') {
      SL.currentSvg = buildSiteSlacSvg();
      host.appendChild(SL.currentSvg);
      tblHost.innerHTML = buildFastSiteTableHtml();
    } else if (SL.activeView === 'window') {
      SL.currentSvg = buildSlidingWindowSvg();
      host.appendChild(SL.currentSvg);
    } else {
      SL.currentSvg = buildStagedBarSvg();
      host.appendChild(SL.currentSvg);
      tblHost.innerHTML = buildStagedTableHtml();
    }
  }

  // ============================================================================
  // VIEW 0: Official HyPhy Multi-Method Consensus Plot (MEME / FUBAR / FEL / SLAC)
  // ============================================================================
  function buildHyphyConsensusSvg() {
    const rows = evalConsensusSites();
    const L = rows.length;
    const siteMs = SL.hyphyData.site_methods_run || [];
    const minCons = Math.min(parseInt($('sl-min-consensus').value || '2', 10), Math.max(1, siteMs.length));
    const maxM = Math.max(1, siteMs.length);

    const W = 980, H = 395, padL = 68, padR = 26, padT = 50, padB = 56;
    const pW = W - padL - padR, pH = H - padT - padB;
    const midY = padT + pH * 0.62;
    const posH = midY - padT - 12;
    const purH = (padT + pH) - midY - 8;

    const sx = pos => padL + ((pos - 0.5) / L) * pW;
    const syPos = n => midY - (n / maxM) * posH;
    const syPur = n => midY + (n / maxM) * purH;

    const svg = svgEl('svg', { viewBox: `0 0 ${W} ${H}`, width: W, height: H });
    svg.appendChild(svgEl('rect', { x: 0, y: 0, width: W, height: H, fill: '#ffffff' }));

    const title = svgEl('text', { x: padL, y: 20, 'font-size': 13, 'font-weight': 700, fill: '#0f172a', 'font-family': 'Microsoft YaHei, Arial' });
    title.textContent = `HyPhy 多方法选择压力共识分布（${siteMs.map(m => m.toUpperCase()).join(' / ')}；上方 = 正选择方法数，下方 = 纯化选择方法数）`;
    svg.appendChild(title);

    // Top antigenic site ribbon
    (SL.hyphyData.regions || []).forEach(reg => {
      parseRanges(reg.ranges).forEach(p => {
        if (p >= 1 && p <= L) {
          svg.appendChild(svgEl('rect', {
            x: padL + ((p - 1) / L) * pW, y: padT - 13,
            width: Math.max(1.8, pW / L), height: 9, fill: reg.header_color || '#B9EA5B',
          }));
        }
      });
    });

    // Horizontal gridlines for 1..maxM positive & purifying counts
    for (let k = 1; k <= maxM; k++) {
      const yp = syPos(k);
      svg.appendChild(svgEl('line', { x1: padL, y1: yp, x2: padL + pW, y2: yp, stroke: '#e2e8f0', 'stroke-width': 0.9, 'stroke-dasharray': '3,3' }));
      const tl = svgEl('text', { x: padL - 8, y: yp + 4, 'text-anchor': 'end', 'font-size': 10.5, fill: '#b91c1c', 'font-weight': k >= minCons ? 700 : 400 });
      tl.textContent = `+${k}`;
      svg.appendChild(tl);

      const yn = syPur(k);
      svg.appendChild(svgEl('line', { x1: padL, y1: yn, x2: padL + pW, y2: yn, stroke: '#e2e8f0', 'stroke-width': 0.8, 'stroke-dasharray': '3,3' }));
      const tln = svgEl('text', { x: padL - 8, y: yn + 4, 'text-anchor': 'end', 'font-size': 10, fill: '#1d4ed8' });
      tln.textContent = `-${k}`;
      svg.appendChild(tln);
    }

    // Consensus threshold highlight band
    if (minCons >= 1 && minCons <= maxM) {
      const yThr = syPos(minCons);
      svg.appendChild(svgEl('rect', { x: padL, y: padT, width: pW, height: Math.max(0, yThr - padT), fill: '#fef2f2', 'fill-opacity': 0.55 }));
      svg.appendChild(svgEl('line', { x1: padL, y1: yThr, x2: padL + pW, y2: yThr, stroke: '#dc2626', 'stroke-width': 1, 'stroke-dasharray': '5,4' }));
    }

    // Zero baseline
    svg.appendChild(svgEl('line', { x1: padL, y1: midY, x2: padL + pW, y2: midY, stroke: '#334155', 'stroke-width': 1.2 }));

    const METHOD_COL = { MEME: '#dc2626', FUBAR: '#ea580c', FEL: '#d97706', SLAC: '#0284c7' };

    const fmtTip = r => {
      const parts = [
        `位点 ${r.pos} (${r.ref_aa}${r.alt_aa ? '→' + r.alt_aa : ''}) ${r.region ? '[' + r.region + ']' : ''}`,
        `正选择共识: ${r._nPos}/${maxM} ${r._posMethods.length ? '(' + r._posMethods.join('+') + ')' : '(无)'}`,
      ];
      if (r.meme) parts.push(`  MEME: p=${r.meme.p_value}, β+=${r.meme.beta_plus}, 分支=${r.meme.n_branches}`);
      if (r.fubar) parts.push(`  FUBAR: PP(+)=${r.fubar.pp_pos}, PP(-)=${r.fubar.pp_neg}, β-α=${r.fubar.beta_minus_alpha}`);
      if (r.fel) parts.push(`  FEL: p=${r.fel.p_value}, α=${r.fel.alpha}, β=${r.fel.beta}`);
      if (r.slac) parts.push(`  SLAC: p(+)=${r.slac.p_pos}, p(-)=${r.slac.p_neg}, dN-dS=${r.slac.dN_minus_dS}`);
      if (r.alleles) parts.push(`残基分布: ${r.alleles}`);
      return parts.join('\n');
    };

    const labelCandidates = [];
    rows.forEach(r => {
      const x = sx(r.pos);
      if (r._nPur > 0) {
        const y = syPur(r._nPur);
        const line = svgEl('line', { x1: x, y1: midY, x2: x, y2: y, stroke: '#60a5fa', 'stroke-width': r._nPur >= 2 ? 1.5 : 0.9 });
        const dot = svgEl('circle', { cx: x, cy: y, r: r._nPur >= 2 ? 2.6 : 1.7, fill: '#1d4ed8', style: 'cursor:pointer' });
        dot.addEventListener('mouseenter', e => showTip(e, fmtTip(r)));
        dot.addEventListener('mouseleave', hideTip);
        svg.appendChild(line);
        svg.appendChild(dot);
      }
      if (r._nPos > 0) {
        const yTop = syPos(r._nPos);
        const isCons = r._nPos >= minCons;
        const stemCol = isCons ? '#dc2626' : '#f97316';
        svg.appendChild(svgEl('line', { x1: x, y1: midY, x2: x, y2: yTop, stroke: stemCol, 'stroke-width': isCons ? 2.0 : 1.1 }));
        // Draw stacked method-colored beads along stem!
        r._posMethods.forEach((mName, mIdx) => {
          const ym = syPos(mIdx + 1);
          const dot = svgEl('circle', {
            cx: x, cy: ym, r: isCons ? 4.4 : 3.3,
            fill: METHOD_COL[mName] || '#dc2626', stroke: '#ffffff', 'stroke-width': 0.9, style: 'cursor:pointer',
          });
          dot.addEventListener('mouseenter', e => showTip(e, fmtTip(r)));
          dot.addEventListener('mouseleave', hideTip);
          svg.appendChild(dot);
        });
        if (isCons) {
          labelCandidates.push({ x, y: yTop - 8, txt: `${r.pos}${r.ref_aa}`, n: r._nPos });
        }
      }
    });

    // Non-overlapping site labels above positive peaks
    labelCandidates.sort((a, b) => a.x - b.x);
    let lastLx = -999;
    labelCandidates.forEach(lb => {
      const yAdj = (lb.x - lastLx < 26) ? lb.y - 11 : lb.y;
      lastLx = lb.x;
      const t = svgEl('text', {
        x: lb.x, y: Math.max(padT + 9, yAdj), 'text-anchor': 'middle',
        'font-size': 9.8, 'font-weight': 700, fill: lb.n >= 3 ? '#7f1d1d' : '#b91c1c',
      });
      t.textContent = lb.txt;
      svg.appendChild(t);
    });

    // Frame & X ticks
    svg.appendChild(svgEl('rect', { x: padL, y: padT, width: pW, height: pH, fill: 'none', stroke: '#334155', 'stroke-width': 1.1 }));
    for (let p = 1; p <= L; p += 25) {
      const gx = sx(p);
      svg.appendChild(svgEl('line', { x1: gx, y1: padT + pH, x2: gx, y2: padT + pH + 5, stroke: '#334155' }));
      const tl = svgEl('text', { x: gx, y: padT + pH + 17, 'text-anchor': 'middle', 'font-size': 10.5, fill: '#334155' });
      tl.textContent = String(p);
      svg.appendChild(tl);
    }

    // Legend bar at bottom
    const legItems = [
      ['MEME (偶发正选择)', '#dc2626'],
      ['FUBAR (贝叶斯)', '#ea580c'],
      ['FEL (似然 LRT)', '#d97706'],
      ['SLAC (祖先计数)', '#0284c7'],
      ['纯化选择 (-)', '#1d4ed8'],
    ];
    let lx = padL;
    legItems.forEach(([txt, col]) => {
      svg.appendChild(svgEl('circle', { cx: lx + 5, cy: H - 14, r: 4.5, fill: col }));
      const t = svgEl('text', { x: lx + 14, y: H - 10, 'font-size': 11, fill: '#334155', 'font-family': 'Microsoft YaHei, Arial' });
      t.textContent = txt;
      svg.appendChild(t);
      lx += txt.length * 8.6 + 26;
    });

    const yl = svgEl('text', { x: 18, y: padT + pH / 2, 'text-anchor': 'middle', 'font-size': 11.5, 'font-weight': 700, fill: '#0f172a', transform: `rotate(-90 18 ${padT + pH / 2})` });
    yl.textContent = '检出方法数 (+正选择 / -纯化)';
    svg.appendChild(yl);
    return svg;
  }

  function buildBustedAbsrelHtml() {
    let html = '';
    const bus = SL.hyphyData.busted;
    if (bus) {
      const clsTxt = (bus.rate_classes || []).map((c, i) => `ω${i + 1}=${c.omega} (${c.proportion_pct}%)`).join(' · ');
      html += `<div class="info-card" style="margin:0 0 10px 0;background:${bus.significant ? '#fef2f2' : 'var(--tint)'};border-color:${bus.significant ? '#fecaca' : '#cce4e0'}">
        <h4 style="color:${bus.significant ? '#b91c1c' : 'var(--accent)'}">BUSTED 基因水平偶发正选择检验：${bus.significant ? '✔ 显著支持基因整体存在偶发正选择' : '未检出显著基因整体正选择'} (LRT = ${bus.lrt}, p = ${bus.p_value})</h4>
        <div style="font-size:11.8px;color:var(--ink)">ω 速率分布：${clsTxt || '—'}</div>
      </div>`;
    }
    const ab = SL.hyphyData.absrel;
    if (ab) {
      const sigRows = (ab.positive_branches || []).slice(0, 12);
      html += `<div class="info-card" style="margin:0 0 10px 0">
        <h4>aBSREL 分支级正选择检验：共检测 ${ab.tested} 条分支，发现 <b>${ab.n_positive_branches}</b> 条显著正选择分支 (Holm-Bonferroni 校正 p ≤ 0.05)</h4>
        ${sigRows.length ? `<div style="max-height:140px;overflow:auto;margin-top:5px"><table class="data-tbl"><thead><tr><th>分支/毒株</th><th>速率类</th><th>最大 ω (占比%)</th><th>校正 p-value</th></tr></thead><tbody>${sigRows.map(b => `<tr><td><b>${b.branch}</b></td><td>${b.rate_classes}</td><td>${b.max_omega} (${b.max_omega_pct}%)</td><td style="color:#b91c1c;font-weight:700">${b.p_corrected}</td></tr>`).join('')}</tbody></table></div>` : '<div style="font-size:11.5px;color:var(--muted)">所有测试分支校正后 p 值均 > 0.05。</div>'}
      </div>`;
    }
    return html;
  }

  function buildHyphyConsensusTableHtml() {
    const rows = evalConsensusSites();
    const siteMs = SL.hyphyData.site_methods_run || [];
    const minCons = Math.min(parseInt($('sl-min-consensus').value || '2', 10), Math.max(1, siteMs.length));
    const posRows = rows.filter(r => r._nPos >= 1).sort((a, b) => (b._nPos - a._nPos) || (a._bestP - b._bestP));
    const nCons = posRows.filter(r => r._nPos >= minCons).length;

    if (!posRows.length) {
      return '<div style="color:var(--muted);padding:10px;font-size:12px">当前阈值下未检出显著正选择位点，可尝试调大 p 阈值（如 0.10 / 0.20）或降低 FUBAR PP 阈值（如 0.85）。</div>';
    }
    const fmtBadges = list => list.map(m => `<span class="badge-method ${m.toLowerCase()}">${m}</span>`).join('');
    return `
      <div style="display:flex;align-items:center;justify-content:space-between;margin:12px 0 6px;flex-wrap:wrap;gap:6px">
        <h4 style="font-size:13px">HyPhy 多方法正选择位点交叉验证表（≥${minCons} 方法共识 <b>${nCons}</b> 个 / ≥1 方法共 <b>${posRows.length}</b> 个）</h4>
        <span style="font-size:11.5px;color:var(--muted)">高亮行 = 达到共识阈值（导出/画晶体图默认使用高亮行）</span>
      </div>
      <div style="max-height:280px;overflow:auto">
        <table class="data-tbl">
          <thead>
            <tr>
              <th>位点</th><th>参考→变异</th><th>抗原区域</th><th>正选择共识</th>
              ${siteMs.includes('meme') ? '<th>MEME p (β+/分支)</th>' : ''}
              ${siteMs.includes('fubar') ? '<th>FUBAR PP(+) / β-α</th>' : ''}
              ${siteMs.includes('fel') ? '<th>FEL p (β/α)</th>' : ''}
              ${siteMs.includes('slac') ? '<th>SLAC p(+) / dN-dS</th>' : ''}
              <th>氨基酸分布</th>
            </tr>
          </thead>
          <tbody>
            ${posRows.map(r => {
              const hi = r._nPos >= minCons ? 'background:#fef2f2' : '';
              return `<tr style="${hi}">
                <td><b>${r.pos}</b></td>
                <td><b>${r.ref_aa}${r.alt_aa ? '→' + r.alt_aa : ''}</b></td>
                <td>${r.region || '—'}</td>
                <td><b>${r._nPos}/${siteMs.length}</b> ${fmtBadges(r._posMethods)}</td>
                ${siteMs.includes('meme') ? `<td>${r.meme ? `${r.meme.p_value} <span style="color:var(--muted)">(${r.meme.beta_plus}/${r.meme.n_branches}支)</span>` : '—'}</td>` : ''}
                ${siteMs.includes('fubar') ? `<td>${r.fubar ? `<b>${r.fubar.pp_pos}</b> <span style="color:var(--muted)">(${r.fubar.beta_minus_alpha})</span>` : '—'}</td>` : ''}
                ${siteMs.includes('fel') ? `<td>${r.fel ? `${r.fel.p_value} <span style="color:var(--muted)">(${r.fel.beta}/${r.fel.alpha})</span>` : '—'}</td>` : ''}
                ${siteMs.includes('slac') ? `<td>${r.slac ? `${r.slac.p_pos} <span style="color:var(--muted)">(${r.slac.dN_minus_dS})</span>` : '—'}</td>` : ''}
                <td style="font-size:11px">${r.alleles || '—'}</td>
              </tr>`;
            }).join('')}
          </tbody>
        </table>
      </div>`;
  }

  // ============================================================================
  // VIEW 1-3: Fast Screening κ-SLAC, Sliding-Window omega & Time-Staged Bar
  // ============================================================================
  function buildSiteSlacSvg() {
    const sites = SL.data.sites;
    const L = sites.length;
    const W = 980, H = 360, padL = 64, padR = 24, padT = 44, padB = 46;
    const pW = W - padL - padR, pH = H - padT - padB;
    const vals = sites.map(s => s.dN_minus_dS);
    const yAbs = Math.max(2.0, ...vals.map(v => Math.abs(v))) * 1.18;

    const sx = pos => padL + ((pos - 0.5) / L) * pW;
    const sy = v => padT + pH / 2 - (v / yAbs) * (pH / 2);

    const svg = svgEl('svg', { viewBox: `0 0 ${W} ${H}`, width: W, height: H });
    svg.appendChild(svgEl('rect', { x: 0, y: 0, width: W, height: H, fill: '#ffffff' }));

    const title = svgEl('text', { x: padL, y: 20, 'font-size': 13, 'font-weight': 700, fill: '#0f172a', 'font-family': 'Microsoft YaHei, Arial' });
    title.textContent = `逐位点 κ-SLAC 极速初筛（无树近似，dN − dS；红 = 正选择 p≤${SL.data.alpha}，蓝 = 纯化选择）`;
    svg.appendChild(title);

    (SL.data.regions || []).forEach(reg => {
      parseRanges(reg.ranges).forEach(p => {
        if (p >= 1 && p <= L) {
          svg.appendChild(svgEl('rect', { x: padL + ((p - 1) / L) * pW, y: padT - 12, width: Math.max(1.8, pW / L), height: 9, fill: reg.header_color || '#B9EA5B' }));
        }
      });
    });

    const y0 = sy(0);
    svg.appendChild(svgEl('line', { x1: padL, y1: y0, x2: padL + pW, y2: y0, stroke: '#475569', 'stroke-width': 1.1, 'stroke-dasharray': '4,3' }));

    sites.forEach(s => {
      if (Math.abs(s.dN_minus_dS) < 0.01) return;
      const x = sx(s.pos), y = sy(s.dN_minus_dS);
      const col = s.selection === 'Positive' ? '#dc2626' : (s.selection === 'Purifying' ? '#1d4ed8' : '#94a3b8');
      svg.appendChild(svgEl('line', { x1: x, y1: y0, x2: x, y2: y, stroke: col, 'stroke-width': s.selection === 'Neutral' ? 0.9 : 1.7 }));
      const dot = svgEl('circle', { cx: x, cy: y, r: s.selection === 'Neutral' ? 2.1 : 4.2, fill: col, stroke: s.selection === 'Neutral' ? 'none' : '#ffffff', 'stroke-width': 0.9, style: 'cursor:pointer' });
      dot.addEventListener('mouseenter', e => showTip(e, `位点 ${s.pos} (${s.ref_aa}) ${s.region ? '[' + s.region + ']' : ''}\n初筛判定: ${s.selection} (p = ${s.p_value})\ndN = ${s.dN} · dS = ${s.dS} · dN−dS = ${s.dN_minus_dS}\n残基分布: ${s.alleles}`));
      dot.addEventListener('mouseleave', hideTip);
      svg.appendChild(dot);

      if (s.selection === 'Positive') {
        const lbl = svgEl('text', { x, y: y - 7, 'text-anchor': 'middle', 'font-size': 9.8, 'font-weight': 700, fill: '#b91c1c' });
        lbl.textContent = String(s.pos);
        svg.appendChild(lbl);
      }
    });

    svg.appendChild(svgEl('rect', { x: padL, y: padT, width: pW, height: pH, fill: 'none', stroke: '#334155', 'stroke-width': 1.1 }));
    for (let p = 1; p <= L; p += 25) {
      const gx = sx(p);
      svg.appendChild(svgEl('line', { x1: gx, y1: padT + pH, x2: gx, y2: padT + pH + 5, stroke: '#334155' }));
      const tl = svgEl('text', { x: gx, y: padT + pH + 18, 'text-anchor': 'middle', 'font-size': 10.5, fill: '#334155' });
      tl.textContent = String(p);
      svg.appendChild(tl);
    }
    const yl = svgEl('text', { x: 18, y: padT + pH / 2, 'text-anchor': 'middle', 'font-size': 11.5, 'font-weight': 700, fill: '#0f172a', transform: `rotate(-90 18 ${padT + pH / 2})` });
    yl.textContent = 'Normalized dN − dS';
    svg.appendChild(yl);
    const xl = svgEl('text', { x: padL + pW / 2, y: H - 8, 'text-anchor': 'middle', 'font-size': 12, 'font-weight': 700, fill: '#0f172a' });
    xl.textContent = `${SL.data.subtype} 成熟蛋白密码子位点 (1–${L})`;
    svg.appendChild(xl);
    return svg;
  }

  function buildSlidingWindowSvg() {
    const wins = SL.data.windows;
    const L = SL.data.ha1_len;
    const W = 940, H = 330, padL = 62, padR = 26, padT = 36, padB = 46;
    const pW = W - padL - padR, pH = H - padT - padB;
    const yMax = Math.max(1.6, ...wins.map(w => w.omega)) * 1.12;
    const sx = p => padL + (p / L) * pW;
    const sy = v => padT + pH - (v / yMax) * pH;

    const svg = svgEl('svg', { viewBox: `0 0 ${W} ${H}`, width: W, height: H });
    svg.appendChild(svgEl('rect', { x: 0, y: 0, width: W, height: H, fill: '#ffffff' }));
    const title = svgEl('text', { x: padL, y: 22, 'font-size': 13, 'font-weight': 700, fill: '#0f172a', 'font-family': 'Microsoft YaHei, Arial' });
    title.textContent = `滑动窗口 ω = dN/dS 曲线（虚线 ω = 1.0 为中性演化阈值，高于 1.0 提示正选择富集区）`;
    svg.appendChild(title);

    const y1 = sy(1.0);
    svg.appendChild(svgEl('rect', { x: padL, y: padT, width: pW, height: Math.max(0, y1 - padT), fill: '#fef2f2', 'fill-opacity': 0.55 }));
    svg.appendChild(svgEl('line', { x1: padL, y1: y1, x2: padL + pW, y2: y1, stroke: '#dc2626', 'stroke-width': 1.2, 'stroke-dasharray': '5,4' }));

    const pts = wins.map(w => `${sx(w.center).toFixed(1)},${sy(w.omega).toFixed(1)}`).join(' ');
    svg.appendChild(svgEl('polyline', { points: pts, fill: 'none', stroke: '#006c66', 'stroke-width': 2.3 }));
    wins.forEach(w => {
      const dot = svgEl('circle', { cx: sx(w.center), cy: sy(w.omega), r: 3.0, fill: w.omega > 1 ? '#dc2626' : '#006c66', style: 'cursor:pointer' });
      dot.addEventListener('mouseenter', e => showTip(e, `窗口 ${w.start}–${w.end} aa\nω (dN/dS) = ${w.omega}\ndN = ${w.dN} · dS = ${w.dS}`));
      dot.addEventListener('mouseleave', hideTip);
      svg.appendChild(dot);
    });

    svg.appendChild(svgEl('rect', { x: padL, y: padT, width: pW, height: pH, fill: 'none', stroke: '#334155' }));
    for (let p = 0; p <= L; p += 25) {
      const gx = sx(p);
      svg.appendChild(svgEl('line', { x1: gx, y1: padT + pH, x2: gx, y2: padT + pH + 5, stroke: '#334155' }));
      const tl = svgEl('text', { x: gx, y: padT + pH + 18, 'text-anchor': 'middle', 'font-size': 10.5, fill: '#334155' });
      tl.textContent = String(p);
      svg.appendChild(tl);
    }
    return svg;
  }

  function buildStagedBarSvg() {
    const rows = SL.data.staged || [];
    const W = 680, H = 310, padL = 62, padR = 26, padT = 38, padB = 48;
    const pW = W - padL - padR, pH = H - padT - padB;
    const svg = svgEl('svg', { viewBox: `0 0 ${W} ${H}`, width: W, height: H });
    svg.appendChild(svgEl('rect', { x: 0, y: 0, width: W, height: H, fill: '#ffffff' }));
    if (!rows.length) {
      const t = svgEl('text', { x: W / 2, y: H / 2, 'text-anchor': 'middle', 'font-size': 13, fill: '#64748b' });
      t.textContent = '序列名中未检测到跨越 2 年以上的年份分布，无法自动分期。';
      svg.appendChild(t);
      return svg;
    }
    const yMax = Math.max(1.2, ...rows.map(r => r.omega || 0)) * 1.25;
    const sy = v => padT + pH - (v / yMax) * pH;
    const title = svgEl('text', { x: padL, y: 22, 'font-size': 13, 'font-weight': 700, fill: '#0f172a', 'font-family': 'Microsoft YaHei, Arial' });
    title.textContent = '分时期（年代）选择压力 ω = dN/dS 演替趋势';
    svg.appendChild(title);

    svg.appendChild(svgEl('line', { x1: padL, y1: sy(1.0), x2: padL + pW, y2: sy(1.0), stroke: '#dc2626', 'stroke-dasharray': '5,4' }));
    const step = pW / rows.length;
    rows.forEach((r, i) => {
      const bx = padL + i * step + step * 0.22;
      const bw = step * 0.56;
      const om = r.omega || 0;
      svg.appendChild(svgEl('rect', { x: bx, y: sy(om), width: bw, height: padT + pH - sy(om), rx: 3, fill: om >= 1 ? '#dc2626' : '#006c66' }));
      const vt = svgEl('text', { x: bx + bw / 2, y: sy(om) - 6, 'text-anchor': 'middle', 'font-size': 11, 'font-weight': 700, fill: '#0f172a' });
      vt.textContent = om.toFixed(3);
      svg.appendChild(vt);
      const xt = svgEl('text', { x: bx + bw / 2, y: padT + pH + 18, 'text-anchor': 'middle', 'font-size': 11, 'font-weight': 600, fill: '#334155' });
      xt.textContent = `${r.stage} (n=${r.n_seqs})`;
      svg.appendChild(xt);
    });
    svg.appendChild(svgEl('rect', { x: padL, y: padT, width: pW, height: pH, fill: 'none', stroke: '#334155' }));
    return svg;
  }

  function buildFastSiteTableHtml() {
    const sig = SL.data.sites.filter(s => s.selection !== 'Neutral').sort((a, b) => a.p_value - b.p_value);
    if (!sig.length) return '<div style="color:var(--muted);padding:10px;font-size:12px">当前初筛阈值 α 下未检出显著偏离中性的单个位点。</div>';
    return `<h4 style="font-size:13px;margin:12px 0 6px">极速初筛显著位点清单（共 ${sig.length} 个，p ≤ ${SL.data.alpha}；正式发表请用 HyPhy 共识页）</h4>
      <div style="max-height:240px;overflow:auto"><table class="data-tbl"><thead><tr><th>位点</th><th>参考 AA</th><th>抗原区域</th><th>选择类型</th><th>dN</th><th>dS</th><th>dN − dS</th><th>p-value</th><th>氨基酸分布</th></tr></thead>
      <tbody>${sig.map(s => `<tr><td><b>${s.pos}</b></td><td>${s.ref_aa}</td><td>${s.region || '—'}</td><td style="font-weight:700;color:${s.selection === 'Positive' ? '#dc2626' : '#1d4ed8'}">${s.selection === 'Positive' ? '正选择 (+)' : '纯化选择 (-)'}</td><td>${s.dN}</td><td>${s.dS}</td><td><b>${s.dN_minus_dS}</b></td><td>${s.p_value}</td><td style="font-size:11px">${s.alleles}</td></tr>`).join('')}</tbody></table></div>`;
  }

  function buildStagedTableHtml() {
    const rows = SL.data.staged || [];
    if (!rows.length) return '';
    return `<h4 style="font-size:13px;margin:12px 0 6px">分期选择压力统计表</h4>
      <table class="data-tbl"><thead><tr><th>时期</th><th>序列数</th><th>dN</th><th>dS</th><th>ω (dN/dS)</th><th>Z-score</th><th>p-value</th></tr></thead>
      <tbody>${rows.map(r => `<tr><td><b>${r.stage}</b></td><td>${r.n_seqs}</td><td>${r.dN}</td><td>${r.dS}</td><td><b>${r.omega}</b></td><td>${r.z_score}</td><td>${r.p_value}</td></tr>`).join('')}</tbody></table>`;
  }

  // ============================================================================
  // HyPhy Async Job Launcher & Live Poller
  // ============================================================================
  async function startHyphyRun(overrideExample = null) {
    const methods = Array.from(document.querySelectorAll('#sl-hyphy-methods input:checked')).map(i => i.value);
    if (!methods.length) return toast('请至少勾选一种 HyPhy 方法（如 MEME / FUBAR / FEL / SLAC）', true);

    const useEx = overrideExample || SL.demoMode;
    if (!SL.uploadedFastaFile && !useEx && !SL.data) {
      return toast('请先上传核酸 FASTA 或点击「载入 14 株快测示例 / 48 株模拟示例」', true);
    }

    const treeSrc = $('sl-tree-source').value;
    const fd = new FormData();
    if (SL.uploadedFastaFile && !overrideExample) fd.append('fasta_file', SL.uploadedFastaFile);
    else if (useEx) fd.append('use_example', useEx);
    if (treeSrc === 'upload' && SL.uploadedTreeFile) fd.append('tree_file', SL.uploadedTreeFile);
    if (treeSrc === 'phylo') fd.append('use_phylo_tree', 'true');

    fd.append('subtype', $('sl-subtype').value);
    fd.append('methods', JSON.stringify(methods));
    fd.append('alpha', $('sl-hyphy-alpha').value);
    fd.append('fubar_pp', $('sl-hyphy-pp').value);
    fd.append('dedup', $('sl-hyphy-dedup').checked ? 'true' : 'false');
    fd.append('trim_edges', $('sl-trim').checked ? 'true' : 'false');
    fd.append('cpu', $('sl-hyphy-cpu').value || '6');

    $('sl-btn-run-hyphy').disabled = true;
    $('sl-hyphy-progress').style.display = 'block';
    $('sl-hyphy-prog-bar').style.width = '4%';
    $('sl-hyphy-prog-title').textContent = `正在启动本地 HyPhy (${methods.map(m => m.toUpperCase()).join(' + ')})...`;
    $('sl-hyphy-prog-meta').textContent = '准备中...';
    $('sl-hyphy-log').textContent = '正在提交任务到本机 HyPhy 多线程引擎...';
    $('sl-btn-hyphy-cancel').style.display = 'inline-flex';

    try {
      const startRes = await apiForm('/api/selection/hyphy/start', fd);
      SL.activeJobId = startRes.job_id;
      toast(`正式 HyPhy 任务已启动（${methods.map(m => m.toUpperCase()).join(' + ')}），请查看实时进度`);
      pollHyphyJob();
    } catch (err) {
      $('sl-btn-run-hyphy').disabled = false;
      $('sl-hyphy-prog-title').textContent = '启动失败';
      $('sl-hyphy-log').textContent = err.message;
      toast(err.message, true);
    }
  }

  function pollHyphyJob() {
    clearTimeout(SL.pollTimer);
    if (!SL.activeJobId) return;
    SL.pollTimer = setTimeout(async () => {
      try {
        const st = await apiJson(`/api/selection/hyphy/status?job_id=${encodeURIComponent(SL.activeJobId)}`);
        $('sl-hyphy-prog-bar').style.width = `${st.progress_pct || 0}%`;
        $('sl-hyphy-prog-meta').textContent = `已完成 ${(st.completed_methods || []).length}/${(st.methods || []).length} · 已耗时 ${st.elapsed_s}s`;
        $('sl-hyphy-log').textContent = (st.logs || []).join('\n');
        $('sl-hyphy-log').scrollTop = $('sl-hyphy-log').scrollHeight;

        if (st.status === 'running') {
          $('sl-hyphy-prog-title').textContent = `正在运行：${String(st.current_method || '').toUpperCase()} (${st.progress_pct}%)`;
          pollHyphyJob();
        } else if (st.status === 'done') {
          SL.activeJobId = null;
          $('sl-btn-run-hyphy').disabled = false;
          $('sl-btn-hyphy-cancel').style.display = 'none';
          $('sl-hyphy-prog-title').textContent = `✔ HyPhy 多方法分析完成（共耗时 ${st.elapsed_s}s）`;
          onHyphyLoaded(st.result);
          toast(`HyPhy 分析完成！≥2 方法共识正选择 ${st.result.n_positive_2plus} 个，≥1 方法共 ${st.result.n_positive_any} 个`);
        } else if (st.status === 'cancelled') {
          SL.activeJobId = null;
          $('sl-btn-run-hyphy').disabled = false;
          $('sl-btn-hyphy-cancel').style.display = 'none';
          $('sl-hyphy-prog-title').textContent = '已停止 HyPhy 分析';
          toast('已停止 HyPhy 分析');
        } else {
          SL.activeJobId = null;
          $('sl-btn-run-hyphy').disabled = false;
          $('sl-btn-hyphy-cancel').style.display = 'none';
          $('sl-hyphy-prog-title').textContent = 'HyPhy 执行出错';
          toast(st.error || 'HyPhy 执行出错', true);
        }
      } catch (err) {
        SL.activeJobId = null;
        $('sl-btn-run-hyphy').disabled = false;
        toast(err.message, true);
      }
    }, 1400);
  }

  async function probeHyphyStatus() {
    const box = $('sl-hyphy-status');
    try {
      const hp = await apiJson('/api/selection/hyphy/probe');
      SL.hyphyInfo = hp;
      if (hp.available) {
        box.innerHTML = `<span class="badge-ok">✔ 已检测到正式引擎：</span><b>${hp.version || 'HyPhy'}</b> <span style="color:var(--muted)">(${hp.mode})</span>`;
      } else {
        box.style.background = '#fffbeb';
        box.style.borderColor = '#fcd34d';
        box.innerHTML = `<span class="badge-miss">⚠ 未检测到本机 HyPhy</span><br><span style="font-size:11px;color:#92400e">请到第 7 页「环境与文件」复制一键安装指令（<code>hyphy-pt</code> / <code>conda install -c bioconda hyphy</code>），安装后刷新即可使用。</span>`;
      }
    } catch (e) {
      box.textContent = 'HyPhy 状态检测失败';
    }
  }

  // ============================================================================
  // Wire up Selection Module Events
  // ============================================================================
  document.addEventListener('DOMContentLoaded', () => {
    probeHyphyStatus();

    document.querySelectorAll('[data-sl-view]').forEach(btn => {
      btn.addEventListener('click', () => setSubtab(btn.dataset.slView));
    });

    $('sl-tree-source').addEventListener('change', () => {
      $('sl-tree-upload-row').style.display = $('sl-tree-source').value === 'upload' ? 'flex' : 'none';
    });
    $('sl-btn-pick-tree').addEventListener('click', () => $('sl-file-tree').click());
    $('sl-file-tree').addEventListener('change', e => {
      const f = e.target.files[0];
      if (!f) return;
      SL.uploadedTreeFile = f;
      $('sl-tree-filename').textContent = f.name;
    });

    $('sl-btn-open').addEventListener('click', () => $('sl-file-fa').click());
    $('sl-file-fa').addEventListener('change', async e => {
      const f = e.target.files[0]; if (!f) return;
      SL.uploadedFastaFile = f;
      SL.demoMode = null;
      SL.hyphyData = null;
      renderJsonDownloadChips();
      toast('已上传序列，正在执行快速初筛（完成后可点右侧启动正式 HyPhy 多方法分析）...');
      const fd = new FormData();
      fd.append('fasta_file', f);
      fd.append('subtype', $('sl-subtype').value);
      fd.append('alpha', $('sl-alpha').value);
      fd.append('window_size', $('sl-win-sz').value);
      fd.append('window_step', $('sl-win-st').value);
      fd.append('trim_edges', $('sl-trim').checked ? 'true' : 'false');
      try {
        const res = await apiForm('/api/selection/analyze', fd);
        onFastLoaded(res);
        setSubtab('sites');
        toast(`初筛完成！可点击右侧「▶ 启动正式 HyPhy 多方法分析」跑 MEME/FUBAR/FEL/SLAC`);
      } catch (err) { toast(err.message, true); }
    });

    $('sl-btn-demo-small').addEventListener('click', async () => {
      SL.uploadedFastaFile = null;
      SL.demoMode = 'small';
      SL.hyphyData = null;
      renderJsonDownloadChips();
      if (SL.hyphyInfo && SL.hyphyInfo.available) {
        startHyphyRun('small');
      } else {
        toast('未检测到本机 HyPhy，请先在「环境与文件」页安装 hyphy-pt', true);
      }
    });

    $('sl-btn-demo').addEventListener('click', async () => {
      SL.uploadedFastaFile = null;
      SL.demoMode = 'full';
      SL.hyphyData = null;
      renderJsonDownloadChips();
      toast('正在对内置 48 株模拟 H5 示例执行极速初筛（约 2–3 秒）...');
      try {
        const res = await apiJson('/api/selection/analyze', {
          use_example: true, subtype: $('sl-subtype').value,
          alpha: parseFloat($('sl-alpha').value),
          window_size: parseInt($('sl-win-sz').value, 10),
          window_step: parseInt($('sl-win-st').value, 10),
          trim_edges: $('sl-trim').checked,
        });
        onFastLoaded(res);
        setSubtab('sites');
        toast(`${res.n_seqs} 株极速初筛完成（全局 ω=${res.global_stats.omega}）！点击右侧可运行正式 HyPhy`);
      } catch (err) { toast(err.message, true); }
    });

    $('sl-btn-run-hyphy').addEventListener('click', () => startHyphyRun(null));
    $('sl-btn-hyphy-cancel').addEventListener('click', async () => {
      if (!SL.activeJobId) return;
      try {
        await apiJson('/api/selection/hyphy/cancel', { job_id: SL.activeJobId });
      } catch (e) {}
    });

    // Live re-thresholding for HyPhy consensus without re-running!
    ['sl-hyphy-alpha', 'sl-hyphy-pp', 'sl-min-consensus'].forEach(id => {
      $(id).addEventListener('change', () => {
        if (SL.hyphyData) {
          renderMetricsStrip();
          updateExportPreview();
          if (SL.activeView === 'consensus') renderActiveSelView();
        }
      });
    });

    $('sl-btn-recalc').addEventListener('click', async () => {
      if (!SL.data && !SL.uploadedFastaFile && !SL.demoMode) return toast('请先上传核酸 FASTA 或载入内置示例', true);
      try {
        const res = await apiJson('/api/selection/analyze', {
          subtype: $('sl-subtype').value,
          alpha: parseFloat($('sl-alpha').value),
          window_size: parseInt($('sl-win-sz').value, 10),
          window_step: parseInt($('sl-win-st').value, 10),
          trim_edges: $('sl-trim').checked,
        });
        onFastLoaded(res);
        toast('已按新参数刷新极速初筛与窗口/分期图！');
      } catch (err) { toast(err.message, true); }
    });

    // Save positive selection sites (.csv) & Send to 3D Crystal Structure (BOTH toolbar & inspector!)
    function doSaveSelSites() {
      const sites = getExportableSelectionSites();
      const tag = SL.hyphyData ? 'HyPhy_PositiveSites' : 'FastSLAC_PositiveSites';
      window.CAU.saveSitesFile(sites, `${tag}_${$('sl-subtype').value}.csv`, '06_selection_hyphy');
    }
    function doSendSelToCrystal() {
      const sites = getExportableSelectionSites();
      window.CAU.sendSitesToStructure(sites, {
        subtype: $('sl-subtype').value,
        sourceLabel: SL.hyphyData ? 'HyPhy 多方法正选择位点' : '选择压力初筛正选择位点',
        replace: true,
        autoRender: $('sl-crystal-autorender').checked,
      });
    }
    $('sl-btn-save-sites').addEventListener('click', doSaveSelSites);
    $('sl-btn-save-sites-side').addEventListener('click', doSaveSelSites);
    $('sl-btn-to-crystal').addEventListener('click', doSendSelToCrystal);
    $('sl-btn-to-crystal-side').addEventListener('click', doSendSelToCrystal);

    $('sl-btn-svg').addEventListener('click', () => downloadSvgElement(SL.currentSvg, `Selection_${SL.activeView}_${$('sl-subtype').value}.svg`));
    $('sl-btn-png').addEventListener('click', () => downloadSvgAsPng(SL.currentSvg, `Selection_${SL.activeView}_${$('sl-subtype').value}.png`, 3));
    $('sl-btn-csv').addEventListener('click', () => {
      if (SL.hyphyData && SL.activeView === 'consensus') {
        const rows = evalConsensusSites();
        const cols = ['pos', 'ref_aa', 'alt_aa', 'region', 'n_pos_methods', 'pos_methods', 'MEME_p', 'FUBAR_PP_pos', 'FEL_p', 'SLAC_p_pos', 'alleles'];
        const csv = [cols.join(','), ...rows.map(r => [
          r.pos, r.ref_aa, r.alt_aa, r.region, r._nPos, r._posMethods.join('+'),
          r.meme ? r.meme.p_value : '', r.fubar ? r.fubar.pp_pos : '',
          r.fel ? r.fel.p_value : '', r.slac ? r.slac.p_pos : '', r.alleles,
        ].map(v => `"${String(v ?? '').replace(/"/g, '""')}"`).join(','))].join('\n');
        downloadText('\uFEFF' + csv, `Selection_HyPhy_Consensus_${SL.hyphyData.subtype}.csv`, 'text/csv;charset=utf-8');
        return;
      }
      if (!SL.data) return toast('暂无可导出的选择压力结果', true);
      const cols = ['pos', 'ref_aa', 'modal_aa', 'region', 'n_obs', 's_obs', 'dN', 'dS', 'dN_minus_dS', 'omega', 'p_value', 'selection', 'alleles'];
      const csv = [cols.join(','), ...SL.data.sites.map(r => cols.map(c => `"${String(r[c] ?? '').replace(/"/g, '""')}"`).join(','))].join('\n');
      downloadText('\uFEFF' + csv, `Selection_FastSLAC_${SL.data.subtype}.csv`, 'text/csv;charset=utf-8');
    });
  });
})();
