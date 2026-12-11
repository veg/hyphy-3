// aBSREL method config: branch-level episodic diversifying selection (Adaptive Branch-Site
// Random Effects Likelihood). The hero draws the phylogeny colored by each branch's inferred
// omega-class proportions and labelled with Holm-Bonferroni corrected p-values; the table lists
// branches with omega-class complexity and site support; the drawer inspects rate distributions
// and branch-site EBF / ER profiles.

import { AbsrelData } from '../data/absrel-data.js';
import { KpiBar } from '../components/kpi-bar.js';
import { ResultsTable, closestCalls } from '../components/results-table.js';
import { Drawer } from '../components/drawer.js';
import { BranchTree } from '../components/branch-tree.js';
import { PALETTE } from '../data/palette.js';
import { formatThreshold, formatPValue, formatP, formatOmega, formatEBF } from '../core/format.js';
import { escapeSvgText } from '../core/export.js';

export const ABSREL_CONTROLLER = {
  title: 'Holm p Cutoff',
  statistic: 'p',
  direction: 'le',
  scale: 'log',
  min: 0.0001,
  max: 0.25,
  step: 0.001,
  presets: [0.01, 0.05, 0.1],
  seed: 0.05,
  format: formatThreshold,
  caption: ({ threshold }) => `Holm-Bonferroni corrected LRT p ≤ ${formatThreshold(threshold)}`
};

function absrelFormatDeltaAicc(data) {
  const b = data?.fits?.baseline?.aicc;
  const f = data?.fits?.full?.aicc;
  if (b == null || f == null) return null;
  const d = b - f;
  return `ΔAICc ${d >= 0 ? '+' : ''}${d.toFixed(1)} vs MG94`;
}

export const ABSREL_KPI_CARDS = [
  {
    id: 'alignment',
    valueId: 'sites',
    subId: 'taxa',
    label: 'Alignment',
    placeholder: '— Branches',
    value: (stats, { data }) => `${data.numTaxa} Taxa · ${data.numSites.toLocaleString()} Codons`,
    sub: (stats) => `${stats.totalBranches} branches (${stats.tested} tested)`,
    tone: 'ink'
  },
  {
    id: 'positive',
    label: 'Episodic Selection',
    placeholder: 'Branches (Holm p ≤ α)',
    value: (stats) => `▲ ${stats.positive}`,
    sub: (stats, { threshold }) => {
      const pct = ((stats.positive / Math.max(1, stats.tested)) * 100).toFixed(1);
      return `${pct}% of tested (Holm p ≤ ${formatThreshold(threshold)})`;
    },
    tone: (stats) => (stats.positive > 0 ? 'accent' : 'ink')
  },
  {
    id: 'complexity',
    label: 'Adaptive Complexity',
    placeholder: 'Rate Classes',
    value: (stats) => `${stats.multiRate} multi-rate`,
    sub: (stats, { data }) => absrelFormatDeltaAicc(data) || `${stats.totalBranches - stats.multiRate} single-rate`,
    tone: 'ink'
  }
];

function absrelSegmentStroke(omega, colors = PALETTE) {
  if (omega > 1) return colors.accent;
  if (omega < 1) return colors.purifying;
  return colors.ink;
}

export function absrelOmegaBar(rateDist, widthPx = 74) {
  if (!Array.isArray(rateDist) || !rateDist.length) return '';
  const segs = rateDist.map(c => {
    const pct = Math.max(0, Math.min(100, (c.proportion || 0) * 100));
    const color = c.omega > 1 ? PALETTE.accent : (c.omega < 1 ? PALETTE.purifying : PALETTE.stone);
    return `<span title="ω=${formatOmega(c.omega)} (${pct.toFixed(1)}%)" style="display:inline-block;height:100%;width:${pct.toFixed(2)}%;background:${color};"></span>`;
  }).join('');
  return `<span style="display:inline-flex;width:${widthPx}px;height:7px;border-radius:2px;overflow:hidden;border:1px solid ${PALETTE.hairline};vertical-align:middle;">${segs}</span>`;
}

function absrelCallBadge(r, threshold) {
  if (!r.is_tested) {
    return { tone: 'neutral', cls: 'omega-invariant', text: 'Untested', detail: 'Background branch (not tested)' };
  }
  if (r.corrected_p_value != null && r.corrected_p_value <= threshold) {
    return { tone: 'div', cls: 'omega-div', text: '▲ Episodic', detail: '▲ Episodic Diversifying Selection' };
  }
  return { tone: 'neutral', cls: '', text: 'Neutral', detail: 'No significant positive selection' };
}

export class AbsrelTreeHero {
  constructor(container, options = {}) {
    this.container = container;
    this.options = Object.assign({
      threshold: 0.05,
      exportName: 'hyphy_absrel_tree',
      onSiteSelect: null
    }, options);
    this.data = null;
    this.threshold = this.options.threshold;
    this.lengthMode = 'full_adaptive';
    this.internalLabels = false;
    this.cladogram = false;

    this.card = document.createElement('div');
    this.card.className = 'hyphy-evidence-plot';
    this.card.innerHTML = `
      <div class="evidence-plot-header">
        <div class="plot-title-group">
          <span class="plot-title">Lineage Selection Phylogeny</span>
          <span class="plot-subtitle" id="absrel-hero-sub">Proportional ω distributions · Holm p ≤ ${formatThreshold(this.threshold)}</span>
        </div>
        <div class="plot-actions">
          <div class="segmented-control" id="absrel-len-toggle">
            <button type="button" class="seg-btn active" data-mode="full_adaptive">Adaptive</button>
            <button type="button" class="seg-btn" data-mode="baseline_mg94">MG94</button>
            <button type="button" class="seg-btn" data-mode="cladogram">Cladogram</button>
          </div>
          <button type="button" class="plot-tool-btn" id="absrel-internal-btn" title="Show internal node names">Labels</button>
          <div class="plot-export-group">
            <button type="button" class="plot-tool-btn" id="absrel-svg-btn" title="Export Vector SVG">SVG</button>
            <button type="button" class="plot-tool-btn" id="absrel-png-btn" title="Export PNG">PNG</button>
          </div>
        </div>
      </div>
      <div style="padding: 12px 16px; max-height: 540px; overflow-y: auto;" id="absrel-tree-scroll">
        <div id="absrel-tree-host"></div>
      </div>
    `;
    this.container.appendChild(this.card);

    this.subEl = this.card.querySelector('#absrel-hero-sub');
    this.treeHost = this.card.querySelector('#absrel-tree-host');
    this.tree = new BranchTree(this.treeHost, {
      lengthKey: this.lengthMode,
      exportName: this.options.exportName,
      style: (node, meta, colors) => this.branchStyle(node, meta, colors),
      leafLabel: (node, meta) => {
        if (meta?.is_tested && meta.corrected_p_value != null && meta.corrected_p_value <= this.threshold) {
          return `${node.name} (p=${formatPValue(meta.corrected_p_value)})`;
        }
        return node.name;
      },
      onHover: (name) => {
        if (!name || !this.data) {
          this.updateSubtitle();
          return;
        }
        const row = this.data.getBranch(name);
        if (!row) return;
        const pTxt = row.is_tested && row.corrected_p_value != null ? `Holm p = ${formatPValue(row.corrected_p_value)}` : 'not tested';
        this.subEl.textContent = `${row.branch} · ${row.rate_classes} ω class${row.rate_classes === 1 ? '' : 'es'} · max ω = ${formatOmega(row.max_omega)} · ${pTxt}`;
      },
      onSelect: (name) => {
        if (name && typeof this.options.onSiteSelect === 'function') {
          this.options.onSiteSelect(name, 'summary');
        }
      }
    });

    this.card.querySelector('#absrel-len-toggle')?.addEventListener('click', (e) => {
      const btn = e.target.closest('button[data-mode]');
      if (!btn) return;
      this.setLengthMode(btn.dataset.mode);
    });
    const labelsBtn = this.card.querySelector('#absrel-internal-btn');
    labelsBtn?.addEventListener('click', () => {
      this.internalLabels = !this.internalLabels;
      this.tree.options.internalLabels = this.internalLabels;
      labelsBtn.style.borderColor = this.internalLabels ? PALETTE.accent : '';
      this.tree.render();
    });
    this.card.querySelector('#absrel-svg-btn')?.addEventListener('click', () => this.tree.exportSVG());
    this.card.querySelector('#absrel-png-btn')?.addEventListener('click', () => this.tree.exportPNG());
  }

  branchStyle(node, meta, colors) {
    if (!meta) return null;
    if (meta.is_tested === false) {
      return { stroke: colors.branchGrey, width: 1.1, dash: [4, 3] };
    }
    const p = meta.corrected_p_value;
    const isSig = p != null && p <= this.threshold;
    const segments = (meta.rate_distribution || [])
      .filter(c => c.proportion > 0)
      .map(c => ({ fraction: c.proportion, stroke: absrelSegmentStroke(c.omega, colors) }));
    if (isSig) {
      return {
        stroke: colors.accent,
        width: 3.2,
        segments: segments.length ? segments : undefined,
        label: p === 0 ? 'p < 1e-16' : `p=${formatPValue(p)}`
      };
    }
    return {
      stroke: colors.ink,
      width: meta.rate_classes >= 2 ? 1.5 : 1.2,
      segments: segments.length > 1 ? segments : undefined
    };
  }

  setLengthMode(mode) {
    this.lengthMode = mode;
    this.card.querySelectorAll('#absrel-len-toggle .seg-btn').forEach(btn => {
      btn.classList.toggle('active', btn.dataset.mode === mode);
    });
    this.tree.options.cladogram = mode === 'cladogram';
    this.tree.options.lengthKey = mode === 'cladogram' ? null : mode;
    if (this.data?.treeNewick) {
      this.tree.setTree(this.data.treeNewick, this.data.nodeMeta);
    }
  }

  updateSubtitle() {
    if (!this.data) return;
    const stats = this.data.getStats(this.threshold);
    this.subEl.textContent = `${stats.positive} of ${stats.tested} tested branches selected (Holm p ≤ ${formatThreshold(this.threshold)})`;
  }

  refreshLegend() {
    const items = [
      { label: `ω > 1 class (Holm p ≤ ${formatThreshold(this.threshold)})`, stroke: PALETTE.accent },
      { label: 'ω < 1 class', stroke: PALETTE.purifying },
      { label: 'Neutral / Not significant', stroke: PALETTE.ink }
    ];
    if (this.data?.capabilities?.hasUntested) {
      items.push({ label: 'Untested', stroke: PALETTE.branchGrey, dash: true });
    }
    this.tree.setLegend(items);
  }

  setData(data) {
    this.data = data;
    this.cladogram = (data?.numTaxa || 0) > 80;
    if (this.cladogram && this.lengthMode !== 'cladogram') {
      this.setLengthMode('cladogram');
    } else if (data?.treeNewick) {
      this.tree.setTree(data.treeNewick, data.nodeMeta);
    }
    this.refreshLegend();
    this.updateSubtitle();
  }

  setThreshold(p) {
    this.threshold = p;
    this.refreshLegend();
    this.updateSubtitle();
    this.tree.render();
  }

  selectSite(branchName) {
    this.tree.select(branchName);
  }

  render() {
    this.tree.render();
  }

  destroy() {
    this.tree.destroy();
  }
}

export function absrelColumns(data) {
  return [
    {
      id: 'branch',
      header: 'Branch',
      width: 150,
      alwaysShown: true,
      cell: (r) => {
        const tag = r.type === 'internal'
          ? `<span class="ev-tag" style="margin-left:6px;background:var(--inset);color:var(--stone);">internal</span>`
          : '';
        return `<td class="font-mono font-bold">${escapeSvgText(r.branch)}${tag}</td>`;
      },
      csv: [{ header: 'Branch', value: r => r.branch }, { header: 'Type', value: r => r.type }],
      sort: r => r.branch
    },
    {
      id: 'regime',
      header: 'Regime',
      width: 120,
      cell: (r, { threshold }) => {
        const b = absrelCallBadge(r, threshold);
        return `<td><span class="omega-badge ${b.cls}">${b.text}</span></td>`;
      },
      csv: [{ header: 'Regime', value: (r, { threshold }) => absrelCallBadge(r, threshold).text }],
      sort: (r) => r.is_tested ? (r.corrected_p_value ?? 1) : 2
    },
    {
      id: 'omega_dist',
      header: 'ω Distribution',
      width: 185,
      title: 'Inferred ω rate classes and maximum ω (weight%)',
      cell: (r) => {
        const pct = Math.round((r.max_omega_proportion || 0) * 100);
        return `<td class="font-mono">${r.rate_classes} ${absrelOmegaBar(r.rate_distribution, 58)} <span style="color:var(--stone);font-size:10px;">${formatOmega(r.max_omega)} (${pct}%)</span></td>`;
      },
      csv: [
        { header: 'Rate Classes', value: r => r.rate_classes },
        { header: 'Max Omega', value: r => r.max_omega },
        { header: 'Max Omega Proportion', value: r => r.max_omega_proportion }
      ],
      sort: r => r.max_omega ?? 0
    },
    {
      id: 'sites_ebf',
      header: 'Sites EBF≥100',
      width: 105,
      availableWhen: caps => caps.ebfCount,
      title: 'Sites on this branch with Empirical Bayes Factor >= 100 for ω > 1',
      cell: (r) => {
        if (!r.is_tested || r.sites_ebf_100 == null) return '<td class="font-mono" style="color:var(--stone);">—</td>';
        const badge = r.sites_ebf_100 > 0
          ? `<span class="ebf-branch-badge ebf-active">⚡ ${r.sites_ebf_100}</span>`
          : '<span class="font-mono" style="color:var(--stone);">0</span>';
        return `<td>${badge}</td>`;
      },
      csv: [{ header: 'Sites EBF>=100', value: r => r.sites_ebf_100 ?? '' }],
      sort: r => r.sites_ebf_100 ?? -1
    },
    {
      id: 'lrt',
      header: 'LRT',
      width: 85,
      cell: (r) => `<td class="font-mono">${r.lrt != null ? r.lrt.toFixed(2) : '—'}</td>`,
      csv: [{ header: 'LRT', value: r => r.lrt ?? '' }],
      sort: r => r.lrt ?? -1
    },
    {
      id: 'corrected_p_value',
      header: 'Holm p',
      width: 95,
      cell: (r, { threshold }) => {
        if (!r.is_tested || r.corrected_p_value == null) return '<td class="font-mono" style="color:var(--stone);">—</td>';
        const isSig = r.corrected_p_value <= threshold;
        return `<td class="font-mono pval-cell ${isSig ? 'pval-sig font-bold' : ''}" style="${isSig ? `color:${PALETTE.accent};` : ''}">${formatPValue(r.corrected_p_value)}</td>`;
      },
      csv: [{ header: 'Corrected p-value', value: r => r.corrected_p_value ?? '' }],
      sort: r => r.corrected_p_value ?? 2
    },
    {
      id: 'uncorrected_p_value',
      header: 'Uncorrected p',
      width: 105,
      hiddenByDefault: true,
      cell: (r) => `<td class="font-mono">${r.is_tested && r.uncorrected_p_value != null ? formatPValue(r.uncorrected_p_value) : '—'}</td>`,
      csv: [{ header: 'Uncorrected p-value', value: r => r.uncorrected_p_value ?? '' }],
      sort: r => r.uncorrected_p_value ?? 2
    },
    {
      id: 'baseline_omega',
      header: 'MG94 ω',
      width: 85,
      hiddenByDefault: true,
      cell: (r) => `<td class="font-mono">${r.baseline_omega != null ? formatOmega(r.baseline_omega) : '—'}</td>`,
      csv: [{ header: 'Baseline omega', value: r => r.baseline_omega ?? '' }],
      sort: r => r.baseline_omega ?? -1
    },
    {
      id: 'full_branch_length',
      header: 'Length',
      width: 85,
      hiddenByDefault: true,
      cell: (r) => `<td class="font-mono">${r.full_branch_length != null ? r.full_branch_length.toFixed(4) : '—'}</td>`,
      csv: [{ header: 'Full Branch Length', value: r => r.full_branch_length ?? '' }],
      sort: r => r.full_branch_length ?? -1
    },
    {
      id: 'actions',
      header: 'Inspect',
      width: 80,
      align: 'right',
      alwaysShown: true,
      cell: (r) => `<td style="text-align: right;"><button type="button" class="btn-inspect" data-action="summary" data-branch="${escapeSvgText(r.branch)}">Inspect</button></td>`
    }
  ];
}

export const ABSREL_FILTERS = [
  {
    id: 'positive',
    key: 'pos',
    glyph: '▲',
    label: 'Episodic',
    count: (stats) => stats.positive,
    test: (r, t) => r.is_tested && r.corrected_p_value != null && r.corrected_p_value <= t,
    subtitle: (n, t) => `Showing ${n} branch(es) under episodic selection (Holm p ≤ ${formatThreshold(t)})`
  },
  {
    id: 'tested',
    key: 'tested',
    label: 'Tested',
    count: (stats) => stats.tested,
    test: (r) => r.is_tested,
    subtitle: (n) => `Showing ${n} tested branches`
  },
  {
    id: 'all',
    key: 'all',
    label: 'All Branches',
    count: (stats) => stats.totalBranches,
    test: () => true,
    subtitle: (n) => `Showing all ${n} branches`
  }
];

function absrelEmptyState(t, { rows }) {
  const closest = closestCalls(
    rows.filter(r => r.is_tested && r.corrected_p_value != null),
    r => r.corrected_p_value,
    5
  );
  return {
    icon: '▲',
    title: `No branch reaches Holm p ≤ ${formatThreshold(t)}`,
    desc: 'No tested lineage showed significant episodic diversifying selection at the current Holm-Bonferroni threshold.',
    jump: { filter: 'all', label: 'Show all branches' },
    fallback: closest
  };
}

export const absrelRow = (data, key) => data.getBranch(key);

export function absrelSiteProfileSVG(values, label, thresholdVal = 100) {
  if (!Array.isArray(values) || !values.length) return '';
  const w = 440;
  const h = 110;
  const padL = 36;
  const padR = 10;
  const padT = 10;
  const padB = 22;
  const plotW = w - padL - padR;
  const plotH = h - padT - padB;
  const logVals = values.map(v => Math.log10(Math.max(1e-2, Math.min(1e6, v || 0))));
  const minY = -0.5;
  const maxY = Math.max(2.5, ...logVals);
  const scaleX = i => padL + (values.length === 1 ? plotW / 2 : (i / (values.length - 1)) * plotW);
  const scaleY = lv => padT + (1 - Math.max(0, Math.min(1, (lv - minY) / (maxY - minY)))) * plotH;
  const thrY = scaleY(Math.log10(thresholdVal));

  const points = logVals.map((lv, i) => `${scaleX(i).toFixed(1)},${scaleY(lv).toFixed(1)}`).join(' ');
  const dots = values.map((v, i) => v >= thresholdVal
    ? `<circle cx="${scaleX(i).toFixed(1)}" cy="${scaleY(logVals[i]).toFixed(1)}" r="2.6" fill="${PALETTE.accent}"/>`
    : '').join('');

  return `<svg viewBox="0 0 ${w} ${h}" style="width:100%;height:auto;border:1px solid ${PALETTE.gridLine};border-radius:4px;background:${PALETTE.panel};">
    <line x1="${padL}" y1="${thrY.toFixed(1)}" x2="${w - padR}" y2="${thrY.toFixed(1)}" stroke="${PALETTE.accent}" stroke-dasharray="4 3" stroke-width="1"/>
    <text x="${padL - 4}" y="${(thrY + 3).toFixed(1)}" text-anchor="end" font-size="9" fill="${PALETTE.accent}">${thresholdVal}</text>
    <polyline fill="none" stroke="${PALETTE.ink}" stroke-width="1.2" points="${points}"/>
    ${dots}
    <text x="${padL}" y="${h - 6}" font-size="9" fill="${PALETTE.stone}">Codon 1</text>
    <text x="${w - padR}" y="${h - 6}" text-anchor="end" font-size="9" fill="${PALETTE.stone}">${escapeSvgText(label)} · Codon ${values.length}</text>
  </svg>`;
}

export const ABSREL_DRAWER = {
  emptyTag: 'Branch —',
  row: absrelRow,
  header: (r, { threshold }) => {
    const badge = absrelCallBadge(r, threshold);
    return { tag: r.branch, tone: badge.tone, badge: badge.detail };
  },
  tabs: [
    {
      id: 'summary',
      label: 'Branch &amp; ω',
      comment: 'Branch test statistics and omega rate distribution',
      render: (panel, r) => {
        const distRows = (r.rate_distribution || []).map((c, idx) => {
          const pct = ((c.proportion || 0) * 100).toFixed(2);
          const tag = c.omega > 1 ? 'Diversifying (ω > 1)' : (c.omega < 1 ? 'Purifying (ω < 1)' : 'Neutral (ω = 1)');
          return `<tr>
            <td class="font-mono">ω<sub>${idx + 1}</sub></td>
            <td class="font-mono font-bold">${formatOmega(c.omega)}</td>
            <td class="font-mono">${pct}%</td>
            <td>${tag}</td>
          </tr>`;
        }).join('');

        const esEnHtml = (r.full_es != null && r.full_en != null) ? `
          <div class="drawer-stat-card">
            <span class="dstat-label">Synonymous (eS)</span>
            <span class="dstat-value font-mono">${r.full_es.toFixed(4)}</span>
            <span class="dstat-sub">subs / site</span>
          </div>
          <div class="drawer-stat-card">
            <span class="dstat-label">Non-synonymous (eN)</span>
            <span class="dstat-value font-mono">${r.full_en.toFixed(4)}</span>
            <span class="dstat-sub">subs / site</span>
          </div>` : '';

        panel.innerHTML = `
          <div class="drawer-section">
            <div class="drawer-stats-grid">
              <div class="drawer-stat-card">
                <span class="dstat-label">Holm Corrected p</span>
                <span class="dstat-value font-mono">${r.is_tested && r.corrected_p_value != null ? formatP(r.corrected_p_value) : 'Untested'}</span>
                <span class="dstat-sub">${r.is_tested && r.uncorrected_p_value != null ? `Uncorrected p = ${formatPValue(r.uncorrected_p_value)}` : 'Background branch'}</span>
              </div>
              <div class="drawer-stat-card">
                <span class="dstat-label">LRT Statistic</span>
                <span class="dstat-value font-mono">${r.is_tested && r.lrt != null ? r.lrt.toFixed(2) : '—'}</span>
                <span class="dstat-sub">${r.rate_classes} rate class${r.rate_classes === 1 ? '' : 'es'}</span>
              </div>
              <div class="drawer-stat-card">
                <span class="dstat-label">Baseline MG94 ω</span>
                <span class="dstat-value font-mono">${r.baseline_omega != null ? formatOmega(r.baseline_omega) : '—'}</span>
                <span class="dstat-sub">MG94 len ${r.baseline_branch_length != null ? r.baseline_branch_length.toFixed(4) : '—'}</span>
              </div>
              <div class="drawer-stat-card">
                <span class="dstat-label">Full Adaptive Length</span>
                <span class="dstat-value font-mono">${r.full_branch_length != null ? r.full_branch_length.toFixed(4) : '—'}</span>
                <span class="dstat-sub">Mean ω = ${formatOmega(r.mean_omega)}</span>
              </div>
              ${esEnHtml}
            </div>
          </div>
          <div class="drawer-section">
            <div class="drawer-section-header"><span>Rate Distribution</span><span>${absrelOmegaBar(r.rate_distribution, 96)}</span></div>
            <div class="events-table-wrapper">
              <table class="events-table">
                <thead><tr><th>Class</th><th>ω</th><th>Proportion</th><th>Regime</th></tr></thead>
                <tbody>${distRows}</tbody>
              </table>
            </div>
          </div>
        `;
      }
    },
    {
      id: 'sites',
      label: 'Site Support',
      comment: 'Per-site branch-site EBF and LRT evidence ratio profile',
      availableWhen: (data) => Boolean(data?.capabilities?.siteProfiles),
      unavailable: 'Per-site branch support profiles are not present in this file.',
      render: (panel, r) => {
        const ebf = r.site_ebf;
        const er = r.site_er;
        if ((!ebf || !ebf.length) && (!er || !er.length)) {
          panel.innerHTML = `<div class="sub-history-callout">This branch was inferred with ${r.rate_classes === 1 ? '1 rate class' : 'no ω > 1 mixture component'}, so no branch-site EBF/ER profile applies.</div>`;
          return;
        }
        const primary = (ebf && ebf.length) ? ebf : er;
        const primaryLabel = (ebf && ebf.length) ? 'Empirical Bayes Factor (ω_max > 1)' : 'Site LRT Evidence Ratio';
        const ranked = primary
          .map((val, idx) => ({
            site: idx + 1,
            ebf: ebf ? ebf[idx] : null,
            er: er ? er[idx] : null,
            score: val
          }))
          .sort((a, b) => b.score - a.score)
          .slice(0, 15);

        const rowsHtml = ranked.map(item => `<tr>
          <td class="font-mono font-bold">#${item.site}</td>
          <td class="font-mono">${item.ebf != null ? formatEBF(item.ebf) : '—'}</td>
          <td class="font-mono">${item.er != null ? formatEBF(item.er) : '—'}</td>
        </tr>`).join('');

        panel.innerHTML = `
          <div class="drawer-section">
            <div class="drawer-section-header"><span>${primaryLabel}</span><span>EBF ≥ 100 dashed line</span></div>
            ${absrelSiteProfileSVG(primary, primaryLabel, 100)}
          </div>
          <div class="drawer-section">
            <div class="drawer-section-header"><span>Top Supporting Sites</span><span>Top ${ranked.length}</span></div>
            <div class="events-table-wrapper">
              <table class="events-table">
                <thead><tr><th>Codon</th><th>EBF</th><th>LRT ER</th></tr></thead>
                <tbody>${rowsHtml}</tbody>
              </table>
            </div>
          </div>
        `;
      }
    }
  ]
};

export function absrelDiagnostics(data) {
  const fitItem = (label, fit) => fit && fit.logL != null ? `
      <div class="diag-item">
        <span class="diag-lbl">${label}</span>
        <span class="diag-val font-mono">lnL ${fit.logL.toFixed(2)}${fit.aicc != null ? ` · AICc ${fit.aicc.toFixed(2)}` : ''}${fit.parameters != null ? ` · p=${fit.parameters}` : ''}</span>
      </div>` : '';
  const stats = data.getStats(data.runThreshold);
  return `
      <div class="diag-item">
        <span class="diag-lbl">Analysis Method</span>
        <span class="diag-val">aBSREL (Adaptive Branch-Site REL)</span>
      </div>
      <div class="diag-item">
        <span class="diag-lbl">Branches Tested</span>
        <span class="diag-val font-mono">${stats.tested} of ${stats.totalBranches} (run cutoff p ≤ ${data.runThreshold})</span>
      </div>
      ${fitItem('Nucleotide GTR', data.fits?.gtr)}
      ${fitItem('Baseline MG94xREV', data.fits?.baseline)}
      ${fitItem('Full Adaptive Model', data.fits?.full)}
    `;
}

export const ABSREL_CONFIG = {
  id: 'absrel',
  Parser: AbsrelData,
  controller: ABSREL_CONTROLLER,
  formatLabel: (data) => data.formatLabel,
  row: absrelRow,
  defaultFilter: 'positive',
  kpis: (parent, hooks) => new KpiBar(parent, {
    cards: ABSREL_KPI_CARDS,
    controller: ABSREL_CONTROLLER,
    threshold: hooks.threshold,
    statistic: hooks.statistic,
    onThresholdChange: hooks.onThresholdChange
  }),
  hero: (parent, hooks) => new AbsrelTreeHero(parent, {
    threshold: hooks.threshold,
    onSiteSelect: hooks.onSiteSelect
  }),
  table: (parent, hooks) => new ResultsTable(parent, {
    title: 'Branch Selection Results',
    placeholder: 'Loading aBSREL branch results...',
    rowKey: 'branch',
    virtualize: true,
    rows: data => data.allBranches,
    columns: absrelColumns,
    filters: ABSREL_FILTERS,
    defaultFilter: hooks.filterType || 'positive',
    defaultSort: { column: 'corrected_p_value', dir: 'asc' },
    search: {
      placeholder: 'Search branch name...',
      match: (r, q) => r.branch.toLowerCase().includes(q),
      noMatch: { title: 'No branch matches', desc: 'Try clearing the branch search filter.' }
    },
    emptyState: absrelEmptyState,
    exportName: 'hyphy_absrel_branches',
    threshold: hooks.threshold,
    statistic: hooks.statistic,
    filterType: hooks.filterType,
    onSelect: (key, row, action) => hooks.onSiteSelect(key, action)
  }),
  drawer: (container, hooks) => new Drawer(container, Object.assign({}, ABSREL_DRAWER, {
    siblings: hooks.siblings,
    onStep: hooks.onStep,
    threshold: hooks.threshold,
    statistic: hooks.statistic,
    onClose: hooks.onClose
  })),
  diagnostics: absrelDiagnostics
};
