// FEL method config: site-level pervasive selection, alpha vs beta per codon
// The site components below also serve MEME, which supplies its own evidence preset

import { FELData } from '../data/fel-data.js';
import { KpiBar } from '../components/kpi-bar.js';
import { EvidencePlot, evidenceTipRow } from '../components/evidence-plot.js';
import { ResultsTable, closestCalls } from '../components/results-table.js';
import { Drawer } from '../components/drawer.js';
import { SiteTree } from '../components/site-tree.js';
import { translateCodon } from '../data/genetic-code.js';
import { formatOmegaInf, formatThreshold, formatPValue, formatEBF, escapeHtml } from '../core/format.js';
import { csvQuote } from '../core/export.js';

// Diagnostics rows for the global MG94 fit, from v3 model_fits or legacy fits
export function mg94FitItems(raw) {
  const codonFit = raw.model_fits?.codon_mg94 || raw.fits?.['Global MG94xREV'];
  if (!codonFit) return '';
  const logL = codonFit.log_likelihood ?? codonFit['Log Likelihood'];
  const aicc = codonFit.aicc ?? codonFit['AIC-c'];
  let html = '';
  if (logL != null) {
    html += `
          <div class="diag-item">
            <span class="diag-lbl">MG94 Log-Likelihood</span>
            <span class="diag-val font-mono">${Number(logL).toFixed(2)}</span>
          </div>
        `;
  }
  if (aicc != null) {
    html += `
          <div class="diag-item">
            <span class="diag-lbl">MG94 AICc</span>
            <span class="diag-val font-mono">${Number(aicc).toFixed(2)}</span>
          </div>
        `;
  }
  return html;
}

function felDiagnostics(data) {
  const m = data.analysisType ? data.analysisType.toUpperCase() : 'FEL';
  return `
      <div class="diag-item">
        <span class="diag-lbl">Analysis Method</span>
        <span class="diag-val">${escapeHtml(m)} (Fixed Effects Likelihood)</span>
      </div>
      <div class="diag-item">
        <span class="diag-lbl">Codon Sites</span>
        <span class="diag-val font-mono">${data.numSites}</span>
      </div>
      <div class="diag-item">
        <span class="diag-lbl">Taxa / Sequences</span>
        <span class="diag-val font-mono">${data.numTaxa}</span>
      </div>
      <div class="diag-item">
        <span class="diag-lbl">Global Mean dN/dS (ω)</span>
        <span class="diag-val font-mono">${formatOmegaInf(data.globalOmega, 3)}</span>
      </div>
    ` + mg94FitItems(data.raw || {});
}

// Site p-value cutoff shared by FEL and MEME
export const SITE_P_THRESHOLD = {
  title: 'Significance Cutoff',
  statistic: 'p',
  direction: 'le',
  min: 0.001,
  max: 0.2,
  step: 0.005,
  presets: [0.1, 0.05, 0.01],
  seed: 0.1,
  format: formatThreshold
};

// Share of all sites, as the KPI sub lines print it
export function sitePercent(count, stats) {
  return ((count / Math.max(1, stats.totalSites)) * 100).toFixed(1);
}

export const ALIGNMENT_KPI = {
  id: 'alignment',
  valueId: 'sites',
  subId: 'taxa',
  label: 'Alignment',
  placeholder: '— Taxa',
  value: (stats, { data }) => `${data.numSites.toLocaleString()} Codons`,
  sub: (stats, { data }) => `${data.numTaxa} Taxa`,
  tone: 'ink'
};

function omegaPressure(omega) {
  if (omega < 0.2) return 'Strong Purifying Constraint';
  if (omega < 0.7) return 'Pervasive Purifying Selection';
  if (omega <= 1.2) return 'Nearly Neutral Evolution';
  return 'Diversifying Selection';
}

export const FEL_KPI_CARDS = [
  ALIGNMENT_KPI,
  {
    id: 'omega',
    comment: 'Global Mean dN/dS Card',
    label: 'Global Mean dN/dS (ω)',
    placeholder: 'Gene-wide Pressure',
    value: (stats, { data }) => formatOmegaInf(data.globalOmega),
    sub: (stats, { data }) => omegaPressure(data.globalOmega),
    tone: 'ink'
  },
  {
    id: 'div',
    comment: 'Diversifying Sites (Adaptive) Card',
    cardClass: 'kpi-card-div',
    label: 'Diversifying (Positive)',
    placeholder: 'Sites (β > α)',
    value: (stats) => `▲ ${stats.diversifying}`,
    sub: (stats) => `${sitePercent(stats.diversifying, stats)}% of sites (β > α)`,
    tone: 'accent'
  },
  {
    id: 'pur',
    comment: 'Purifying Sites (Negative) Card',
    cardClass: 'kpi-card-pur',
    label: 'Purifying (Constraint)',
    placeholder: 'Sites (α > β)',
    value: (stats) => `▼ ${stats.purifying}`,
    sub: (stats) => `${sitePercent(stats.purifying, stats)}% of sites (α > β)`,
    tone: 'purifying'
  }
];

// Results table columns shared with MEME
export const CODON_COLUMN = {
  id: 'codon',
  header: 'Codon',
  width: 70,
  cell: (r) => `<td class="font-mono font-bold site-cell">
              <span class="site-number">#${r.site}</span>
            </td>`,
  csv: [{ header: 'Codon', value: (r) => r.site }],
  sort: (r) => r.site
};

export const LRT_COLUMN = {
  id: 'lrt',
  header: 'LRT',
  width: 80,
  cell: (r) => `<td class="font-mono lrt-cell">${r.lrt.toFixed(2)}</td>`,
  csv: [{ header: 'LRT', value: (r) => r.lrt }],
  sort: (r) => r.lrt
};

function siteHistory(r) {
  return r.history || (r.events?.length ? `${r.events.length} events` : '—');
}

export const SUBSTITUTIONS_COLUMN = {
  id: 'substitutions',
  header: 'Substitutions Reconstructed',
  cell: (r) => `<td class="sub-cell" title="${escapeHtml(siteHistory(r))}">
              <div class="sub-text-wrapper">${escapeHtml(siteHistory(r))}</div>
            </td>`,
  csv: [{ header: 'Substitutions', value: (r) => csvQuote(r.history) }]
};

export const SITE_ACTIONS_COLUMN = {
  id: 'actions',
  header: 'Inspect / Tree',
  width: 140,
  align: 'right',
  cell: (r) => `<td style="text-align: right; white-space: nowrap;">
              <button type="button" class="btn-inspect" data-action="summary" data-site="${r.site}">Inspect</button>
              <button type="button" class="btn-tree" data-action="tree" data-site="${r.site}" title="View Site Phylogeny Tree">🌳 Tree</button>
            </td>`
};

const felDiversifying = (r, t) => r.pValue <= t && r.beta > r.alpha;
const felPurifying = (r, t) => r.pValue <= t && r.alpha > r.beta;

function felRegime(r, t) {
  if (felDiversifying(r, t)) return 'Diversifying';
  return felPurifying(r, t) ? 'Purifying' : 'Neutral';
}

export const FEL_COLUMNS = [
  CODON_COLUMN,
  {
    id: 'rates',
    header: 'Rates (α : β)',
    width: 130,
    cell: (r) => `<td class="font-mono rates-cell">
              <span class="rate-alpha font-mono" title="Synonymous rate (α)">α=${r.alpha.toFixed(2)}</span>
              <span class="rate-sep">|</span>
              <span class="rate-beta font-mono" title="Non-synonymous rate (β)">β=${r.beta.toFixed(2)}</span>
            </td>`,
    csv: [
      { header: 'Alpha (dS)', value: (r) => r.alpha },
      { header: 'Beta (dN)', value: (r) => r.beta }
    ],
    sort: (r) => r.beta - r.alpha
  },
  {
    id: 'balance',
    header: 'Balance (dS vs dN)',
    width: 140,
    cell: (r) => {
      const maxRate = Math.max(0.1, r.alpha + r.beta);
      const alphaPct = Math.round((r.alpha / maxRate) * 100);
      const betaPct = Math.round((r.beta / maxRate) * 100);
      return `<td class="balance-cell">
              <div class="micro-balance-bar" title="dS: ${r.alpha.toFixed(2)} vs dN: ${r.beta.toFixed(2)}">
                <div class="bar-alpha" style="width: ${alphaPct}%;"></div>
                <div class="bar-beta" style="width: ${betaPct}%;"></div>
              </div>
            </td>`;
    }
  },
  {
    id: 'omega',
    header: 'ω (dN/dS)',
    width: 90,
    cell: (r, { threshold }) => {
      const badge = { Diversifying: 'omega-div', Purifying: 'omega-pur', Neutral: '' }[felRegime(r, threshold)];
      return `<td class="omega-cell">
              <span class="omega-badge ${badge}">${formatOmegaInf(r.omega)}</span>
            </td>`;
    },
    csv: [{ header: 'dN/dS (Omega)', value: (r) => isFinite(r.omega) ? r.omega : 'Infinity' }],
    sort: (r) => r.omega
  },
  LRT_COLUMN,
  {
    id: 'p',
    header: 'p-value',
    width: 90,
    cell: (r, { threshold }) => `<td class="font-mono pval-cell ${r.pValue <= threshold ? 'pval-sig font-bold' : ''}">${formatPValue(r.pValue)}</td>`,
    csv: [{ header: 'p-value', value: (r) => r.pValue }],
    sort: (r) => r.pValue
  },
  {
    id: 'regime',
    csv: [{ header: 'Regime', value: (r, { threshold }) => felRegime(r, threshold) }]
  },
  SUBSTITUTIONS_COLUMN,
  SITE_ACTIONS_COLUMN
];

// FEL filters also carry the empty state's wording: the unit that missed the
// cutoff, the evidence it lacked and the opposite direction to jump to
export const FEL_FILTERS = [
  {
    id: 'diversifying',
    key: 'div',
    glyph: '▲',
    label: 'Diversifying',
    unit: 'diversifying site',
    evidence: 'positive selection (β > α)',
    opposite: 'purifying',
    leans: (r) => r.beta > r.alpha,
    count: (stats) => stats.diversifying,
    test: felDiversifying,
    subtitle: (n, t) => `Showing ${n} diversifying sites (β > α, p ≤ ${formatThreshold(t)})`
  },
  {
    id: 'purifying',
    key: 'pur',
    glyph: '▼',
    label: 'Purifying',
    unit: 'purifying site',
    evidence: 'purifying selection (α > β)',
    opposite: 'diversifying',
    leans: (r) => r.alpha > r.beta,
    count: (stats) => stats.purifying,
    test: felPurifying,
    subtitle: (n, t) => `Showing ${n} purifying sites (α > β, p ≤ ${formatThreshold(t)})`
  },
  {
    id: 'significant',
    key: 'sig',
    label: 'All Significant',
    unit: 'site',
    count: (stats) => stats.significant,
    test: (r, t) => r.pValue <= t,
    subtitle: (n, t) => `Showing ${n} significant sites (p ≤ ${formatThreshold(t)})`
  },
  {
    id: 'all',
    key: 'all',
    label: 'All Sites',
    unit: 'site',
    count: (stats) => stats.totalSites,
    test: () => true,
    subtitle: (n) => `Showing all ${n} codon sites`
  }
];

// Jump to the opposite direction when it has sites, else show this direction's
// closest calls by p
function felEmptyState(t, { filter, stats, rows }) {
  const title = `No ${filter.unit} reaches p ≤ ${formatThreshold(t)}`;
  const desc = filter.evidence && `No codon site showed evidence of ${filter.evidence} at the current threshold.`;
  const other = FEL_FILTERS.find(f => f.id === filter.opposite);
  const otherCount = other ? other.count(stats) : 0;
  if (otherCount > 0) {
    return { icon: filter.glyph, title, desc, jump: { filter: other.id, label: `View ${other.label} Sites (${other.glyph} ${otherCount})` } };
  }
  const leaning = filter.leans ? rows.filter(filter.leans) : rows;
  return { icon: filter.glyph, title, desc, fallback: closestCalls(leaning, r => r.pValue) };
}

export const SITE_SEARCH = {
  placeholder: 'Search codon or AA...',
  match: (r, q) => String(r.site).includes(q)
    || (r.history || '').toLowerCase().includes(q)
    || (r.rootAA || '').toLowerCase().includes(q),
  noMatch: { title: 'No Matching Sites', desc: 'No codon sites match your current filter and search query.' }
};

export const FEL_TABLE = {
  title: 'Candidate Sites',
  placeholder: 'Filtered by selective regime',
  rowKey: 'site',
  rows: (data) => data.siteResults,
  columns: FEL_COLUMNS,
  filters: FEL_FILTERS,
  defaultFilter: 'diversifying',
  defaultSort: { column: 'codon', dir: 'asc' },
  search: SITE_SEARCH,
  emptyState: felEmptyState,
  exportName: 'hyphy_fel_candidates'
};

// Drawer: a site's header badge, then the Overview & Events and Site Tree tabs.
// The overview's markup is whitespace-sensitive like the table's; do not reformat it.

const FEL_BADGES = {
  Diversifying: { tone: 'div', badge: '▲ Diversifying Selection' },
  Purifying: { tone: 'pur', badge: '▼ Purifying Selection' },
  Neutral: { tone: 'neutral', badge: 'Neutral Evolution' }
};

function felDrawerHeader(r, { threshold }) {
  return Object.assign({ tag: `Codon #${r.site}` }, FEL_BADGES[felRegime(r, threshold)]);
}

// Substitution events and root state at a site, from the row or the result's site maps
export function siteSubstitutions(r, data) {
  const events = r.events || data.eventsBySite[r.site] || [];
  const rootCodon = r.rootCodon || (data.rootCodons?.[r.site - 1]) || '---';
  const rootAA = r.rootAA || (data.rootAA?.[r.site - 1]) || translateCodon(rootCodon);
  return { events, rootCodon, rootAA };
}

function felRatesGrid(r, threshold) {
  const isSig = r.pValue <= threshold;
  const isDiv = felDiversifying(r, threshold);
  const isPur = felPurifying(r, threshold);
  const omegaStr = formatOmegaInf(r.omega);
  const pStr = formatPValue(r.pValue, 3);
  return `
        <div class="drawer-section">
          <div class="drawer-section-title">Maximum Likelihood Rates</div>
          <div class="drawer-stats-grid">
            <div class="drawer-stat-card">
              <div class="dstat-label">Synonymous Rate (α)</div>
              <div class="dstat-value font-mono font-bold">${r.alpha.toFixed(2)}</div>
              <div class="dstat-sub">dS estimate</div>
            </div>
            <div class="drawer-stat-card">
              <div class="dstat-label">Non-synonymous Rate (β)</div>
              <div class="dstat-value font-mono font-bold">${r.beta.toFixed(2)}</div>
              <div class="dstat-sub">dN estimate</div>
            </div>
            <div class="drawer-stat-card">
              <div class="dstat-label">Ratio (ω = dN/dS)</div>
              <div class="dstat-value font-mono font-bold">${omegaStr}</div>
              <div class="dstat-sub">${isDiv ? 'Positive Selection' : (isPur ? 'Constraint' : 'Neutral')}</div>
            </div>
            <div class="drawer-stat-card">
              <div class="dstat-label">LRT Statistic</div>
              <div class="dstat-value font-mono font-bold">${r.lrt.toFixed(2)}</div>
              <div class="dstat-sub">2ΔlnL (vs neutral)</div>
            </div>
            <div class="drawer-stat-card">
              <div class="dstat-label">p-value</div>
              <div class="dstat-value font-mono font-bold ${isSig ? 'text-orange' : ''}">${pStr}</div>
              <div class="dstat-sub">${isSig ? 'Statistically Significant' : 'Not Significant'}</div>
            </div>
            <div class="drawer-stat-card">
              <div class="dstat-label">Neutral Rate (α=β)</div>
              <div class="dstat-value font-mono font-bold">${(r.alpha_null ?? 0).toFixed(2)}</div>
              <div class="dstat-sub">Null model rate</div>
            </div>
          </div>
        </div>
      `;
}

// Rates grid and branch section, then the reconstructed substitutions and extant codons
function siteOverviewMarkup(r, data, ratesGridHtml, ebfSectionHtml, { events, rootCodon, rootAA }) {
  const extantCodons = {};
  for (const seq of Object.values(data.sequences || {})) {
    const codon = seq.substr((r.site - 1) * 3, 3).toUpperCase();
    if (codon && codon.length === 3 && codon !== '---') {
      extantCodons[codon] = (extantCodons[codon] || 0) + 1;
    }
  }

  let html = `
      <!-- 1. Rates Grid -->
      ${ratesGridHtml}

      <!-- 2. Branches Under Episodic Selection (MEME Only) -->
      ${ebfSectionHtml}

      <!-- 3. Reconstructed Substitutions -->
      <div class="drawer-section">
        <div class="drawer-section-title">
          <span>Reconstructed Substitutions</span>
          <span class="root-badge">Root: <strong>${escapeHtml(rootCodon)}</strong> (${escapeHtml(rootAA)})</span>
        </div>
        <div class="sub-history-callout">
          <strong>Summary:</strong> ${escapeHtml(r.history) || 'No substitutions detected (fully conserved site)'}
        </div>
    `;

  if (events.length > 0) {
    html += `
        <div class="events-table-wrapper">
          <table class="events-table">
            <thead>
              <tr>
                <th>Branch</th>
                <th>Transition</th>
                <th>Type</th>
                <th>Distance</th>
                <th style="text-align: right;">Surprise</th>
              </tr>
            </thead>
            <tbody>
      `;

    for (const ev of events) {
      const isMultiHit = (ev.nt_distance > 1);
      const typeClass = ev.is_synonymous ? 'ev-syn' : 'ev-nonsyn';
      const typeLabel = ev.is_synonymous ? 'Synonymous' : 'Non-synonymous';
      const distLabel = `${ev.nt_distance || 1}nt${isMultiHit ? ' ⚡' : ''}`;
      const surpriseStr = ev.surprise_bits != null ? `${ev.surprise_bits.toFixed(1)} bits` : '—';
      const ebf = r.branchEBF?.[ev.branch];
      const ebfTag = (ebf != null && ebf >= 100)
        ? `<span class="ebf-branch-badge ebf-active" style="margin-left: 6px; font-size: 8.5px; padding: 1px 4px;">⚡ EBF ${formatEBF(ebf)}</span>`
        : '';

      html += `
          <tr>
            <td class="font-mono">${escapeHtml(ev.branch)}${ebfTag}</td>
            <td class="font-mono">
              <strong>${escapeHtml(ev.parent_codon || rootCodon)}</strong> (${escapeHtml(ev.parent_aa || rootAA)}) → 
              <strong>${escapeHtml(ev.child_codon)}</strong> (${escapeHtml(ev.child_aa)})
            </td>
            <td><span class="ev-tag ${typeClass}">${typeLabel}</span></td>
            <td class="font-mono ${isMultiHit ? 'text-orange font-bold' : ''}">${distLabel}</td>
            <td style="text-align: right;" class="font-mono">${surpriseStr}</td>
          </tr>
        `;
    }

    html += `
            </tbody>
          </table>
        </div>
      `;
  } else {
    html += `
        <div class="empty-events-notice">
          No branch-specific substitution events reconstructed for this codon site.
        </div>
      `;
  }

  html += `</div>`;

  // 4. Extant Residues (if present)
  if (Object.keys(extantCodons).length > 0) {
    html += `
        <div class="drawer-section">
          <div class="drawer-section-title">Observed Extant Residues</div>
          <div class="extant-chips-grid">
      `;
    for (const [codon, count] of Object.entries(extantCodons)) {
      html += `
          <div class="extant-chip">
            <span class="extant-codon font-mono">${escapeHtml(codon)}</span>
            <span class="extant-count font-mono">×${count}</span>
          </div>
        `;
    }
    html += `
          </div>
        </div>
      `;
  }

  return html;
}

// Overview & Events tab around a method's rates grid and optional branch section
export function siteOverviewTab(ratesGrid, branchSection = () => '') {
  return {
    id: 'summary',
    label: 'Overview &amp; Events',
    comment: 'Rates and events table',
    render: (panel, r, { data, threshold }) => {
      const subs = siteSubstitutions(r, data);
      panel.innerHTML = siteOverviewMarkup(r, data, ratesGrid(r, threshold), branchSection(r, subs), subs);
    }
  };
}

// Always shown: SiteTree draws its own 'No tree available' notice for a result
// without a tree, as the legacy FEL baseline does
export const SITE_TREE_TAB = {
  id: 'tree',
  label: 'Site Tree 🌳',
  comment: 'SiteTree component mounted here',
  mount: (panel) => new SiteTree(panel),
  render: (panel, r, { key, view }) => view.setSite(key, r)
};

// A site-keyed result's row: the shell's event detail and the drawer both look rows up here
export function siteRow(data, site) {
  return data.getSite(site);
}

export const FEL_DRAWER = {
  emptyTag: 'Codon #—',
  row: siteRow,
  header: felDrawerHeader,
  tabs: [siteOverviewTab(felRatesGrid), SITE_TREE_TAB]
};

// The hero calls a significant site by direction: diversifying when beta > alpha,
// purifying when alpha > beta
export function felEvidenceTone(r, track) {
  if (r.pValue > track.threshold) return null;
  if (r.beta > r.alpha) return 'div';
  return r.alpha > r.beta ? 'pur' : null;
}

export const FEL_EVIDENCE = {
  tone: felEvidenceTone,
  badges: { div: '▲ Diversifying Selection', pur: '▼ Purifying Selection' },
  rows: (r) => [
    evidenceTipRow('β (dN)', r.beta.toFixed(2)),
    evidenceTipRow('dN/dS (ω)', formatOmegaInf(r.omega))
  ],
  signed: (r) => (r.beta >= r.alpha ? 1 : -1) * r.negLogP,
  diff: (r) => r.beta - r.alpha,
  subtitles: {
    manhattan: '−log₁₀(p) vs Codon Position',
    signed: 'Signed Evidence: +Diversifying / −Purifying',
    diff: 'Absolute Rate Difference: β (dN) − α (dS)'
  }
};

export function siteEvidencePlot(parent, hooks, preset, exportName = 'hyphy_fel_evidence_plot') {
  return new EvidencePlot(parent, {
    preset,
    exportName,
    threshold: hooks.threshold,
    onSiteSelect: (site) => hooks.onSiteSelect(site)
  });
}

export function siteDrawer(container, hooks, drawer) {
  return new Drawer(container, Object.assign({}, drawer, {
    threshold: hooks.threshold,
    statistic: hooks.statistic,
    siblings: hooks.siblings,
    onStep: hooks.onStep,
    onClose: hooks.onClose
  }));
}

export function siteResultsTable(parent, hooks, table) {
  return new ResultsTable(parent, Object.assign({}, table, {
    threshold: hooks.threshold,
    statistic: hooks.statistic,
    filterType: hooks.filterType,
    onSelect: (site, row, action) => hooks.onSiteSelect(site, action)
  }));
}

// controller seeds the shell's threshold and statistic when neither the caller nor the
// run sets them; row(data, key) looks up the row an event or the drawer reports.
// Each factory gets the shell's hooks: { threshold, statistic, filterType,
// onThresholdChange(p), onStatisticChange(statistic), onSiteSelect(key, tab), onClose() }
export const FEL_CONFIG = {
  id: 'fel',
  Parser: FELData,
  formatLabel: (data) => data.formatLabel,
  controller: SITE_P_THRESHOLD,
  row: siteRow,
  defaultFilter: FEL_TABLE.defaultFilter,
  kpis: (parent, hooks) => new KpiBar(parent, {
    cards: FEL_KPI_CARDS,
    controller: SITE_P_THRESHOLD,
    threshold: hooks.threshold,
    statistic: hooks.statistic,
    onThresholdChange: hooks.onThresholdChange,
    onStatisticChange: hooks.onStatisticChange
  }),
  hero: (parent, hooks) => siteEvidencePlot(parent, hooks, FEL_EVIDENCE),
  table: (parent, hooks) => siteResultsTable(parent, hooks, FEL_TABLE),
  drawer: (container, hooks) => siteDrawer(container, hooks, FEL_DRAWER),
  diagnostics: felDiagnostics
};
