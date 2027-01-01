// Prong 3: Headless JS/DOM torture suite across all standalone summary HTML reports,
// hyphy-eye/ohmic viewers, characterize SPA, epistatic_landscape HTML, and web/index.html.
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { mkdtempSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import vm from 'node:vm';
import { test } from 'node:test';

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
const hyphy3 = process.env.HYPHY3_BIN || '';

function makeElement(id, store) {
  if (!store.has(id)) {
    const attrs = new Map();
    const listeners = new Map();
    store.set(id, {
      id,
      innerHTML: '',
      textContent: '',
      value: '',
      style: {},
      classList: { add() {}, remove() {}, toggle() {}, contains() { return false; } },
      children: [],
      setAttribute(k, v) { attrs.set(k, String(v)); },
      getAttribute(k) { return attrs.has(k) ? attrs.get(k) : null; },
      appendChild(child) { this.children.push(child); return child; },
      removeChild(child) { this.children = this.children.filter(c => c !== child); return child; },
      addEventListener(evt, fn) {
        if (!listeners.has(evt)) listeners.set(evt, []);
        listeners.get(evt).push(fn);
      },
      dispatch(evt) {
        for (const fn of (listeners.get(evt) || [])) fn({ target: this, currentTarget: this });
      },
      querySelector() {
        const el = makeElement(id + '__qs', store);
        if (!el.childNodes) el.childNodes = [{ nodeValue: '' }];
        return el;
      },
      querySelectorAll(sel) {
        if (sel === 'th') {
          const matches = [...this.innerHTML.matchAll(/data-col="([^"]+)"/g)];
          return matches.map((m, idx) => {
            const th = makeElement(`${id}__th_${idx}`, store);
            th.setAttribute('data-col', m[1]);
            return th;
          });
        }
        return [];
      },
    });
  }
  return store.get(id);
}

const SUMMARY_METHODS = [
  'busted', 'busted-ph', 'relax', 'prime', 'contrast-fel', 'toggle', 'mss',
  'forecast', 'tree', 'joint-align', 'expcm', 'esm-busted', 'esm-fel',
  'esm-meme', 'esm-relax', 'esm-contrast-fel',
];

test('all 16 standalone summary report templates render safely in node:vm with p=0, null sort, and hostile filenames', { skip: !hyphy3 }, () => {
  const work = mkdtempSync(path.join(tmpdir(), 'hyphy3-html-torture-'));
  try {
    for (const method of SUMMARY_METHODS) {
      const jsonPath = path.join(work, `a\\b"c'd_${method}.json`);
      const htmlPath = path.join(work, `${method}.html`);
      const fixture = {
        schema_version: '3.0.0',
        analysis: { id: method, name: method.toUpperCase() },
        dataset: { taxa: ['</script><script>throw new Error("XSS")</script>', 'T2'], codon_sites: 3 },
        statistical_tests: { gene_level: { statistic_value: 12.5, p_value: 0.0 } },
        site_results: {
          columns: ['site', 'p_value'],
          data: { site: [1, 2, 3], p_value: [null, 0.05, 0.0] },
        },
      };
      writeFileSync(jsonPath, JSON.stringify(fixture));
      execFileSync(hyphy3, ['report', jsonPath, '--html', htmlPath]);
      const html = readFileSync(htmlPath, 'utf8');
      assert.equal((html.match(/<\/script>/gi) || []).length, 1, `${method}: script tag escaped`);
      const scriptMatch = html.match(/<script>([\s\S]*?)<\/script>/);
      assert.ok(scriptMatch, `${method}: expected inline script`);

      const store = new Map();
      const ctx = vm.createContext({
        document: {
          getElementById: (id) => makeElement(id, store),
          createElement: () => ({ click() {} }),
        },
        Blob,
        URL: { createObjectURL: () => 'blob:mock' },
        console,
      });
      vm.runInContext(scriptMatch[1], ctx, { timeout: 5000 });
      const reportHtml = store.get('report-root').innerHTML;
      assert.ok(!reportHtml.includes('<script>throw'), `${method}: XSS payload escaped`);
      // Trigger ascending and descending sort on p_value column
      const ths = store.get('main-thead').querySelectorAll('th');
      assert.equal(ths.length, 2);
      ths[1].dispatch('click'); // asc by p_value: 0, 0.05, null
      const rowsAsc = [...store.get('main-tbody').innerHTML.matchAll(/<tr><td[^>]*>(\d+)<\/td>/g)].map(m => Number(m[1]));
      assert.deepEqual(rowsAsc, [3, 2, 1], `${method}: null must sort to bottom ascending`);
      ths[1].dispatch('click'); // desc by p_value: 0.05, 0, null
      const rowsDesc = [...store.get('main-tbody').innerHTML.matchAll(/<tr><td[^>]*>(\d+)<\/td>/g)].map(m => Number(m[1]));
      assert.deepEqual(rowsDesc, [2, 3, 1], `${method}: null must sort to bottom descending`);
    }
  } finally {
    rmSync(work, { recursive: true, force: true });
  }
});

test('fel-viewer and ohmic-viewer modules pass zero-span, null p-value, --pvalue 0, escaping, and aBSREL default filter invariants', async () => {
  const { niceStep, roundedDomain, roundedTicks } = await import(path.join(root, 'viz/fel-viewer/src/components/posterior-plot.js'));
  const { escapeHtml } = await import(path.join(root, 'viz/fel-viewer/src/core/format.js'));
  const { thresholdAttribute } = await import(path.join(root, 'viz/fel-viewer/src/shell/viewer-shell.js'));
  const { DFELData } = await import(path.join(root, 'viz/fel-viewer/src/data/dfel-data.js'));
  const { SLACData } = await import(path.join(root, 'viz/fel-viewer/src/data/slac-data.js'));
  const { parseNewick, ohmicEscapeHtml } = await import(path.join(root, 'viz/ohmic-viewer/src/data/ohmic-data.js'));

  assert.equal(niceStep(0), 1);
  assert.deepEqual(roundedDomain([]), [-1, 1]);
  assert.deepEqual(roundedDomain([0, 0, 0]), [-1, 1]);
  assert.ok(roundedTicks(-1, 1).length >= 2);
  assert.equal(thresholdAttribute('0'), 0);
  assert.equal(escapeHtml('<script>"&\'</script>'), '&lt;script&gt;&quot;&amp;&#39;&lt;/script&gt;');
  assert.equal(ohmicEscapeHtml('<img src=x onerror=1>'), '&lt;img src=x onerror=1&gt;');

  // Ohmic Newick parser handles spaces, quotes, {tags}, and [comments]
  const parsed = parseNewick("('Taxon, 1'{FG}:0.1 [c], Taxon_2:0.2);");
  assert.ok(parsed && parsed.leaves && parsed.leaves.length === 2);

  // dFEL / SLAC never treat null p-values as significant
  const dfelNull = new DFELData({
    schema_version: '3.0.0',
    analysis: { id: 'dfel', settings: { pvalue: 0.01 } },
    site_results: { data: { site: [1], alpha: [1.0], beta: [2.0], lrt: [0.0], p_value: [null] } },
  });
  assert.equal(dfelNull.siteResults[0].pValue, null);
  assert.equal(dfelNull.siteResults[0].negLogP, 0);

  const slacNull = new SLACData({
    MLE: {
      headers: [['ES', ''], ['EN', ''], ['S', ''], ['N', ''], ['dS', ''], ['dN', ''], ['dN-dS', ''], ['P [dN/dS > 1]', ''], ['P [dN/dS < 1]', ''], ['Total branch length', '']],
      content: { '0': { 'by-site': { RESOLVED: [[1, 1, 0, 0, 0, 0, 0, null, null, 0.1]] } } },
    },
  });
  assert.equal(slacNull.siteResults[0].pPos, null);
  assert.equal(slacNull.siteResults[0].pNeg, null);
});

test('characterize.hpp SPA and web/index.html inline scripts compile cleanly and guard null/zero/GC3/p-thresholds', () => {
  const charHeader = readFileSync(path.join(root, 'include/hyphy/analyses/characterize.hpp'), 'utf8');
  const start = charHeader.indexOf('// Global UI state');
  const end = charHeader.indexOf('</script>', start);
  assert.ok(start >= 0 && end > start);
  const spaScript = charHeader.slice(start, end);
  new vm.Script('const DATA = {}; const DATASET_LABEL = "test";\n' + spaScript);
  assert.ok(spaScript.includes('function getPThreshold('));
  assert.ok(spaScript.includes('function getFdrThreshold('));
  assert.ok(!spaScript.includes('bp.gc_cp3 || 0.5'));
  assert.ok(!spaScript.includes('s.simes_omnibus_q || 1.0'));

  const webHtml = readFileSync(path.join(root, 'web/index.html'), 'utf8');
  assert.ok(!webHtml.includes('bp.absrel_p_value || 1'));
  assert.ok(!webHtml.includes('bp.relax_k || 1'));
  assert.ok(!webHtml.includes('bp.relax_p_value || 1'));
  assert.ok(!webHtml.includes('nd.empirical_omega || 0.25'));
  assert.ok(webHtml.includes('function isFiniteNum('));
});

test('ResultsTable handles invalid filterType diversifying without throwing on aBSREL filters', async () => {
  const { ResultsTable } = await import(path.join(root, 'viz/fel-viewer/src/components/results-table.js'));
  const store = new Map();
  const prevDoc = globalThis.document;
  globalThis.document = {
    getElementById: (id) => makeElement(id, store),
    createElement: (tag) => makeElement(`el_${tag}_${store.size}`, store),
  };
  try {
    const sampleRows = [{ branch: 'Human', p: 0.01 }, { branch: 'Mouse', p: 0.5 }];
    const table = new ResultsTable(makeElement('mount', store), {
      rowKey: 'branch',
      columns: [
        { id: 'branch', header: 'Branch', cell: (r) => r.branch, sort: (r) => r.branch },
        { id: 'p', header: 'p', cell: (r) => String(r.p), sort: (r) => r.p },
      ],
      filters: [
        { id: 'positive', key: 'pos', label: 'Positive', count: (s) => s.positive, subtitle: (n) => `${n} positive`, test: (r, thr) => r.p <= thr },
        { id: 'all', key: 'all', label: 'All', count: (s) => s.total, subtitle: (n) => `${n} total`, test: () => true },
      ],
      defaultFilter: 'positive',
      filterType: 'diversifying',
      threshold: 0.05,
      rows: (d) => d.rows,
    });
    table.setData({
      rows: sampleRows,
      getStats: (thr) => ({ positive: sampleRows.filter(r => r.p <= thr).length, total: sampleRows.length }),
    });
    assert.equal(table.filterType, 'positive');
    assert.equal(table.visibleRows().length, 1);
    assert.equal(table.visibleRows()[0].branch, 'Human');
  } finally {
    globalThis.document = prevDoc;
  }
});

test('characterize.hpp SPA sorts p=0 before 0.05 and null last in both directions and handles gc_cp3=0 + quoted Newick', () => {
  const charHeader = readFileSync(path.join(root, 'include/hyphy/analyses/characterize.hpp'), 'utf8');
  const start = charHeader.indexOf('// Global UI state');
  const end = charHeader.indexOf('</script>', start);
  assert.ok(start >= 0 && end > start);
  const spaScript = charHeader.slice(start, end);
  const fixture = {
    analysis: { p_value_threshold: 0.05, fdr_threshold: 0.10 },
    alignment_and_network: {
      num_taxa: 3, num_codons: 2,
      tree_newick: "('Taxon, 1:A':0.1,B:0.2,C:0.3);",
      extended_newick: "('Taxon, 1:A':0.1,B:0.2,C:0.3);",
    },
    recombination_bridges: [],
    genetic_code_audit: { evaluated: false },
    compositional_audit: { directional_drift_active: false },
    gene_wide_selection: { omega_classes: [0.1, 0.5, 1.0], omega_weights: [0.7, 0.2, 0.1], error_sink_weight: 0.0, lrt: 0.0, p_value: 1.0, has_positive_selection: false },
    clade_macro_regime: { triggered: false, regime_groups: [] },
    summary_counts: { sites_simes_fdr_significant: 0, sites_simes_diversifying: 0, sites_simes_purifying: 0, branches_episodic_diversifying: 1 },
    site_atlas: [
      { site: 1, alpha: 1.0, beta_pervasive: 0.2, beta_plus: 0.2, weight_plus: 0.0, fel_lrt: 0.0, fel_p_value: 1.0, dfel_lrt: 0.0, dfel_p_value: 1.0, meme_lrt: 0.0, meme_p_value: 1.0, simes_omnibus_p: 1.0, simes_omnibus_q: 1.0, simes_omnibus_div_p: 1.0, simes_omnibus_div_q: 1.0, purifying_p_value: 1.0, purifying_bh_q: 1.0, fdr_significant: false, fdr_family: 'none', artifact_eliminated: false, classification: 'Neutral' },
    ],
    branch_profiles: [
      { branch_name: 'Taxon, 1:A', is_leaf: true, branch_length_subs: 0.1, synonymous_subs_per_site: 0.05, nonsynonymous_subs_per_site: 0.05, absrel_p_value: null, absrel_holm_p: null, absrel_bh_q: null, relax_k: 1.0, relax_p_value: 1.0, relax_bh_q: 1.0, gc_cp3: 0.0 },
      { branch_name: 'B', is_leaf: true, branch_length_subs: 0.2, synonymous_subs_per_site: 0.1, nonsynonymous_subs_per_site: 0.1, absrel_p_value: 0.05, absrel_holm_p: 0.05, absrel_bh_q: 0.05, relax_k: 1.0, relax_p_value: 1.0, relax_bh_q: 1.0, gc_cp3: 0.5 },
      { branch_name: 'C', is_leaf: true, branch_length_subs: 0.3, synonymous_subs_per_site: 0.15, nonsynonymous_subs_per_site: 0.15, absrel_p_value: 0.0, absrel_holm_p: 0.0, absrel_bh_q: 0.0, relax_k: 1.0, relax_p_value: 1.0, relax_bh_q: 1.0, gc_cp3: 0.8 },
    ],
  };
  const store = new Map();
  const el = (id) => makeElement(id, store);
  el('walrus-data').textContent = JSON.stringify(fixture);
  const ctx = vm.createContext({
    document: { getElementById: el, createElement: () => ({ click() {} }) },
    Blob, URL: { createObjectURL: () => 'blob:mock' }, console,
  });
  vm.runInContext("const DATA = JSON.parse(document.getElementById('walrus-data').textContent);\nconst DATASET_LABEL = 'torture';\n" + spaScript, ctx, { timeout: 5000 });
  // Default sort: absrel_p_value ascending => C (0.0), B (0.05), Taxon, 1:A (null)
  const getOrder = () => [...el('branchTableBody').innerHTML.matchAll(/data-branch="([^"]+)"/g)].map(m => m[1]);
  assert.deepEqual(getOrder(), ['C', 'B', 'Taxon, 1:A']);
  // Toggle descending => B (0.05), C (0.0), Taxon, 1:A (null)
  vm.runInContext("branchSortAsc = false; renderBranchTable();", ctx, { timeout: 5000 });
  assert.deepEqual(getOrder(), ['B', 'C', 'Taxon, 1:A']);
});
