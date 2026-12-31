// Track 2: replay genuine results from the distributed WASM engine.
// No fixtures with fabricated test statistics; the DOM harness captures HTML
// and downloads, not layout, accessibility, or native-engine performance.
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import path from 'node:path';
import { createRequire } from 'node:module';
import { fileURLToPath } from 'node:url';
import vm from 'node:vm';
import { before, test } from 'node:test';

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
const require = createRequire(import.meta.url);
const label = 'bglobin.nex';
const source = readFileSync(path.join(root, 'benchmarks/data', label), 'utf8');
const create = require(path.join(root, 'web/hyphy3_walrus.js'));

let wasm, data, resultHtml, qDiv, qPur, raw;
let runtime;
const finite = x => typeof x === 'number' && Number.isFinite(x);

// Direct rank-tail definition of BH rather than the engine's reverse scan.
function bh(values) {
  for (const p of values) assert.ok(finite(p) && p >= 0 && p <= 1);
  const ordered = values.slice().sort((a, b) => a - b);
  return values.map(p => {
    const first = ordered.indexOf(p);
    return Math.min(1, ...ordered.slice(first).map((v, j) => v * values.length / (first + j + 1)));
  });
}

function render(json) {
  const html = wasm.ccall('walrus_render_html_from_json', 'string',
    ['string', 'string'], [JSON.stringify(json), label]);
  const error = wasm.ccall('walrus_get_last_error', 'string', [], []);
  assert.ok(html && !error, error || 'missing HTML');
  return html;
}

function makeHarness(html) {
  const match = html.match(/<script id="walrus-data" type="application\/json">([\s\S]*?)<\/script>\s*<script>([\s\S]*?)<\/script>/);
  assert.ok(match, 'expected embedded JSON and executable report script');
  const elements = new Map();
  const element = id => {
    if (!elements.has(id)) elements.set(id, {
      innerHTML: '', textContent: '', value: '', style: {},
      classList: { add() {}, remove() {} }
    });
    return elements.get(id);
  };
  element('walrus-data').textContent = match[1];
  let download, clicked;
  const context = vm.createContext({
    document: {
      getElementById: element,
      createElement: () => ({ click() { clicked = this.download; } }),
    },
    Blob,
    URL: { createObjectURL(blob) { download = blob; return 'blob:test'; } },
    console,
  });
  // Execute the complete actual script, including its initialization and table
  // rendering. There's no replacement implementation of the filter.
  vm.runInContext(match[2], context, { timeout: 10000 });
  const call = expr => vm.runInContext(expr, context, { timeout: 10000 });
  return {
    element, call,
    tableIds() {
      return Array.from(element('siteAtlasTableBody').innerHTML.matchAll(
        /onclick="openSiteDrawer\((\d+)\)"/g), m => Number(m[1]));
    },
    async csv() {
      download = clicked = undefined;
      call('exportSiteCSV()');
      assert.ok(clicked.endsWith('.walrus_sites.csv'));
      assert.ok(download instanceof Blob);
      return download.text();
    },
  };
}

function expectedFamily(site, i, threshold) {
  if (site.artifact_eliminated) return 'none';
  if (qDiv[i] <= threshold) return 'diversifying';
  if (site.alpha > site.beta_pervasive && qPur[i] <= threshold) return 'purifying';
  return 'none';
}

function expectedIds(family, threshold) {
  return data.site_atlas.filter((site, i) => {
    const actual = expectedFamily(site, i, threshold);
    return family === 'all' ? actual !== 'none' : actual === family;
  }).map(s => s.site);
}

before(async () => {
  globalThis.window = {};
  require(path.join(root, 'web/samples.js'));
  const sample = globalThis.window.WALRUS_SAMPLES[label];
  delete globalThis.window;
  assert.equal(sample.content, source, 'browser and benchmark input must match');
  wasm = await create({ wasmBinary: readFileSync(path.join(root, 'web/hyphy3_walrus.wasm')) });
  const start = Date.now();
  // Optional explicit replay for reviewers with an already completed run.
  // CI does not set this variable: it runs the actual shipped analysis.
  if (process.env.WALRUS_TRACK2_JSON) {
    raw = readFileSync(process.env.WALRUS_TRACK2_JSON, 'utf8');
    resultHtml = render(JSON.parse(raw));
  } else {
    resultHtml = wasm.ccall('walrus_ping_run', 'string',
      ['string', 'string', 'string', 'number'], [sample.content, sample.id, sample.code, 0]);
    const error = wasm.ccall('walrus_get_last_error', 'string', [], []);
    assert.ok(resultHtml && !error, error || 'missing report');
    raw = wasm.ccall('walrus_get_last_json', 'string', [], []);
  }
  runtime = (Date.now() - start) / 1000;
  data = JSON.parse(raw);
  const active = data.compositional_audit.directional_drift_active ? 'dfel_p_value' : 'fel_p_value';
  const purifyingP = data.site_atlas.map(s =>
    !s.artifact_eliminated && s.alpha > s.beta_pervasive ? s[active] : 1);
  const divP = data.site_atlas.map(s => s.simes_omnibus_div_p);
  qDiv = bh(divP);
  qPur = bh(purifyingP);
  assert.equal(data.site_atlas.length, 144);
  assert.equal(data.alignment_and_network.num_taxa, 17);
  for (const [i, s] of data.site_atlas.entries()) {
    assert.equal(s.site, i + 1);
    assert.ok(Math.abs(s.purifying_p_value - purifyingP[i]) <= 1e-10, `purifying p at ${s.site}`);
    assert.ok(Math.abs(s.purifying_bh_q - qPur[i]) <= 1e-9, `purifying BH at ${s.site}`);
    assert.ok(Math.abs(s.simes_omnibus_div_q - qDiv[i]) <= 1e-9, `diversifying BH at ${s.site}`);
  }
});

test('independent BH reconstruction agrees with every site family and all three counters', () => {
  const threshold = data.analysis.fdr_threshold;
  const counts = data.summary_counts;
  assert.equal(threshold, 0.10);
  for (const [i, s] of data.site_atlas.entries()) {
    const family = expectedFamily(s, i, threshold);
    assert.equal(s.fdr_family, family, `family at ${s.site}`);
    assert.equal(s.fdr_significant, family !== 'none', `flag at ${s.site}`);
  }
  assert.equal(counts.sites_simes_fdr_significant, expectedIds('all', threshold).length);
  assert.equal(counts.sites_simes_diversifying, expectedIds('diversifying', threshold).length);
  assert.equal(counts.sites_simes_purifying, expectedIds('purifying', threshold).length);
  assert.equal(data.gene_wide_selection.has_positive_selection, true);
  assert.ok(data.gene_wide_selection.p_value < 1e-6);
  console.log(JSON.stringify({ replay: !!process.env.WALRUS_TRACK2_JSON, wallSeconds: runtime, fitSeconds: data.analysis.runtime_seconds, threshold, counts: {
    all: counts.sites_simes_fdr_significant,
    diversifying: counts.sites_simes_diversifying,
    purifying: counts.sites_simes_purifying,
  }, lrt: data.gene_wide_selection.lrt,
  p: data.gene_wide_selection.p_value }));
});

test('actual standalone table, pills and downloadable CSV select the exact codon IDs', async () => {
  const ui = makeHarness(resultHtml);
  const embedded = JSON.parse(ui.element('walrus-data').textContent);
  assert.deepEqual(embedded.site_atlas, data.site_atlas);
  const threshold = data.analysis.fdr_threshold;
  const labels = [
    ['SIMES_FDR', 'all', 'FDR'],
    ['SIMES_FDR_DIV', 'diversifying', 'Diversifying FDR'],
    ['SIMES_FDR_PUR', 'purifying', 'Purifying FDR'],
  ];
  for (const [filter, family, title] of labels) {
    ui.call(`setSiteFilter('${filter}')`);
    const expected = expectedIds(family, threshold);
    const pills = ui.element('siteFilterPills').innerHTML;
    assert.ok(pills.includes(`${title} q ≤ 0.10 (${expected.length})`));
    assert.deepEqual(ui.tableIds(), expected);
    const csv = await ui.csv();
    const [header, ...rows] = csv.trimEnd().split('\n');
    for (const col of ['purifying_p_value', 'purifying_bh_q', 'fdr_significant', 'fdr_family']) {
      assert.ok(header.split(',').includes(col));
    }
    assert.deepEqual(rows.map(row => Number(row.split(',')[0])), expected);
  }
});

test('metadata-only sensitivity at 0.01, 0.05 and 0.20 uses real fitted q values', () => {
  // This changes the display threshold only, not the fitted likelihood or
  // serialized analysis verdict. Do not compare original summary counters or
  // export the unchanged fdr_significant/fdr_family flags at these thresholds.
  for (const threshold of [0.01, 0.05, 0.20]) {
    const replay = structuredClone(data);
    replay.analysis.fdr_threshold = threshold;
    const ui = makeHarness(render(replay));
    for (const [filter, family] of [
      ['SIMES_FDR', 'all'], ['SIMES_FDR_DIV', 'diversifying'], ['SIMES_FDR_PUR', 'purifying'],
    ]) {
      ui.call(`setSiteFilter('${filter}')`);
      assert.deepEqual(ui.tableIds(), expectedIds(family, threshold));
    }
  }
});

test('filter state, ascending/descending sorting and codon drawer stay consistent', () => {
  const ui = makeHarness(resultHtml);
  const threshold = data.analysis.fdr_threshold;
  const expected = expectedIds('purifying', threshold);
  assert.ok(expected.length > 1);
  ui.call("setSiteFilter('SIMES_FDR_PUR')");
  ui.call("sortSites('site')");
  assert.deepEqual(ui.tableIds(), expected.slice().reverse());
  ui.call("sortSites('site')");
  assert.deepEqual(ui.tableIds(), expected);
  const first = expected[0];
  ui.call(`openSiteDrawer(${first})`);
  assert.ok(ui.element('drawerTitle').innerHTML.includes(`Codon ${first}`));
  assert.ok(ui.element('drawerContent').innerHTML.includes('Purifying p (BH q)'));
  assert.ok(ui.element('drawerContent').innerHTML.includes('purifying'));
});

test('renderer-only missingness and artifact controls reject a previously significant real site', () => {
  const threshold = data.analysis.fdr_threshold;
  const significant = expectedIds('all', threshold);
  assert.ok(significant.length > 0);
  const site = significant[0];

  const missing = structuredClone(data);
  const row = missing.site_atlas.find(s => s.site === site);
  // Transport-level corruption creates missing fields, not new biological
  // measurements. The original fitted values and summary remain untouched.
  row.simes_omnibus_div_q = null;
  row.purifying_bh_q = null;
  row.simes_omnibus_q = null;
  const ui = makeHarness(render(missing));
  ui.call("setSiteFilter('SIMES_FDR')");
  assert.deepEqual(ui.tableIds(), significant.filter(id => id !== site));
  ui.call("setSiteFilter('ALL')");
  ui.call("sortSites('simes_omnibus_q')");
  const missingIds = missing.site_atlas.filter(s => !finite(s.simes_omnibus_q)).map(s => s.site).sort((a,b) => a-b);
  for (let i = 0; i < 2; i++) {
    const tail = ui.tableIds().slice(-missingIds.length).sort((a,b) => a-b);
    assert.deepEqual(tail, missingIds);
    ui.call("sortSites('simes_omnibus_q')");
  }

  const suppressed = structuredClone(data);
  suppressed.site_atlas.find(s => s.site === site).artifact_eliminated = true;
  const artifactUI = makeHarness(render(suppressed));
  artifactUI.call("setSiteFilter('SIMES_FDR')");
  assert.deepEqual(artifactUI.tableIds(), significant.filter(id => id !== site));
});

test('branch raw screen, Holm and BH adjustments are distinct; branch table reflects raw screen', () => {
  const branches = data.branch_profiles;
  const values = branches.map(b => b.absrel_p_value);
  const adjustedBh = bh(values);
  const ordered = values.slice().sort((a,b) => a-b);
  for (const [i, b] of branches.entries()) {
    const last = ordered.lastIndexOf(b.absrel_p_value);
    const holm = Math.min(1, Math.max(...ordered.slice(0, last + 1)
      .map((p, rank) => p * (ordered.length - rank))));
    assert.ok(Math.abs(holm - b.absrel_holm_p) < 1e-9, b.branch_name);
    assert.ok(Math.abs(adjustedBh[i] - b.absrel_bh_q) < 1e-9, b.branch_name);
  }
  const raw = branches.filter(b => b.absrel_p_value <= 0.05);
  const holm = branches.filter(b => b.absrel_holm_p <= 0.05);
  const bhCalls = branches.filter(b => b.absrel_bh_q <= 0.05);
  const ui = makeHarness(resultHtml);
  ui.element('branchFilter').value = 'ABSREL_SIG';
  ui.call('renderBranchTable()');
  const rows = Array.from(ui.element('branchTableBody').innerHTML.matchAll(/data-branch="([^"]+)"/g), m => m[1]);
  assert.deepEqual(rows.sort(), raw.map(b => b.branch_name).sort());
  assert.equal(raw.length, data.summary_counts.branches_episodic_diversifying);
  console.log(JSON.stringify({ rawBranches: raw.length, holmBranches: holm.length, bhBranches: bhCalls.length }));
});

test('source report distinguishes actual audit-only candidates from accepted SPR routing', () => {
  // Compile no new statistical engine: execute the current C++ raw-template
  // JavaScript on the genuine fit. This also guards a source change before
  // the maintainer regenerates web/hyphy3_walrus.wasm.
  const header = readFileSync(path.join(root, 'include/hyphy/analyses/characterize.hpp'), 'utf8');
  const start = header.indexOf('// Global UI state');
  const end = header.indexOf('</script>', start);
  assert.ok(start >= 0 && end > start);
  const script = "const DATA = JSON.parse(document.getElementById('walrus-data').textContent);\n" +
    "const DATASET_LABEL = 'bglobin.nex';\n" + header.slice(start, end);
  const patchedHtml = resultHtml.replace(
    /(<script id="walrus-data" type="application\/json">[\s\S]*?<\/script>\s*<script>)[\s\S]*?(<\/script>)/,
    (_, first, last) => first + script + last);
  assert.ok(patchedHtml.includes(script), 'source script must be used');
  const bridges = data.recombination_bridges;
  const routed = bridges.filter(b => b.routed_to_spr_tree === true).length;
  assert.ok(bridges.length > 0, 'empirical fixture must exercise candidate display');
  assert.equal(routed, 0, 'empirical β-globin fixture has no SPR route');

  const ui = makeHarness(patchedHtml);
  assert.ok(ui.element('stageRibbon').innerHTML.includes(`${bridges.length} Candidate(s) / ${routed} Routed`));
  assert.ok(ui.element('deltaBanner').innerHTML.includes(`(${routed} SPR-routed)`));
  const narrative = ui.element('narrativeContainer').innerHTML;
  assert.ok(narrative.includes(`<b>${routed} SPR-routed</b>`));
  assert.ok(narrative.includes(`<b>${bridges.length - routed} audit-only</b>`));
  assert.ok(narrative.includes('No candidate was routed to a local SPR tree.'));
  assert.equal(ui.element('bridgeCountPill').textContent, `${bridges.length} Candidate(s) / ${routed} Routed`);
  assert.equal((ui.element('bridgesContainer').innerHTML.match(/>Audit Only</g) || []).length, bridges.length);
});
