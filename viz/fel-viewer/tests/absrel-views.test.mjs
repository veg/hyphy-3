import { test } from 'node:test';
import assert from 'node:assert/strict';
import { installFakeDOM, FakeElement } from './fake-dom.mjs';
import { ViewerShell } from '../src/shell/viewer-shell.js';
import { ABSREL_CONFIG, AbsrelTreeHero, absrelColumns, absrelDiagnostics, absrelOmegaBar, absrelSiteProfileSVG } from '../src/methods/absrel.js';
import { AbsrelData } from '../src/data/absrel-data.js';

installFakeDOM();
FakeElement.prototype.append = function append(...els) { this.children.push(...els); };
FakeElement.prototype.insertAdjacentHTML = function insertAdjacentHTML() {};
FakeElement.prototype.getBoundingClientRect = () => ({ left: 0, top: 0, width: 800, height: 290 });
FakeElement.prototype.getContext = () => new Proxy({}, {
  get: (_target, key) => (key === 'measureText' ? () => ({ width: 24 }) : () => {}),
  set: () => true
});
globalThis.ResizeObserver = class { observe() {} disconnect() {} };

function modernDoc() {
  return {
    analysis: { id: 'absrel', settings: { p_threshold: 0.05 } },
    dataset: { taxa_count: 3, codon_sites: 3, taxa: ['A', 'B', 'C'] },
    phylogeny: {
      newick: '(A:0.15,B:0.05,C:0.05)END;',
      nodes: {
        A: { type: 'leaf', is_tested: true, is_positive: true, rate_classes: 2, baseline_omega: 1.5, full_es: 0.04, full_en: 0.11,
             branch_lengths: { baseline_mg94: 0.10, full_adaptive: 0.15 },
             rate_distribution: [{ omega: 0.1, proportion: 0.8 }, { omega: 20.0, proportion: 0.2 }],
             lrt: 11.4, uncorrected_p_value: 0.001, corrected_p_value: 0.003, sites_ebf_100: 1 },
        B: { type: 'leaf', is_tested: true, is_positive: false, rate_classes: 1, baseline_omega: 0.2,
             branch_lengths: { baseline_mg94: 0.05, full_adaptive: 0.05 },
             rate_distribution: [{ omega: 0.2, proportion: 1.0 }],
             lrt: 0.0, uncorrected_p_value: 0.5, corrected_p_value: 1.0, sites_ebf_100: 0 },
        C: { type: 'leaf', is_tested: false, is_positive: false, rate_classes: 1, baseline_omega: 0.3,
             branch_lengths: { baseline_mg94: 0.05, full_adaptive: 0.05 },
             rate_distribution: [{ omega: 0.3, proportion: 1.0 }] },
        END: { type: 'internal' }
      }
    },
    model_fits: {
      nucleotide_gtr: { log_likelihood: -120.0, aicc: 260.0, parameters_count: 8 },
      baseline_mg94: { log_likelihood: -100.0, aicc: 230.0, parameters_count: 10 },
      full_adaptive: { log_likelihood: -90.0, aicc: 215.0, parameters_count: 12 }
    },
    statistical_tests: { branch_level_summary: { threshold: 0.05, tested_branches_count: 2, positive_branches_count: 1, positive_branches: ['A'] } },
    branch_results: {
      columns: {},
      data: {
        branch: ['A', 'B'],
        rate_classes: [2, 1],
        baseline_omega: [1.5, 0.2],
        full_branch_length: [0.15, 0.05],
        lrt: [11.4, 0.0],
        uncorrected_p_value: [0.001, 0.5],
        corrected_p_value: [0.003, 1.0],
        sites_ebf_100: [1, 0],
        positive: [true, false]
      }
    },
    method_results: {
      unconstrained_site_log_likelihood: [-30.0, -28.0, -32.0],
      tested_site_log_likelihood: { A: [-30.1, -33.5, -32.0] },
      branch_site_ebf: { A: [0.5, 250.0, 1.2] }
    }
  };
}

test('ViewerShell mounts ABSREL_CONFIG and renders tree, table, drawer and diagnostics cleanly', () => {
  const host = new FakeElement();
  const shell = new ViewerShell(host);
  shell.load(modernDoc());
  assert.equal(shell.config.id, 'absrel');
  const loaded = host.events.filter(e => e.type === 'data-loaded');
  assert.equal(loaded.length, 1);
  assert.deepEqual(loaded[0].detail.stats, { totalBranches: 3, tested: 2, untested: 1, positive: 1, multiRate: 1 });

  shell.selectSite('A', 'sites');
  assert.equal(shell.drawer.currentKey, 'A');
  assert.equal(shell.drawer.currentTab, 'sites');

  // Verify threshold updates re-sync tree styling & KPIs without throwing
  shell.setThreshold(0.001);
  assert.equal(shell.data.getStats(shell.threshold).positive, 0);

  // Verify regime sort never expects a second view argument
  const cols = absrelColumns(shell.data);
  const regime = cols.find(c => c.id === 'regime');
  assert.ok(regime.sort(shell.data.getBranch('A')) < regime.sort(shell.data.getBranch('C')));

  // Verify pure SVG and diagnostics helpers produce expected markup
  const svg = absrelSiteProfileSVG([1, 250, 2], 'EBF', 100);
  assert.match(svg, /<svg/);
  assert.match(svg, /<circle/);
  assert.match(absrelOmegaBar(shell.data.getBranch('A').rate_distribution), /background:#EB5E28/);
  assert.match(absrelDiagnostics(shell.data), /Full Adaptive Model/);
});
