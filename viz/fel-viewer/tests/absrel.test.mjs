import { test } from 'node:test';
import assert from 'node:assert/strict';
import { existsSync, readFileSync } from 'node:fs';
import { AbsrelData } from '../src/data/absrel-data.js';
import { ABSREL_CONFIG } from '../src/methods/absrel.js';

const BGLOBIN_V3 = new URL('../../../benchmarks/data/bglobin.nex.ABSREL.json', import.meta.url);

function legacySample() {
  return {
    analysis: {
      info: 'aBSREL (Adaptive branch-site random effects likelihood) uses an adaptive random effects branch-site model framework.',
      version: '3.0'
    },
    input: {
      'number of sequences': 4,
      'number of sites': 3,
      'partition count': 1,
      trees: { '0': '((A:0.1,B:0.2)Node1:0.05,(C:0.15,D:0.15)Node2:0.05);' }
    },
    fits: {
      'Nucleotide GTR': { 'Log Likelihood': -200.5, 'AIC-c': 420.1, 'estimated parameters': 10 },
      'Baseline MG94xREV': { 'Log Likelihood': -180.0, 'AIC-c': 390.2, 'estimated parameters': 15 },
      'Full adaptive model': { 'Log Likelihood': -165.0, 'AIC-c': 370.4, 'estimated parameters': 19 }
    },
    'branch attributes': {
      '0': {
        A: {
          'Baseline MG94xREV': 0.12,
          'Baseline MG94xREV omega ratio': 0.4,
          'Global MG94xREV': 0.12,
          'Rate classes': 2,
          'Full adaptive model': 0.18,
          'Full adaptive model (synonymous subs/site)': 0.04,
          'Full adaptive model (non-synonymous subs/site)': 0.14,
          'Rate Distributions': [[0.1, 0.8], [15.0, 0.2]],
          LRT: 12.5,
          'Uncorrected P-value': 0.0005,
          'Corrected P-value': 0.002,
          'Sites @ EBF>=100': 1,
          posterior: [
            [0.95, 0.02, 0.90],
            [0.05, 0.98, 0.10]
          ]
        },
        B: {
          'Baseline MG94xREV': 0.2,
          'Baseline MG94xREV omega ratio': 0.2,
          'Global MG94xREV': 0.2,
          'Rate classes': 1,
          'Full adaptive model': 0.2,
          'Full adaptive model (synonymous subs/site)': 0.1,
          'Full adaptive model (non-synonymous subs/site)': 0.1,
          'Rate Distributions': [[0.2, 1.0]]
        }
      }
    },
    tested: { '0': { A: 'test', B: 'background' } },
    'test results': { 'P-value threshold': 0.05, tested: 1, 'positive test results': 1 },
    'Site Log Likelihood': {
      unconstrained: [[-50.0, -52.0, -63.0]],
      tested: { A: [[-50.5, -59.0, -63.0]] }
    },
    runtime: '3.0.0'
  };
}

test('AbsrelData parses legacy 2.5.58+ output including Site Log Likelihood, EBF posteriors and untested branches', () => {
  const data = new AbsrelData(legacySample());
  assert.equal(data.format, 'hyphy3-legacy');
  assert.equal(data.formatLabel, 'hyphy3 --legacy-json');
  assert.equal(data.numTaxa, 4);
  assert.equal(data.numSites, 3);
  assert.equal(data.allBranches.length, 2);
  assert.equal(data.branches.length, 1);
  assert.equal(data.capabilities.ebfCount, true);
  assert.equal(data.capabilities.siteProfiles, true);
  assert.equal(data.capabilities.esEn, true);
  assert.equal(data.capabilities.hasUntested, true);

  const a = data.getBranch('A');
  assert.ok(a);
  assert.equal(a.is_tested, true);
  assert.equal(a.rate_classes, 2);
  assert.equal(a.max_omega, 15.0);
  assert.equal(a.sites_ebf_100, 1);
  assert.equal(a.site_ebf.length, 3);
  assert.ok(a.site_ebf[1] >= 100);
  assert.equal(a.site_er.length, 3);
  assert.ok(Math.abs(a.site_er[1] - Math.exp(7.0)) < 1e-6);

  const b = data.getBranch('B');
  assert.equal(b.is_tested, false);
  const stats = data.getStats(0.05);
  assert.deepEqual(stats, { totalBranches: 2, tested: 1, untested: 1, positive: 1, multiRate: 1 });
});

test('AbsrelData parses Modern v3 benchmark output cleanly', { skip: !existsSync(BGLOBIN_V3) && 'missing bglobin v3 fixture' }, () => {
  const raw = JSON.parse(readFileSync(BGLOBIN_V3, 'utf8'));
  const data = new AbsrelData(raw);
  assert.equal(data.format, 'v3');
  assert.equal(data.formatLabel, 'hyphy3 v3');
  assert.equal(data.numTaxa, 17);
  assert.equal(data.numSites, 144);
  assert.equal(data.branches.length, 31);
  const stats = data.getStats(0.05);
  assert.equal(stats.tested, 31);
  assert.equal(stats.positive, 4);
  assert.ok(ABSREL_CONFIG.diagnostics(data).includes('aBSREL'));
});
