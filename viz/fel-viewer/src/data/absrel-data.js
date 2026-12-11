// aBSREL results parser: normalizes hyphy3 v3 JSON (branch_results, phylogeny, model_fits,
// method_results) and HyPhy 2.5 / hyphy3 --legacy-json output into one branch-level model.

import { detectMethod, FORMAT_LABELS } from '../core/detect-method.js';
import { parseNewick } from '../core/newick.js';

function absrelNumber(x) {
  return typeof x === 'number' && Number.isFinite(x) ? x : null;
}

function absrelNormalizeDistV3(arr, fallbackOmega) {
  if (Array.isArray(arr) && arr.length) {
    return arr
      .map(c => ({
        omega: absrelNumber(c?.omega) ?? 0,
        proportion: absrelNumber(c?.proportion ?? c?.weight) ?? 0
      }))
      .sort((a, b) => a.omega - b.omega);
  }
  const w = absrelNumber(fallbackOmega);
  return w != null ? [{ omega: w, proportion: 1 }] : [];
}

function absrelNormalizeDistLegacy(arr, fallbackOmega) {
  if (Array.isArray(arr) && arr.length) {
    return arr
      .map(c => ({
        omega: Array.isArray(c) ? (absrelNumber(c[0]) ?? 0) : (absrelNumber(c?.omega) ?? 0),
        proportion: Array.isArray(c) ? (absrelNumber(c[1]) ?? 0) : (absrelNumber(c?.proportion) ?? 0)
      }))
      .sort((a, b) => a.omega - b.omega);
  }
  const w = absrelNumber(fallbackOmega);
  return w != null ? [{ omega: w, proportion: 1 }] : [];
}

function absrelBranchSummary(dist, fallbackOmega) {
  if (!dist.length) {
    const w = absrelNumber(fallbackOmega);
    return {
      maxOmega: w ?? 0,
      meanOmega: w ?? 0,
      posProp: w != null && w > 1 ? 1 : 0,
      maxOmegaProp: 1
    };
  }
  let maxOmega = dist[0].omega;
  let maxOmegaProp = dist[0].proportion;
  let meanOmega = 0;
  let posProp = 0;
  for (const c of dist) {
    meanOmega += c.omega * c.proportion;
    if (c.omega > 1) posProp += c.proportion;
    if (c.omega >= maxOmega) {
      maxOmega = c.omega;
      maxOmegaProp = c.proportion;
    }
  }
  return { maxOmega, meanOmega, posProp, maxOmegaProp };
}

function absrelEbfFromPosteriors(postMatrix, rateDist) {
  if (!Array.isArray(postMatrix) || postMatrix.length < 2 || !rateDist.length) return null;
  const kLast = postMatrix.length - 1;
  const pLast = postMatrix[kLast];
  if (!Array.isArray(pLast) || !pLast.length) return null;
  const prior = rateDist[rateDist.length - 1]?.proportion;
  if (!(prior > 0 && prior < 1)) return null;
  const priorOdds = prior / (1 - prior);
  return pLast.map(p => {
    const pv = absrelNumber(p);
    if (pv == null || pv <= 0) return 0;
    if (pv >= 1) return 1e6;
    return (pv / (1 - pv)) / priorOdds;
  });
}

function absrelErArray(uncArr, testedArr) {
  if (!Array.isArray(uncArr) || !Array.isArray(testedArr) || !uncArr.length || uncArr.length !== testedArr.length) {
    return null;
  }
  return uncArr.map((u, i) => {
    const ua = absrelNumber(u);
    const ta = absrelNumber(testedArr[i]);
    if (ua == null || ta == null) return 1;
    const diff = Math.min(50, Math.max(-50, ua - ta));
    return Math.exp(diff);
  });
}

function absrelTreeMetaMap(newick) {
  const root = parseNewick(newick || '');
  const types = new Map();
  const walk = (node) => {
    if (!node) return;
    if (node.name) types.set(node.name, node.children.length ? 'internal' : 'leaf');
    for (const child of node.children) walk(child);
  };
  walk(root);
  return types;
}

function absrelFitSummary(obj, legacy = false) {
  if (!obj || typeof obj !== 'object') return null;
  const logL = absrelNumber(legacy ? obj['Log Likelihood'] : obj.log_likelihood);
  const aicc = absrelNumber(legacy ? obj['AIC-c'] : obj.aicc);
  const parameters = absrelNumber(legacy ? obj['estimated parameters'] : obj.parameters_count);
  if (logL == null && aicc == null && parameters == null) return null;
  return { logL, aicc, parameters };
}

export class AbsrelData {
  constructor(json) {
    this.raw = json || {};
    this.format = detectMethod(this.raw).format;
    this.formatLabel = FORMAT_LABELS[this.format] || null;
    this.legacy = this.format !== 'v3';
    this.numSites = 0;
    this.numTaxa = 0;
    this.runThreshold = 0.05;
    this.treeNewick = '';
    this.nodeMeta = {};
    this.fits = { gtr: null, baseline: null, full: null };
    this.allBranches = [];
    this.branches = [];
    this.branchMap = new Map();

    if (this.legacy) {
      this.parseLegacy(this.raw);
    } else {
      this.parseModern(this.raw);
    }

    let hasEbf = false;
    let hasProfiles = false;
    let hasEsEn = false;
    let hasUntested = false;
    for (const r of this.allBranches) {
      if (r.sites_ebf_100 != null) hasEbf = true;
      if ((r.site_ebf && r.site_ebf.length) || (r.site_er && r.site_er.length)) hasProfiles = true;
      if (r.full_es != null && r.full_en != null) hasEsEn = true;
      if (!r.is_tested) hasUntested = true;
      this.branchMap.set(r.branch, r);
      this.nodeMeta[r.branch] = Object.assign({}, r, {
        branch_lengths: {
          full_adaptive: r.full_branch_length ?? r.baseline_branch_length ?? 0,
          baseline_mg94: r.baseline_branch_length ?? r.full_branch_length ?? 0
        }
      });
    }
    this.branches = this.allBranches.filter(r => r.is_tested);
    this.capabilities = {
      ebfCount: hasEbf,
      siteProfiles: hasProfiles,
      esEn: hasEsEn,
      hasUntested
    };
  }

  parseModern(json) {
    this.numSites = absrelNumber(json.dataset?.codon_sites) ?? 0;
    this.numTaxa = absrelNumber(json.dataset?.taxa_count) ?? 0;
    this.runThreshold = absrelNumber(json.statistical_tests?.branch_level_summary?.threshold ?? json.analysis?.settings?.p_threshold) ?? 0.05;
    this.treeNewick = String(json.phylogeny?.newick || '');

    this.fits.gtr = absrelFitSummary(json.model_fits?.nucleotide_gtr, false);
    this.fits.baseline = absrelFitSummary(json.model_fits?.baseline_mg94, false);
    this.fits.full = absrelFitSummary(json.model_fits?.full_adaptive, false);

    const nodes = json.phylogeny?.nodes || {};
    const tableData = json.branch_results?.data || {};
    const tableIds = Object.keys(tableData);
    const tableByBranch = new Map();
    if (Array.isArray(tableData.branch)) {
      tableData.branch.forEach((bname, i) => {
        const rec = {};
        for (const col of tableIds) rec[col] = tableData[col]?.[i];
        tableByBranch.set(bname, rec);
      });
    }

    const mr = json.method_results || {};
    const uncSll = Array.isArray(mr.unconstrained_site_log_likelihood) ? mr.unconstrained_site_log_likelihood : null;
    const testedSll = mr.tested_site_log_likelihood || {};
    const ebfMap = mr.branch_site_ebf || {};
    const newickTypes = absrelTreeMetaMap(this.treeNewick);

    const seen = new Set();
    const pushBranch = (name) => {
      if (!name || seen.has(name) || name === 'END' || name === 'root') return;
      seen.add(name);
      const n = nodes[name] || {};
      const row = tableByBranch.get(name) || {};
      const isTested = row.branch != null ? true : (n.is_tested !== false);
      const bl = n.branch_lengths || {};
      const baseOmega = absrelNumber(row.baseline_omega ?? n.baseline_omega);
      const dist = absrelNormalizeDistV3(n.rate_distribution, baseOmega);
      const summary = absrelBranchSummary(dist, baseOmega);
      const siteEbf = Array.isArray(ebfMap[name]) ? ebfMap[name].map(v => absrelNumber(v) ?? 0) : null;
      const siteEr = absrelErArray(uncSll, testedSll[name]);
      const ebfCount = absrelNumber(row.sites_ebf_100 ?? n.sites_ebf_100)
        ?? (siteEbf ? siteEbf.filter(v => v >= 100).length : null);

      this.allBranches.push({
        branch: name,
        type: n.type || newickTypes.get(name) || 'leaf',
        is_tested: Boolean(isTested),
        rate_classes: absrelNumber(row.rate_classes ?? n.rate_classes) ?? Math.max(1, dist.length),
        rate_distribution: dist,
        max_omega: summary.maxOmega,
        max_omega_proportion: summary.maxOmegaProp,
        positive_proportion: summary.posProp,
        mean_omega: summary.meanOmega,
        baseline_omega: baseOmega,
        baseline_branch_length: absrelNumber(bl.baseline_mg94 ?? bl.codon_mg94),
        full_branch_length: absrelNumber(row.full_branch_length ?? bl.full_adaptive ?? bl.baseline_mg94),
        full_es: absrelNumber(n.full_es),
        full_en: absrelNumber(n.full_en),
        lrt: isTested ? absrelNumber(row.lrt ?? n.lrt) : null,
        uncorrected_p_value: isTested ? absrelNumber(row.uncorrected_p_value ?? n.uncorrected_p_value) : null,
        corrected_p_value: isTested ? absrelNumber(row.corrected_p_value ?? n.corrected_p_value) : null,
        sites_ebf_100: isTested ? ebfCount : null,
        site_ebf: siteEbf,
        site_er: siteEr
      });
    };

    for (const name of (tableData.branch || [])) pushBranch(name);
    for (const [name, meta] of Object.entries(nodes)) {
      if (meta?.branch_lengths || meta?.rate_distribution || 'is_tested' in (meta || {})) {
        pushBranch(name);
      }
    }
  }

  parseLegacy(json) {
    this.numSites = absrelNumber(json.input?.['number of sites']) ?? 0;
    this.numTaxa = absrelNumber(json.input?.['number of sequences']) ?? 0;
    this.runThreshold = absrelNumber(json['test results']?.['P-value threshold']) ?? 0.05;
    this.treeNewick = String(json.input?.trees?.[0] ?? json.input?.trees?.['0'] ?? '');

    const fits = json.fits || {};
    this.fits.gtr = absrelFitSummary(fits['Nucleotide GTR'], true);
    this.fits.baseline = absrelFitSummary(fits['Baseline MG94xREV'], true);
    this.fits.full = absrelFitSummary(fits['Full adaptive model'], true);

    const attrs = json['branch attributes']?.[0] ?? json['branch attributes']?.['0'] ?? {};
    const testedMap = json.tested?.[0] ?? json.tested?.['0'] ?? {};
    const sll = json['Site Log Likelihood'] || {};
    const uncSll = sll.unconstrained?.[0] ?? sll.unconstrained?.['0'] ?? null;
    const testedSllMap = sll.tested || {};
    const newickTypes = absrelTreeMetaMap(this.treeNewick);

    for (const [name, entry] of Object.entries(attrs)) {
      if (!entry || typeof entry !== 'object') continue;
      const isTested = testedMap[name] ? testedMap[name] === 'test' : (entry.LRT != null);
      const baseOmega = absrelNumber(entry['Baseline MG94xREV omega ratio']);
      const dist = absrelNormalizeDistLegacy(entry['Rate Distributions'], baseOmega);
      const summary = absrelBranchSummary(dist, baseOmega);
      const siteEbf = absrelEbfFromPosteriors(entry.posterior, dist);
      const branchTestedSll = testedSllMap[name]?.[0] ?? testedSllMap[name]?.['0'] ?? null;
      const siteEr = absrelErArray(uncSll, branchTestedSll);
      const ebfCount = absrelNumber(entry['Sites @ EBF>=100'])
        ?? (siteEbf ? siteEbf.filter(v => v >= 100).length : null);

      this.allBranches.push({
        branch: name,
        type: newickTypes.get(name) || 'leaf',
        is_tested: Boolean(isTested),
        rate_classes: absrelNumber(entry['Rate classes']) ?? Math.max(1, dist.length),
        rate_distribution: dist,
        max_omega: summary.maxOmega,
        max_omega_proportion: summary.maxOmegaProp,
        positive_proportion: summary.posProp,
        mean_omega: summary.meanOmega,
        baseline_omega: baseOmega,
        baseline_branch_length: absrelNumber(entry['Baseline MG94xREV'] ?? entry['Global MG94xREV']),
        full_branch_length: absrelNumber(entry['Full adaptive model'] ?? entry['Baseline MG94xREV']),
        full_es: absrelNumber(entry['Full adaptive model (synonymous subs/site)']),
        full_en: absrelNumber(entry['Full adaptive model (non-synonymous subs/site)']),
        lrt: isTested ? absrelNumber(entry.LRT) : null,
        uncorrected_p_value: isTested ? absrelNumber(entry['Uncorrected P-value']) : null,
        corrected_p_value: isTested ? absrelNumber(entry['Corrected P-value']) : null,
        sites_ebf_100: isTested ? ebfCount : null,
        site_ebf: siteEbf,
        site_er: siteEr
      });
    }
  }

  getBranch(name) {
    return this.branchMap.get(name) || null;
  }

  getStats(threshold = this.runThreshold) {
    let tested = 0;
    let untested = 0;
    let positive = 0;
    let multiRate = 0;
    for (const r of this.allBranches) {
      if (r.rate_classes >= 2) multiRate++;
      if (r.is_tested) {
        tested++;
        if (r.corrected_p_value != null && r.corrected_p_value <= threshold) positive++;
      } else {
        untested++;
      }
    }
    return {
      totalBranches: this.allBranches.length,
      tested,
      untested,
      positive,
      multiRate
    };
  }
}
