# HyPhy 3 Technical Specification: Site-Prior Mutation–Selection Integration (`ESM-MutSel`, `ESM-ω`, `ESM-BUSTED-E`, `ESM-FEL`, `ESM-MEME`, `ESM-RELAX`, `ESM-Contrast-FEL`)

> **Target Repository**: `/Users/sergei/Development/hyphy-3` (`veg/hyphy-3`)  
> **Target Audience**: AI Coding Agents & HyPhy 3 Core Architects  
> **Status**: Specification Adjudicated — Active C++20 Implementation  
> **Mandate**: Zero Synthetic Mockery (`AGENT.md` §1), Strict Analytical Inside–Outside Fréchet Gradients, Header-Only Selection Core (`hyphy3_core`), Eigen3 + OpenMP + WASM-Safe

---

## 1. Executive Summary, Scope & Site Non-Independence Boundary

### 1.1 Scientific Motivation

Classical codon selection models (`MG94`, `FEL`, `MEME`, `BUSTED`) test positive selection against a **protein-blind flat neutral baseline** ($\omega \le 1$, uniform amino-acid fitness within each nucleotide-composition equilibrium). In biological reality, purifying selection removes ~70–95% of nonsynonymous mutations across folded proteins. When a few exposed or host–virus interface codons evolve under diversifying selection while the surrounding site-specific fold tolerance rejects most alternatives, standard $\omega = dN/dS \le 1$ tests become severely underpowered, while naive global $\omega$ averages are pulled below `1.0`.

Prototyped in `/Users/sergei/Projects/full-sequence` (`src/tree_esm.rs`, `scripts/run_tree_esm_tier1.py`, verified across 10 multi-species mammalian alignments `22–72` taxa + 20 exact whole-tree parametric null replicates), replacing the flat purifying baseline with a frozen protein language model (`ESM2-650M`) log-probability prior $\bar{h}_r(a) = \log P_{\mathrm{ESM}}(a \mid \bar{S}_{-r})$ under a detailed-balance Mutation–Selection generator delivers dramatic sensitivity gains with controlled calibration:

| Metric (Verified 10-Gene Mammalian Benchmark) | Tree `MG94` | Tree `ESM-ω` ($\beta_0=1.0$) | Tree `ESM-BUSTED` |
|---|---:|---:|---:|
| Zero-parameter $H_0$ log-likelihood gain vs `MG94` (HK / AR mean) | `0.0` | **`+522.0` / `+966.0` nats** | — |
| Housekeeping False Positives (`N = 5` genes, $p < 0.05$) | `0 / 5` | `0 / 5` (`mean LRT = 0.00`) | `0 / 5` (`mean LRT = 0.14`) |
| Viral Arms-Race Detection (`N = 5` genes: `BST2`, `APOBEC3H`, `APOBEC3G`, `ISG15`, `TRIM5`) | `0 / 5` (`AUC = 0.600`) | **`5 / 5`** (`AUC = 1.000`, `mean LRT = 211.48`) | **`4 / 5`** (`AUC = 1.000`, `mean LRT = 35.99`) |
| 20-Replicate Whole-Tree Parametric Null FPR ($p < 0.05$) | `0.0%` | `0.0%` (`max = 2.65`) | `0.0%` (`max = 0.63`) |
| Site-Level `FEL@0.05` Per-Site Null FPR (`6,170` simulated codons) | `0.88%` | — | `ESM-FEL`: `2.32%` |

Folding Tier 1 and Tier 2 into `hyphy-3` (extending its existing `ExpCM`, `LikelihoodEngine`, `FEL`, `MEME`, `BUSTED`, `RELAX`, `Contrast-FEL`, and `CharacterizeEngine` stack) eliminates duplication and inherits alignment curation, SQUINT `.hnex`/`.hdb` homology weighting, recombination partitioning, synonymous rate variation (SRV), multi-hit (`2H`) error quarantine, $\text{GC}_3$ compositional drift correction, and `.WALRUS.html` reporting.

### 1.2 Architectural Boundary (What Goes Into `hyphy-3` vs. Outside)

| Tier / Component | Mathematical Coupling | Belongs In | Justification |
|---|---|---|---|
| **Tier 1: Site-Prior Baseline** (`ESM-ω`, `ESM-BUSTED-E`, `ESM-FEL`, `ESM-MEME`) | **Static contextual coupling** ($\bar{h}_r$ depends on full fold $\bar{S}_{-r}$); **dynamically site-independent** along tree ($\prod_r P_r(D_r \mid T, \bar{h}_r)$) | **`hyphy-3` (C++20 / WASM)** | Exact $O(N_{\text{sense}}^3)$ eigendecomposition + $O(N_{\text{taxa}} \cdot N_{\text{sense}}^2)$ pruning; inherits WALRUS Stages 0–5, SRV, error-sink, SQUINT `.hnex`/`.hdb` weights, and Ohmic `WheatstoneBridge` networks. |
| **Tier 2: Clade-Shifted Contexts & Regimes** (`ESM-RELAX`, `ESM-Contrast-FEL`, `clade_overrides`) | Piecewise-static along tree clades (captures macro-evolutionary intensity shifts and landscape flattening) | **`hyphy-3` Stage 5** | Uses existing `CharacterizeEngine` BIC clades, `{Foreground}` / `--labels` partitions, and `ancestral.hpp` MAP ancestral decoding. |
| **pLM / Structural Inference Engine** (`ESM2-650M`, `ESM2-150M`, `ESM2-3B`) | Forward neural network passes with sliding-window handling for $>1022$ AA proteins | **External CLI (`scripts/generate_site_priors.py`) + optional subprocess bridge (`esm_bridge.hpp`)** | Keeps `hyphy-3` C++20 and WebAssembly builds **100% free of PyTorch/GPU dependencies**, matching `include/hyphy/core/hyphaeon.hpp`. Any future foundation model emits the same `site_priors.v1` JSON. |
| **Tier 3: Coupled Co-Evolutionary Paths** | Full non-factorizable sequence-space Hamiltonian + Girsanov SMC path integrals | **Outside (`full-sequence` research repo)** | Incompatible with columnwise pruning. |

---

## 2. Target File Layout & Reuse Map in `hyphy-3`

Do **not** reimplement existing `ExpCM` or `WALRUS` machinery. Extend and upgrade existing headers cleanly so all existing parity tests (`ExpcmTest`, `ExpcmOptimizerTest`, `GradientValidationTest`, `BUSTEDTest`, `FELTest`, `CharacterizeTest`, `JSONSchemaTest`) continue to pass identically.

### 2.1 Existing Modules to Reuse & Upgrade

| Existing File | Existing Symbols | Required Upgrade / Role |
|---|---|---|
| `include/hyphy/core/preferences.hpp` | `Preferences` (`prefs`, `from_csv`, `at`) | Store zero-sum-centered native log-potentials `log_potentials_` ($L \times 20$) alongside normalized `prefs`; add `from_site_priors_json()`, `from_log_potentials()`, `uniform()`, `load_auto()`, `slice_for_alignment()` (SQUINT `orig_col_map`), and `SitePriorsMetadata` without altering CSV `minpref=0.002` defaults. |
| `include/hyphy/core/rate_matrix.hpp` | `ExpCMParameters`, `ExpCMCodeStructure`, `ExpCMQMatrix`, `ExpCMSiteEigen` | Support `beta in [0.0, 25.0]`, optional 5-rate `GTRParameters` + $3\times 4$ `F3x4` (`use_gtr_f3x4`) + `delta_2h`, global neutral flux scale factor, `kimura_log_phi`, `kimura_log_psi`, `kimura_dphi_dx`, and log-softmax codon stationary distributions $\pi_r(\beta)$. |
| `include/hyphy/core/likelihood.hpp` | `LikelihoodEngine::build_expcm_site_eigen_from_Q`, `eval_expcm_pattern_from_eigen`, `compute_expcm_joint_frechet_gradients` | Replace `std::pow(prefs, beta)` with overflow-proof log-space symmetric $S_r$ assembly (`b_eff = clamp(beta * h, -250, 250)`), replace `compute_dF_dbeta`/`compute_dF_domega` with `kimura_dphi_dx`, add GTR $\theta$ Fréchet gradients, $O(9 N_{\text{sense}})$ sparse per-branch $\partial \ln L / \partial t_b$ (and `WheatstoneBridge` segments), and `effective_site_weight(aln, site, weight_homology)`. |
| `include/hyphy/core/ancestral.hpp` | `ViterbiReconstructionResult`, `reconstruct_viterbi_states` | Provide MAP root ancestral amino-acid reconstruction in `esm_bridge.hpp`. |
| `include/hyphy/core/hyphaeon.hpp` | Embedded Python subprocess + cache + interactive TTY guard | Follow identical offline-first cache check, `--no-download` / `--esm-download`, `posix_spawnp`, and fail-loud `std::runtime_error` conventions in `esm_bridge.hpp`. |
| `include/hyphy/analyses/expcm_optimizer.hpp` + `src/analyses/expcm_optimizer.cpp` | `ExpCMOptimizer` | Guard `beta == 0.0` cleanly when `--fix-beta --beta 0` is used. |
| `include/hyphy/analyses/characterize.hpp` | `CharacterizeEngine`, `CharacterizeResult`, `UnifiedSiteAtlasEntry` | Add optional `CharacterizeESMBaseline` + per-site `esm_*` & `esm_simes_omnibus_*` annotations alongside intact MG94 fields. |

### 2.2 New & Modified File Manifest (Aligned with `CMakeLists.txt` Build Graph)

Because `CMakeLists.txt` links `hyphy3`, `hyphy3-*`, `_hyphy3`, and `hyphy3_wasm` against `hyphy3_core` (header-only) and `hyphy3_emitters` (compiled out-of-line adapters/emitters, SQLite isolated), `esm_selection.hpp` is **header-only in `hyphy3_core`** so every binary, Python binding, and WebAssembly build links cleanly without duplicating compilation targets:

```text
hyphy-3/
├── docs/
│   └── ESM_MUTSEL_AGENT_SPEC.md               # [THIS SPEC]
├── schemas/v3/
│   ├── site_priors.v1.schema.json             # [NEW] JSON Schema 2020-12 for hyphy3_site_priors_v1
│   ├── esm_selection.v3.schema.json           # [NEW] JSON Schema 2020-12 for Modern v3 ESM selection reports
│   └── characterize.v3.schema.json            # [MOD] Optional esm_baseline, summary_counts.sites_esm_*, site_atlas[*].esm_*
├── include/hyphy/
│   ├── core/
│   │   ├── preferences.hpp                    # [MOD] Log-potentials, site_priors_v1 loader, SQUINT slicing
│   │   ├── rate_matrix.hpp                    # [MOD] kimura_log_phi/psi/dphi_dx, beta in [0,25], GTR+F3x4+2H option
│   │   ├── likelihood.hpp                     # [MOD] Log-space S_r, Fréchet dF/dbeta/dtheta, O(9N) dL/dt_b, homology weights
│   │   ├── esm_bridge.hpp                     # [NEW] Subprocess pLM extractor & cache (#ifndef __EMSCRIPTEN__)
│   │   └── cli_common.hpp                     # [MOD] Shared --esm, --site-priors, --esm-model, --esm-ref, --no-esm-download
│   └── analyses/
│       ├── esm_selection.hpp                  # [NEW] Header-only ESM-ω, ESM-BUSTED-E, ESM-FEL, Matched ESM-MEME, ESM-RELAX, ESM-Contrast-FEL
│       └── characterize.hpp                   # [MOD] Optional --esm / --site-priors integration into WALRUS + JSON output
├── src/
│   ├── core/cli_common.cpp                    # [MOD] Provenance recording for ESM options
│   ├── analyses/expcm_optimizer.cpp           # [MOD] Guard beta == 0 under --fix-beta
│   ├── apps/
│   │   ├── hyphy_expcm.cpp                    # [MOD] Accept --site-priors JSON and --esm
│   │   ├── hyphy_busted.cpp                   # [MOD] ESM-BUSTED-E mode via --esm / --site-priors / esm-busted
│   │   ├── hyphy_fel.cpp                      # [MOD] ESM-FEL mode via --esm / --site-priors / esm-fel
│   │   ├── hyphy_meme.cpp                     # [MOD] Matched-Landscape ESM-MEME mode via --esm / --site-priors / esm-meme
│   │   ├── hyphy_relax.cpp                    # [MOD] ESM-RELAX mode via --esm / --site-priors / esm-relax
│   │   ├── hyphy_contrast_fel.cpp             # [MOD] ESM-Contrast-FEL mode via --esm / --site-priors / esm-contrast-fel
│   │   ├── hyphy_characterize.cpp             # [MOD] Wire --esm / --site-priors / --esm-* into WALRUS
│   │   └── hyphy3.cpp                         # [MOD] Dispatch esm-busted, esm-fel, esm-meme, esm-relax, esm-contrast-fel
│   └── python/bindings.cpp                    # [MOD] Expose Preferences site_priors_v1 & ESMSelectionAnalyzer
├── scripts/
│   └── generate_site_priors.py                # [NEW] Masked-marginal ESM-2 extractor with >1022 AA sliding windows
├── tests/
│   ├── test_esm_selection.cpp                 # [NEW] Unit, gradient, β=0 reduction, extreme stability, null/escape & RELAX tests
│   └── test_json_schema.py                    # [MOD] Validate site_priors.v1, esm_selection.v3 & characterize --esm schemas
└── CMakeLists.txt                             # [MOD] Register hyphy_esm_selection_test (ESMSelectionTest)
```

---

## 3. Model-Agnostic Site-Prior Schema (`hyphy3_site_priors_v1`) & `Preferences` Upgrade

### 3.1 `schemas/v3/site_priors.v1.schema.json` Contract

```json
{
  "schema": "hyphy3_site_priors_v1",
  "model": "esm2_t33_650M_UR50D",
  "alphabet": "ACDEFGHIKLMNPQRSTVWY",
  "n_sites": 187,
  "reference_mode": "map_root",
  "reference_sequence_aa": "MRCL...",
  "alignment_sha256": "...",
  "windowed_inference": false,
  "log_potentials": [
    [-2.14, -5.82, "... 20 zero-sum-centered floats per alignment column ..."]
  ]
}
```

Key contract rules:
1. **`log_potentials` (`L x 20`):** Masked-marginal log-probabilities centered per site to zero-sum gauge ($\sum_{a=0}^{19} h_{r,a} = 0$). Because every Kimura fixation factor $\phi(\beta (h_{r,b} - h_{r,a}))$ depends strictly on differences $h_{r,b} - h_{r,a}$, per-site additive shifts leave likelihoods and gradients invariant to machine precision. Columns with all-gap/unresolved codons carry `[0.0; 20]` (exact neutral MG94 fallback at that column).
2. **No `minpref = 0.002` distortion:** `Preferences::from_log_potentials()` and `Preferences::from_site_priors_json()` compute `prefs_` via log-softmax without applying CSV `minpref = 0.002`. Legacy `Preferences::from_csv()` retains exact `minpref = 0.002` semantics so existing `ExpcmTest` and `ExpcmOptimizerTest` benchmarks stay reproducible.
3. **SQUINT `.hnex` / `.hdb` coordinate slicing (`slice_for_alignment`):** When an alignment contains `HierarchicalComponentMeta` (e.g. `--squint-scale global-core` or `--region` sub-setting from a larger component of `num_columns` sites) and `priors.num_sites() >= meta.num_columns` while `meta.orig_col_map.size() == aln.num_codons`, `slice_for_alignment(aln)` maps each materialized column through `meta.orig_col_map` so a single cached `site_priors_v1.json` covers core/clade/region subsets automatically.

---

## 4. Mathematical & Numerical Core

### 4.1 Overflow-Proof Kimura Functions & Derivatives

Given shift-invariant scaled potential difference $x = \tilde{b}_{r, A(v)} - \tilde{b}_{r, A(u)}$, where $\tilde{b}_{r,a} = \max\big(\beta (h_{r,a} - \max_c h_{r,c}), -36.0\big)$:
- For standard ESM/DMS ranges ($\beta (\max h - \min h) \le 36$ nats), clamping is inactive ($\tilde{b}_{r,a} - \tilde{b}_{r,c} = \beta (h_{r,a} - h_{r,c})$, $\frac{\partial \tilde{b}_{r,a}}{\partial \beta} = h_{r,a} - \max_c h_{r,c}$).
- For extreme synthetic stress tests ($h \in [-60, 0], \beta = 25$), clamping at $-36.0$ after shift subtraction guarantees $\min_u \pi_r(u) \ge e^{-36} \pi_0(u)$ and eigenvector conditioning $\sqrt{\pi_{\max}/\pi_{\min}} \le e^{18}$, keeping transition probabilities accurate to $< 1.7 \times 10^{-9}$ (exact stochastic row sums to $< 10^{-14}$ with `normalize_stochastic_rows`) and preserving exact reversible detailed balance $|\pi_r(u) Q_r(u,v) - \pi_r(v) Q_r(v,u)| < 10^{-14}$.

Evaluate in `rate_matrix.hpp`:
1. `kimura_log_phi(x)`: $\ln \frac{x}{1 - e^{-x}}$ with 5th-order Taylor branch $|x| < 10^{-4}$ and asymptotic clamping $|x| > 45$.
2. `kimura_log_psi(x)`: `kimura_log_phi(x) - 0.5 * x <= 0`, even and strictly $\le 0$.
3. `kimura_dphi_dx(x)`: $\phi'(x) = \frac{1 - (1+x)e^{-x}}{(1 - e^{-x})^2}$ using $\frac{1}{2} + \frac{x}{6} - \frac{x^3}{180} + \frac{x^5}{5040}$ for $|x| < 10^{-3}$, `1.0` for $x > 45$, asymptotic $(1-x)e^x$ for $x < -45$, and `-expm1(-|x|)` / `expm1(x)` forms in between.

### 4.2 Direct Symmetric Assembly & Dynamic Sense-Codon Support

For dynamic $N = \text{gcode.num\_sense\_codons} \le 64$:
- Stationary vector $\pi_r(u) \propto \pi_0(u) \exp(\tilde{b}_{r, A(u)})$ via log-softmax (`beta == 0` reduces identically to $\pi_0$).
- Symmetric matrix $S_r = D_r^{1/2} Q_r D_r^{-1/2}$ built directly from geometric-mean rates $\sqrt{Q_0(u, v) Q_0(v, u)}$ without dividing by small $\sqrt{\pi_r}$:
  $$S_r(u, v) = S_r(v, u) = \sqrt{Q_0(u \to v)\, Q_0(v \to u)} \cdot \begin{cases} 1, & A(u) = A(v) \\ \omega_e \exp\!\big(\text{kimura\_log\_psi}(x)\big), & A(u) \ne A(v) \end{cases}$$
  $$S_r(u, u) = -\sum_{v \ne u} Q_r(u \to v)$$
  When $Q_0$ is reversible (`HKY1x4` or `MG94xREV_F3x4`), $S_r$ is symmetric to machine precision and `P_fallback` is never needed.

### 4.3 `MG94xREV_F3x4` Parity & Global Single-Scale Normalization Invariant

`ExpCMParameters` supports both legacy `HKY1x4` (`hyphy3 expcm` DMS parity) and full 5-rate `GTR` (`theta_AC, theta_AT, theta_CG, theta_CT, theta_GT`, `theta_AG = 1`) + $3 \times 4$ `F3x4` (`pos_nuc_freqs`) + optional 2-nt `delta_2h` (`MG94xREV_F3x4`).

**Global Scaling Invariant (Mandatory):** Normalize $Q_0$ **once globally** (so neutral flux $-\sum_u \pi_0(u) Q_0(u, u)$ equals $1.0$ expected neutral codon substitution per unit branch length, or unnormalized `MG94Matrix` scale $3/\mu_0$ converted seamlessly). **Never** re-normalize site matrices $Q_r = Q_0 \odot F_r(\beta, \omega_e)$ by site-specific flux $-\sum_u \pi_r(u) Q_r(u, u)$; doing so would distort synonymous rates $dS$ across sites and break mixture consistency when $\beta = \beta_0$ and $\beta = 0$ classes share branch lengths in `ESM-BUSTED-E`. At $\beta = 0$, log-space `ExpCM`/`ESM` matches `MG94Matrix` site-by-site $\ln L$ to $< 10^{-10}$.

### 4.4 Exact Analytical Gradients ($\beta, \omega_e, \kappa/\theta_{\text{GTR}}, \{t_b\}$) & Homology Weights

In `LikelihoodEngine::compute_expcm_joint_frechet_gradients`:
- $\frac{\partial F_r(u \to v)}{\partial \omega_e} = \phi(x)$, $\frac{\partial F_r(u \to v)}{\partial \beta} = \omega_e (\Delta \tilde{h}) \phi'(x)$, root term $\frac{\partial \pi_r(u)}{\partial \beta} = \pi_r(u)(\tilde{h}_u - \mathbb{E}_{\pi_r}[\tilde{h}])$.
- When `use_gtr_f3x4` is active, contract $W_r$ with $\partial Q_0 / \partial \theta_k$ across the 5 GTR parameters.
- **Fast $O(9N)$ Branch-Length Gradients:** Since $Q_r$ and $P_{r,b}(t_b)$ commute and `compute_inside_outside_in_place` caches boost-balanced $V_{v,r}$ and `P_D[v]` $= P_{r,b}(t_b) D_{v,r}$,
  $$\frac{\partial \ln L_r}{\partial t_b} = \frac{V_{v,r}^\top \big(Q_r \cdot \text{ws.P\_D}[v]\big)}{\text{ws.likelihood}}$$
  evaluates per-branch derivatives in $O(9N)$ sparse neighbor steps per site (plus `WheatstoneBridge` segments when present) and is boost-compensated against tree underflow.
- Weight site $r$ by `LikelihoodEngine::effective_site_weight(aln, r, weight_homology)`.

---

## 5. Selection Models (`ESMSelectionAnalyzer`)

Implemented header-only in `include/hyphy/analyses/esm_selection.hpp`.

### 5.1 Stage 0–1 Baseline (`ESMBaselineFit`)
- Warm-start from `MG94xREV_F3x4` fit (`mg94_log_l`), then jointly L-BFGS-B optimize $(\beta_0, \omega_0, \theta_{\text{GTR}})$ via analytical Fréchet gradients and alternate with fast analytical $O(9N)$ branch-length polish (site eigensystems computed once per branch sweep). Also check $\beta_0 = 0$ boundary so $\ln L_{\text{ESM}} \ge \ln L_{\text{MG94}}$ is guaranteed.
- Emit $\Delta\text{LL}_{\text{ESM}} = \ln L_{\text{ESM}} - \ln L_{\text{MG94}}$, $\Delta\text{AIC} = 2 - 2\Delta\text{LL}_{\text{ESM}}$, $\hat{\beta}_0$, $\hat{\omega}_0$, and per-site/mean $\mathbb{E}[\omega_{\text{ESM}}]$.

### 5.2 Gene-Wide Tests: `ESM-BUSTED` & `ESM-BUSTED-E`
- **4-Class `ESM-BUSTED-E` (Default):**
  - Class 0 (`Purifying ESM`): $(\hat{\beta}_0, \omega_0 \in [0, 1])$
  - Class 1 (`Neutral/Relaxed ESM`): $(\hat{\beta}_0, \omega_1 \in [\omega_0, 1])$
  - Class 2 (`Neutral Escape`): $(\beta = 0, \omega_2 = 1.0)$
  - Class 3 (`Adaptive Escape`): $(\beta = 0, \omega_3 \ge 1.0)$ under $H_1$; fixed $\omega_3 = 1.0$ under $H_0$.
  - Optional error-sink Class 4 (`error_sink`): $\epsilon_{\text{err}} \in [0, \text{error\_sink\_max\_weight}]$ with $\beta = 0, \omega_{\text{err}} = 50$ present under both $H_0$ and $H_1$.
- Evaluated in log-sum-exp space at every site; $\text{LRT} = \max(0, 2(\ln L_1 - \ln L_0))$ tested against $\frac{1}{2}\chi^2_0 + \frac{1}{2}\chi^2_1$; emits per-site $\text{EBF}_{\text{adapt}, r}$ and $\text{EBF}_{\text{neut\_esc}, r}$.

### 5.3 Per-Site Tests: `ESM-FEL` & Matched-Landscape `ESM-MEME`
1. **`ESM-FEL`:** Per-site joint $(\alpha_r, \omega_{e,r})$ exploiting exact $\alpha_r$ eigensystem invariance ($Q_r(\alpha_r, \omega_{e,r}) = \alpha_r Q_r(1, \omega_{e,r})$, so profiling $\alpha_r$ uses zero additional $N \times N$ eigendecompositions). Tests $H_0: \omega_{e,r} = 1.0$ with two-sided $\chi^2_1$ `p_value` (`Diversifying` vs. `Hyper-Purifying`) plus one-sided diversifying `p_diversifying` ($\frac{1}{2}\chi^2_0 + \frac{1}{2}\chi^2_1$), gated to `lrt_div = 0, p_div = 1` when `n_unique_aa <= 1` (preventing 6-fold degenerate Ser/Leu/Arg synonymous-via-nonsynonymous transient artifacts), with BH FDR $q$-values.
2. **`ESM-MEME` (Matched-Landscape):** Both branch regimes share site landscape $\hat{\beta}_0 h_r$ and stationary distribution $\pi_r(\hat{\beta}_0)$:
   $$\bar{P}_{r,b}(t_b) = p_- P_r(\alpha_r t_b; \hat{\beta}_0, \omega_{e,-} \le 1) + (1 - p_-) P_r(\alpha_r t_b; \hat{\beta}_0, \omega_{e,+} \ge 1)$$
   Because $\pi_r(\hat{\beta}_0)$ is identical across both branch classes, $H_0$ ($p_+ = 0$ or $\omega_{e,+} = 1$) is strictly nested inside $H_1$, internal-node stationarity holds exactly, and neutral branch relaxation does not trigger spurious episodic calls. Calibrated via $0.33 \chi^2_0 + 0.30 \chi^2_1 + 0.37 \chi^2_2$, with $O(B)$ Inside-Outside branch Empirical Bayes Factors.

### 5.4 Clade & Branch-Set Regime Tests: `ESM-RELAX` & `ESM-Contrast-FEL`
- **`ESM-RELAX`:** Reference branches evolve under a constrained mixture $(\hat{\beta}_0, \omega_{e,k})$; test branches scale both landscape stringency and residual rate: $(\beta_{\text{test}}, \omega_{e,k,\text{test}}) = (K \hat{\beta}_0, \omega_{e,k}^K)$ vs. $H_0: K = 1.0$. Scaling $\beta_{\text{test}} = K \hat{\beta}_0$ enables detection of landscape-flattening relaxation even on conserved sites.
- **`ESM-Contrast-FEL`:** Tests heterogeneous $\omega_{e,g,r}$ across branch sets $g \in \{1..G\}$ vs. shared $\omega_{e,r}$ under $\hat{\beta}_0 h_r$ ($df = G - 1$).

---

## 6. Zero-Dependency Subprocess Bridge (`esm_bridge.hpp`) & Sliding-Window Extractor (`scripts/generate_site_priors.py`)

- **WASM Isolation:** `esm_bridge.hpp` compiles cleanly under Emscripten via `#if !defined(__EMSCRIPTEN__)` (rejecting on-the-fly PyTorch calls with actionable guidance to pass precomputed `--site-priors`, which works natively in WASM).
- **Offline-First & Cache Integrity:** Default cache `<alignment>.esm_priors.json` keyed by `alignment_sha256` and `model`. Missing weights respect `--no-esm-download` (hard error), `--esm-download` (unattended download), or interactive TTY prompt.
- **Sliding-Window $> 1022$ AA Extraction:** `scripts/generate_site_priors.py` tiles overlapping windows (`window = 1022, stride = 512`) whenever ungapped protein length $M > 1022$ AA, assigning each residue the window maximizing bilateral context distance and setting `"windowed_inference": true`.
- **Dual Weight Loader:** Prefers local PyTorch checkpoint + `fair-esm` (`esm.pretrained.load_model_and_alphabet_local`) when cached, seamlessly supporting HuggingFace `transformers` (`facebook/esm2_*`) as fallback, on `cuda` / `mps` / `cpu`.

---

## 7. CLI, `WALRUS` (`.CHARACTERIZE.json`), Schemas, & Verification

### 7.1 CLI & Dispatcher
- Shared flags across `cli_common`: `--esm [model]`, `--esm-model <name>`, `--site-priors <json>`, `--esm-ref <map_root|consensus|taxon:NAME>`, `--esm-download`, `--no-esm-download`, `--esm-device <auto|cuda|mps|cpu>`.
- Subcommands in `hyphy3`: `esm-busted`, `esm-fel`, `esm-meme`, `esm-relax`, `esm-contrast-fel`, plus native `--site-priors` / `--esm` in `expcm`, `busted`, `fel`, `meme`, `relax`, `contrast-fel`, and `characterize`/`walrus`.

### 7.2 `.CHARACTERIZE.json` Schema Contract (`schemas/v3/characterize.v3.schema.json`)
When `--esm` or `--site-priors` is supplied to `CharacterizeEngine`:
- **Preserve all existing MG94 fields** (`gene_wide_selection`, `site_atlas[*].fel_*`, `meme_*`, `contrast_fel_*`, `simes_omnibus_p`, `simes_omnibus_q`, `classification`) untouched so users and reports directly compare MG94 vs. ESM side-by-side.
- Add optional root object `"esm_baseline"`, optional `summary_counts.sites_esm_*` (`sites_esm_pervasive_diversifying`, `sites_esm_hyper_purifying`, `sites_esm_episodic_diversifying`, `sites_esm_simes_fdr_significant`, `sites_mg94_purified_by_esm`, `sites_esm_cryptic_unmasked`), and optional `site_atlas[*].esm_*` + `esm_simes_omnibus_p`, `esm_simes_omnibus_q`, `esm_classification` — all formally declared in strict `schemas/v3/characterize.v3.schema.json`.
- When ESM is NOT enabled, those optional keys are omitted cleanly.

### 7.3 Mandatory Automated Verification Gates (`tests/test_esm_selection.cpp` & `JSONSchemaTest`)
1. Exact $\beta = 0$ reduction to `MG94xREV_F3x4` (`|\Delta \ln L| < 10^{-10}`, both 61-codon Universal and 62-codon `Mold-Protozoan-mtDNA`).
2. Extreme steep potential stability ($h \in [-60, 0], \beta \in \{0.1, 1.0, 5.0, 25.0\}$): zero NaN/Inf, $|\pi_r Q_r - Q_r^\top \pi_r| < 10^{-13}$, row sums within $10^{-12}$ of $1.0$.
3. Central finite-difference verification vs. analytical Fréchet ($\beta, \omega_e, \text{GTR }\theta$) + $O(9N)$ branch lengths $\{t_b\}$ (tree and `WheatstoneBridge`) with relative error $< 10^{-5}$.
4. Gauge shift invariance ($h_r \leftarrow h_r + c_r \mathbf{1}$) and SQUINT `.hnex` `orig_col_map` slicing.
5. Parametric CTMC null calibration (including 6-fold degenerate Ser/Leu/Arg invariant-AA guard and neutral branch relaxation) vs. implanted adaptive escape power ($p < 10^{-3}$, median $\text{EBF}_{\text{adapt}} > 5$).
6. `ESM-RELAX` landscape-flattening detection ($K = 0.25$ simulated vs. $K = 1.0$ reference).
7. `JSONSchemaTest` validation across `site_priors.v1.schema.json`, `esm_selection.v3.schema.json`, and `characterize.v3.schema.json`, plus `-Wall -Wextra -Werror` and Emscripten `build_wasm.sh`.
