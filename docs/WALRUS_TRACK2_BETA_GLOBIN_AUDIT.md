# WALRUS Track 2: β-globin report and walkthrough verification

This note follows the fixes for [co-author sprint #31](https://github.com/veg/hyphy-3/issues/31#issuecomment-8259327195). It is intended as an auditable companion to the manuscript β-globin walkthrough, not an independent biological validation or a proposed change to the statistical model.

**Input and version.** The repository's original `benchmarks/data/bglobin.nex` (17 taxa, 144 codons; Universal genetic code; embedded tree) is byte-identical to the shipped browser sample. The following run used commit `87c426f230aea4b6a9b54fa6df9105ac8131ce80` and the checked-in WASM binary:

- Input SHA-256: `378373d6ed942694ee1e72668721b5f3e443224ce4422c94b0dffb9cef38b85a`
- WASM SHA-256: `20bc92451c741d1cb62566e72757e6102bb7f684d66b104e5fc9be3ba998e867`
- Default raw p and FDR q thresholds: 0.10. Wall time was approximately 204 seconds on the verification machine; it is **not** a native performance benchmark.

## Proposed manuscript walkthrough text (Section 4 / Figure 3)

For the aligned tetrapod β-globin example (13 mammals, two birds and two amphibians; 144 codons), third-position compositional heterogeneity was significant (CP3 χ² = 145.04, p = 1.11 × 10⁻¹¹), activating the directional dFEL kernel. Screening returned three candidate recombination/gene-conversion windows, but none was accepted for local SPR routing (all three were audit-only). The revised WebAssembly implementation detected gene-wide episodic diversifying selection with BUSTED-E (LRT = 57.01, p = 2.30 × 10⁻¹³; fitted error-sink weight = 0). The site atlas returned 55 family-specific FDR calls at q ≤ 0.10 (4 diversifying-family and 51 purifying-family). The diversifying-family codons were 42, 48, 102 and 110; codon 102 was classified as oligo-allelic balancing. Thus, a diversifying-family omnibus call is not automatically a direct rate-based positive-selection call. The branch profile contained 10 aBSREL calls at the nominal p ≤ 0.05 screen, but four branches (rabbit, marsupial, Node9 and Node14) remained significant after Holm adjustment at 0.05. These results support a gene-wide signal and substantial site-specific constraint, rather than uniform selection across residues or lineages. Branch labels refer to the fitted input tree and should not be interpreted as independent biological clades without checking the tree.

The older non-significant β-globin result and the earlier v0.3.1 WASM count of 94 should not be combined with the corrected report. The maintainer identified a methodological change in commit `1995735` and subsequently removed WASM-specific shortcuts in `87c426f`. The current paragraph uses the latter binary only. The maintainer's reported native result at that commit was LRT ≈ 56.96, p ≈ 2.36 × 10⁻¹³, and the same 55 calls. Absolute log-likelihood values may differ slightly between builds; report the LRT rather than assuming absolute log-likelihood equality.

## Additional report correction: candidate bridges are not accepted routing

All three records in `recombination_bridges` have `routed_to_spr_tree = false` (adjusted p = 0.7096, 0.1919 and 1.0), and `coupled_spr_moves_accepted = 0`. The pre-fix standalone overview incorrectly described all three as routed. The source renderer now distinguishes screened candidates from accepted local SPR routing in the Stage 2 ribbon, overview narrative and integrity card. The browser sample description and manuscript should call this a **tetrapod** alignment, not a mammalian-only alignment: its taxa include duck, chicken, and two Xenopus taxa.

The repository contains the compiled WASM binary but not the manuscript .tex files. This PR supplies a manuscript-ready paragraph and source renderer fix; rebuilding the checked-in WASM artifact with Emscripten is required before the revised overview is shipped. No binary is hand-edited.

## Exact reconstruction of site and branch families

For each site, the purifying-family p-value is the active FEL/dFEL p-value only when α > β and the site was not removed as an artifact; otherwise it is one. Diversifying Simes p-values and these purifying p-values undergo separate BH adjustments across the 144 codons. For sorted p-values p_(i), the adjusted value is min(1, min_(j≥i) [m p_(j)/j]). The independent rank-tail implementation reproduces all 288 adjusted q-values and exact family membership at the analysis threshold. A significant diversifying-family call takes precedence, so the two reported counts are mutually exclusive. Separate family corrections do not establish an additional pooled FDR guarantee.

| Display threshold | Diversifying-family | Purifying-family | Total |
|---:|---:|---:|---:|
| 0.01 | 0 | 15 | 15 |
| 0.05 | 1 | 27 | 28 |
| 0.10 (analysis default) | 4 | 51 | 55 |
| 0.20 | 4 | 70 | 74 |

The other thresholds above are renderer-only sensitivity calculations on the same fitted q-values. They are not new likelihood fits or new serialized analysis summaries. The `simes_omnibus_q` field is the backward-compatible routed scalar; the explicit `simes_omnibus_div_q`, `purifying_bh_q`, `fdr_significant`, and `fdr_family` fields should be used for the relevant statistical family and summary.

| Branch criterion, all 31 branch profiles | Count |
|---|---:|
| Nominal aBSREL p ≤ 0.05 (UI filter) | 10 |
| Holm-adjusted p ≤ 0.05 | 4 |
| BH q ≤ 0.05 | 5 |

Both adjusted branch vectors independently reproduce the supplied values. The raw UI filter should not be described as ten multiplicity-adjusted branch discoveries. Likewise, raw site classifications (e.g. 16 episodic, 5 pervasive diversifying, and 70 pervasive purifying classifications) are not the FDR family counts and can overlap.

## Reproduction and regression tests

With Node.js (no npm dependencies), from the repository root:

```sh
node --test tests/test_walrus_track2.mjs
```

The test runs the actual distributed WASM fit once on `bglobin.nex`, parses its JSON and executes the complete report JavaScript in a minimal DOM-capture harness. It tests independent BH/Holm reconstruction, exact codon IDs in the filter pills, rendered rows and CSV exports, threshold sensitivity, sorting and codon drawer content, explicit null/flagged-site rejection using renderer-only perturbations, and the aBSREL raw filter. A full run may take several minutes and is registered as the deep CTest `WalrusTrack2WasmRegression`. This tests the report's executable logic, not visual layout, color contrast, or assistive technology.

For an existing genuine result from the same input, version and settings:

```sh
WALRUS_TRACK2_JSON=/path/to/bglobin.json node --test tests/test_walrus_track2.mjs
```

The checked-in WASM renderer is still used; the analysis fit is not repeated. Do not pass synthetic data or compare outputs from different revisions. The native result quoted above is from the maintainer, not a second local run: the native build here was blocked by missing build tooling/linkage.

Local verification: independently executed the full WASM fit, the resulting JSON passed the repository's characterize v3 schema, and all seven regression tests passed with that genuine JSON (six shipped-renderer/statistical tests plus the source-renderer routing test). The latter failed when rerun with the original source template as a negative control. Prepared with computational/AI assistance. No new experimental data, no private data, and no claim of biological mechanism validation beyond the fitted output.
