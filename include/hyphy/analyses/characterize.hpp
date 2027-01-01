#pragma once

#include "hyphy/analyses/joint_align.hpp"
#include "hyphy/analyses/code_scan.hpp"
#include "hyphy/analyses/directional_fel.hpp"
#include "hyphy/analyses/dual_frame.hpp"
#include "hyphy/analyses/prime.hpp"
#include "hyphy/analyses/relax.hpp"
#include "hyphy/analyses/toggle.hpp"
#include "hyphy/analyses/horizon_bubbles.hpp"
#include "hyphy/analyses/esm_selection.hpp"
#include "hyphy/analyses/epistatic_landscape.hpp"
#include "hyphy/core/esm_bridge.hpp"
#include "hyphy/core/hyphaeon_gen_bridge.hpp"
#include "hyphy/core/console.hpp"
#include "hyphy/core/stats.hpp"
#include "hyphy/core/json_output.hpp"
#include "nlohmann/json.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <optional>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace hyphy::analyses {

using namespace hyphy::core;

// ============================================================================
// One-Button Evolutionary Characterization ("Characterize / Auto / Omni")
//   From raw unaligned coding sequences (or an existing MSA) to complete
//   alignment-marginalized, reticulation-aware, compositionally audited
//   gene-, branch-, clade-, site-, and biochemical property-level selection
//   inference via a single shared Inside-Outside sufficiency tensor,
//   two-stage active-set continuous polish, and hierarchical Simes/BH FDR.
// ============================================================================

struct CharacterizeSettings {
    Scalar p_value_threshold = 0.10;
    Scalar fdr_threshold = 0.10;
    Scalar active_set_screen_p = 0.25; // Decision 1: Two-stage active-set continuous polish gate
    bool from_unaligned = false;
    bool enable_coupled_spr = true;
    bool force_spr_on_tagged_tree = false;
    bool enable_segment_routing = true;
    bool enable_coevolution = false;   // Tier 3 (Opt-in): Epistatic co-substitution pairs (--coevolution)
    size_t max_coev_pairs = 25;        // Max coevolution pairs emitted to JSON (0 = uncapped)
    bool keep_pseudogenes = false;     // Admit foreground/background pseudogenes (repair frameshifts & mask premature stops to NNN)
    Scalar max_msa_expansion_ratio = 2.0; // Gate 4 maximum allowed assembled_columns / median_input_codons (--max-expansion)
    Scalar min_homology_z = 3.5;          // Gate 3 minimum pairwise Z-score (--min-homology-z)
    Scalar min_cohort_median_z = 4.5;     // Gate 3 minimum cohort median Z-score (--min-cohort-z)
    Scalar min_edge_aa_identity = 0.18;   // Gate 3 edge AA identity floor
    bool divergent_homology_mode = false; // Deep homolog preset (--divergent)
    bool emit_legacy_jsons = false;    // Decision 7: Optional Vision/Datamonkey legacy JSON bundle
    bool emit_alignment_exports = false; // Emit Stockholm/POA GFA/DOT strings when explicitly requested
    bool quiet = false;
    std::string genetic_code_name = "Universal";
    bool auto_genetic_code = false;        // Stage-0 64-codon genetic-code pre-gate auto-switch (--auto-code)
    std::string domains_spec = "";         // Optional explicit domain partition for Clade RELAX (--domains)
    bool include_antisense_frames = false; // Include -0/-1/-2 antisense frames in Stage 4C dual-frame adjudication (--antisense)
    std::string foreground_tag = "";   // Decision 5: Optional user foreground tag or tip list (auto-discovered if empty)
    std::string label_map_file = "";   // Optional 2-column CSV/TSV branch label map (--labels)
    std::string internal_nodes_mode = "All"; // Internal branch propagation: All, Parsimony, MRCA, Paraphyletic, Only, None

    // Optional ESM-2 Informed Selection Layer (--esm / --site-priors)
    bool enable_esm = false;
    core::ESMBridgeOptions esm_options;
    std::optional<core::Preferences> preloaded_site_priors;

    // Optional HyphAeon-Gen Coupled Landscape Enrichment (--hyphaeon-gen / --landscape)
    bool enable_hyphaeon_gen = false;
    core::hyphaeon_gen::BridgeOptions hyphaeon_gen_options;
    std::optional<core::LandscapePriors> preloaded_landscape;
};

struct SpatialDomainSegment {
    size_t start_codon = 0; // 0-indexed
    size_t end_codon = 0;   // 0-indexed inclusive
    std::string domain_type = "Purifying Core"; // "Purifying Core", "Permissive / Surface", "Hypervariable / IDR"
    Scalar mean_alpha = 1.0;
    Scalar mean_beta = 0.1;
    Scalar mean_omega = 0.1;
    Scalar mean_gap_fraction = 0.0;
    Scalar mean_n_eff = 1.0;
};

struct SynonymousConstraintIsland {
    size_t start_codon = 0; // 0-indexed
    size_t end_codon = 0;   // 0-indexed inclusive
    Scalar mean_alpha = 0.1;
    Scalar gene_mean_alpha = 1.0;
    Scalar suppression_ratio = 0.1;
    Scalar z_score = 0.0;
    Scalar p_value = 1.0;
    std::string mechanism_call = "Unadjudicated";
    std::string best_alt_frame = "none";
    Scalar rho_rna = 1.0;
    Scalar omega_alt = 1.0;
    Scalar alt_stop_free_fraction = 0.0;
    Scalar dll_rna_vs_f0 = 0.0;
    Scalar dll_dual_vs_rna = 0.0;
    Scalar dll_dual_vs_stopfree = 0.0;
};

struct MutationalContextAlert {
    bool triggered = false;
    size_t num_selected_sites_evaluated = 0;
    size_t cpg_driven_selected_sites = 0;
    size_t apobec_driven_selected_sites = 0;
    Scalar cpg_enrichment_fold = 1.0;
    Scalar cpg_fisher_p = 1.0;
    std::vector<size_t> flagged_cpg_sites;    // 1-indexed site numbers
    std::vector<size_t> flagged_apobec_sites; // 1-indexed site numbers
    std::string alert_summary;
};

struct CoevolutionSitePair {
    size_t site_i = 0; // 0-indexed
    size_t site_j = 0; // 0-indexed
    Scalar shared_branches = 0.0;
    Scalar expected_shared = 0.0;
    Scalar cosine_similarity = 0.0;
    Scalar p_value = 1.0;
    Scalar bh_q_value = 1.0;
    std::string top_co_mutating_branches;
    std::optional<Scalar> j_frobenius;
    std::optional<Scalar> j_ref_pair;
    std::optional<Scalar> esm2_contact_prob;
    std::string top_favorable_pairs;
    std::string top_clash_pairs;
};

struct RecombinationBridgeSegment {
    int32_t node_u = -1;
    int32_t node_v = -1;
    std::string clade_u_name;
    std::string target_v_name;
    Scalar bridge_conductance = 0.0;
    size_t peak_start_codon = 0;
    size_t peak_end_codon = 0;
    Scalar segment_delta_log_l = 0.0;
    size_t network_bridges_total = 0;
    size_t proposals_tested_bonferroni_m = 1;
    size_t permutation_replicates_b = 2000;
    size_t permutation_exceedances = 0;
    Scalar raw_p_value = 1.0;
    Scalar p_value = 1.0;
    bool routed_to_spr_tree = false; // Decision 3: True if segment p <= 0.01 routed to local SPR tree T_{u->v}
};

struct RegimeGroupSummary {
    std::string name;
    size_t num_branches = 0;
    Scalar relax_k = 1.0;
    Scalar relax_lrt = 0.0;
    Scalar relax_p_value = 1.0;
    std::string relax_call = "Baseline";
};

struct CladeMacroRegimeSummary {
    // Tier 2 Triggered: Dual-level autonomous macro-regime partition (or user {Foreground}/multi-group contrast)
    bool triggered = false; // True if user supplied {Foreground}/--labels tags OR autonomous split achieves Delta BIC >= 10
    std::string partition_source = "None (Homogeneous Tree-Wide Regime)";
    std::string test_regime_label = "Focal Clade";
    std::string reference_regime_label = "Background";
    size_t num_test_branches = 0;
    size_t num_reference_branches = 0;
    Scalar clade_relax_k = 1.0;
    Scalar clade_relax_lrt = 0.0;
    Scalar clade_relax_delta_bic = 0.0;
    Scalar clade_relax_p_value = 1.0;
    std::string clade_relax_call = "Baseline"; // "Intensified", "Relaxed", or "Baseline"
    size_t contrast_fel_differing_sites = 0;
    std::vector<RegimeGroupSummary> regime_groups;
    bool domain_relax_enabled = false;
    std::string domain_omega_mode = "none";
    Scalar domain_heterogeneity_lrt = 0.0;
    Scalar domain_heterogeneity_p_value = 1.0;
    bool domains_decoupled = false;
    std::vector<RELAXDomainFitRow> domain_fits;
};

struct BranchEvolutionaryProfile {
    int32_t node_id = -1;
    std::string branch_name;
    std::string model_tag;
    bool is_leaf = false;
    Scalar branch_length_subs = 0.0;
    Scalar synonymous_subs_per_site = 0.0;
    Scalar nonsynonymous_subs_per_site = 0.0;
    std::string compositional_regime = "Neutral";
    std::array<Scalar, 3> directional_weights = {0.0, 1.0, 0.0}; // Decision 4: Softmax weights [w_AT, w_Neu, w_GC]
    Scalar gc_cp3 = 0.50;
    std::string macro_regime = "Reference"; // Decision 5: "Test" vs "Reference"

    // aBSREL-style branch episodic diversifying selection (with Decision 1 active-set continuous polish)
    Scalar omega_bg = 0.5;
    Scalar omega_plus = 1.0;
    Scalar weight_plus = 0.0;
    Scalar absrel_lrt = 0.0;
    Scalar absrel_p_value = 1.0;
    Scalar absrel_holm_p = 1.0;
    Scalar absrel_bh_q = 1.0;

    // Autonomous RELAX selection intensity parameter K_b (omega_b = omega_gene^{K_b})
    Scalar relax_k = 1.0;
    Scalar relax_lrt = 0.0;
    Scalar relax_p_value = 1.0;
    Scalar relax_bh_q = 1.0;
    std::string relax_call = "Baseline"; // "Intensified", "Relaxed", or "Baseline"

    // Tier 1 (#2): Lineage-Specific Loss-of-Constraint / Pseudogenization (Core-Invasion) Detector
    Scalar core_nonsyn_Expected = 0.0;
    Scalar core_nonsyn_Observed = 0.0;
    Scalar lof_bayes_factor = 0.0;
    Scalar lof_p_value = 1.0;
    bool lof_flagged = false;
    bool has_frame_or_stop_disruption = false;
    size_t repaired_frameshifts = 0;
    size_t masked_internal_stops = 0;
    bool all_descendants_frame_disrupted = false;
    std::string constraint_anomaly_tier = "None"; // "None", "Verified_Pseudogene", "Dispersed_Core_Relaxation", "Localized_Core_Cluster_Suspect"
    std::vector<size_t> core_invaded_sites; // 1-indexed core sites mutated on this branch

    size_t episodic_site_count = 0; // Sites with Empirical Bayes EBF >= 10 on this branch
};

struct UnifiedSiteAtlasEntry {
    size_t site_index = 0; // 0-indexed (1-indexed in display)
    Scalar column_homology_posterior = 1.0;
    Scalar gap_fraction = 0.0;
    bool in_indel_window = false;
    size_t ensemble_paths_evaluated = 1; // Decision 2: K=3 POA path realizations if PP_c < 0.99
    std::string active_topology_label = "Backbone"; // Decision 3: "Backbone" or "SPR(u->v)"
    std::string spatial_domain = "Purifying Core";  // Tier 1 (#3): 1D spatial segment label
    bool in_synonymous_island = false;              // Tier 1 (#3): Inside a synonymous constraint island
    bool invariant_aa_zero_ds = false;
    Scalar expected_neutral_nonsyn = 0.0;

    // Pervasive selection (Alignment-Marginalized FEL & Compositional-Drift-Adjusted dFEL)
    Scalar alpha = 1.0;
    Scalar beta_pervasive = 1.0;
    Scalar fel_lrt = 0.0;
    Scalar fel_p_value = 1.0;
    Scalar fel_bh_q = 1.0;
    Scalar dfel_lrt = 0.0;
    Scalar dfel_p_value = 1.0;
    Scalar dfel_bh_q = 1.0;

    // Episodic selection (Exact Inside-Outside MEME + Active-Set Continuous Polish + EBF)
    Scalar meme_alpha = 1.0;
    Scalar beta_minus = 0.5;
    Scalar beta_plus = 1.0;
    Scalar weight_plus = 0.0;
    Scalar meme_lrt = 0.0;
    Scalar meme_p_value = 1.0;
    Scalar meme_bh_q = 1.0;
    bool meme_polished = false;
    size_t num_episodic_branches = 0;
    std::vector<std::string> top_episodic_branches;
    Scalar max_branch_ebf = 0.0;

    // Decision 5 (Tier 2 Triggered): Clade / Macro-Regime Differential Selection (Contrast-FEL)
    Scalar beta_reference = 1.0;
    Scalar beta_test = 1.0;
    Scalar contrast_fel_lrt = 0.0;
    Scalar contrast_fel_p_value = 1.0;
    Scalar contrast_fel_bh_q = 1.0;
    std::map<std::string, Scalar> regime_betas;
    std::string top_contrast;

    // Tier 1 (#1): Model-Free Amino-Acid Exchangeability, Toggle & Convergence Classifier
    // (Replaces locked-in 5-property scales with empirical state-space concentration & homoplasy)
    Scalar expected_nonsyn_subs = 0.0;       // M_s = sum_b E[N_{s,b} | D]
    Scalar effective_aa_alphabet = 1.0;      // N_eff(s) = exp(H(pi_s^AA))
    Scalar expected_neutral_n_eff = 1.0;     // E[N_eff | M_s] under neutral codon branching
    Scalar pair_concentration = 0.0;         // Top unordered AA pair fraction of nonsyn transitions
    size_t max_convergent_transitions = 0;   // Max independent branches transitioning into the same target AA
    char dominant_target_aa = '-';
    Scalar exchangeability_stat = 0.0;       // Concentration / convergence surprise statistic
    Scalar exchangeability_raw_p_value = 1.0; // Legacy uncalibrated 1-df chi2 p-value
    Scalar exchangeability_p_value = 1.0;
    Scalar exchangeability_bh_q = 1.0;
    std::string exchangeability_mode = "Baseline"; // "Toggle (A<->B)", "Convergent (->A)", "Focused Exchange", "Broadly Diversifying"
    std::string key_property_driver;         // Summary string (e.g., "V<->I Toggle (6.2 subs, p=0.002)" or "Convergent ->K (4 br, p=0.004)")

    // Closed-Alphabet Super-Toggling Balancing Selection (TOGGLE-BS, Option C1)
    std::string toggle_active_set;
    size_t toggle_n_aa = 0;
    bool toggle_is_1step = true;
    Scalar toggle_omega_in = 0.0;
    Scalar toggle_omega_out = 0.0;
    Scalar toggle_lrt_super = 0.0;
    Scalar toggle_p_super = 1.0;
    Scalar toggle_lrt_closed = 0.0;
    Scalar toggle_p_closed = 1.0;
    Scalar toggle_p_joint = 1.0;
    Scalar toggle_bh_q = 1.0;
    size_t toggle_parsimony_in = 0;
    Scalar toggle_frac_depth_shared = 0.0;
    std::string toggle_regime = "invariable";

    // Tier 2 (#4): Mutational context annotations on selected sites
    bool cpg_hypermutable_context = false;
    bool apobec_motif_context = false;

    // Decision 6: Hierarchical Simes-adjusted omnibus p-value & BH q-value + conflict-free label
    Scalar rate_simes_bh_q = 1.0;
    Scalar simes_omnibus_div_p = 1.0;
    Scalar simes_omnibus_div_q = 1.0;
    Scalar simes_omnibus_p = 1.0;
    Scalar simes_omnibus_q = 1.0;
    Scalar purifying_p_value = 1.0;
    Scalar purifying_bh_q = 1.0;
    bool fdr_significant = false;
    std::string fdr_family = "none"; // "diversifying" | "purifying" | "none"
    std::string classification = "Neutral";
    bool rigid_alignment_artifact_eliminated = false;

    // Optional ESM-2 Informed Selection Metrics (populated only when ESM is enabled)
    Scalar expected_omega_esm = 1.0;
    Scalar esm_alpha = 1.0;
    Scalar esm_omega_e = 1.0;
    Scalar esm_fel_lrt = 0.0;
    Scalar esm_fel_p_value = 1.0;
    Scalar esm_fel_p_diversifying = 1.0;
    Scalar esm_fel_bh_q = 1.0;
    Scalar esm_omega_minus = 1.0;
    Scalar esm_omega_plus = 1.0;
    Scalar esm_weight_plus = 0.0;
    Scalar esm_meme_lrt = 0.0;
    Scalar esm_meme_p_value = 1.0;
    Scalar esm_meme_bh_q = 1.0;
    Scalar esm_max_branch_ebf = 0.0;
    Scalar esm_busted_ebf_adaptive = 0.0;
    Scalar esm_busted_ebf_neutral_escape = 0.0;
    Scalar esm_simes_omnibus_p = 1.0;
    Scalar esm_simes_omnibus_q = 1.0;
    std::string esm_classification = "Landscape-Consistent";
};

struct CharacterizeESMBaseline {
    std::string model_name;
    std::string reference_mode;
    std::string alignment_sha256;
    bool windowed_inference = false;
    Scalar beta_0 = 0.0;
    Scalar omega_0 = 1.0;
    Scalar expected_omega_esm = 1.0;
    Scalar mg94_log_l = 0.0;
    Scalar esm_log_l = 0.0;
    Scalar delta_log_l = 0.0;
    Scalar delta_aic = 0.0;
    Scalar esm_omega_lrt = 0.0;
    Scalar esm_omega_p_value = 1.0;
    Scalar busted_escape_lrt = 0.0;
    Scalar busted_escape_p_value = 1.0;
    bool busted_has_positive_selection = false;
    std::array<Scalar, 4> busted_class_omegas = {0.1, 0.8, 1.0, 1.0};
    std::array<Scalar, 4> busted_class_weights = {0.5, 0.4, 0.1, 0.0};
};

struct GeneWideSelectionSummary {
    // Decision 2: BUSTED-E (Alignment-Marginalized 3-class ω mixture + Dedicated Error-Sink Class ω_err)
    std::array<Scalar, 3> omega_classes = {0.1, 0.8, 1.5};
    std::array<Scalar, 3> omega_weights = {0.7, 0.25, 0.05};
    Scalar error_sink_omega = 50.0;
    Scalar error_sink_weight = 0.0;
    Scalar unconstrained_log_l = 0.0;
    Scalar null_log_l = 0.0;
    Scalar sink_null_log_l_gain = 0.0; // Null lnL with the error sink minus without it
    Scalar busted_lrt = 0.0;
    Scalar busted_p_value = 1.0;
    bool has_gene_wide_positive_selection = false;
};

struct CharacterizeResult {
    // Metadata
    std::string genetic_code_name = "Universal";
    std::string input_mode = "aligned"; // "unaligned" or "aligned"
    std::string tree_source = "de_novo_inferred"; // "de_novo_inferred", "user_supplied", or "embedded_in_alignment"
    Scalar p_value_threshold = 0.10;
    Scalar fdr_threshold = 0.10;

    // Stage I: Co-Estimated Alignment, Tree, Network & Objective Quality
    JointAlignResult joint_align;
    JointAlignEngine::AlignmentObjectiveEvaluation alignment_objective;
    std::vector<RecombinationBridgeSegment> recombination_segments;

    // Stage II: Compositional Drift & Auto-Rooting Audit
    GeneticCodeStage0Audit genetic_code_audit;
    CompositionTestResult composition_test;
    bool directional_drift_active = false;
    std::string chosen_root_branch;
    Scalar chosen_root_weight = 0.0;

    // Stage III: Unified Gene, Clade, Branch, Domain & Site Selection Atlas
    GeneWideSelectionSummary gene_wide;
    CladeMacroRegimeSummary clade_macro_regime;
    std::vector<SpatialDomainSegment> spatial_domains;
    std::vector<SynonymousConstraintIsland> synonymous_islands;
    MutationalContextAlert mutational_context_alert;
    std::vector<CoevolutionSitePair> coevolution_pairs;
    std::vector<BranchEvolutionaryProfile> branch_profiles;
    std::vector<UnifiedSiteAtlasEntry> site_atlas;
    std::vector<int> node_ancestral_codons; // Empirical Bayes MAP sense codon [nid * C + c]

    // Counts
    size_t sites_pervasive_diversifying = 0;
    size_t sites_pervasive_purifying = 0;
    size_t sites_episodic_diversifying = 0;
    size_t sites_regime_differential = 0;
    size_t sites_oligo_balancing = 0;
    size_t sites_property_constrained_or_shifting = 0; // Toggle / Convergent / Focused Exchange sites
    size_t sites_simes_fdr_significant = 0;
    size_t sites_simes_diversifying = 0;
    size_t sites_simes_purifying = 0;
    size_t branches_episodic_diversifying = 0;
    size_t branches_episodic_diversifying_holm = 0;
    size_t branches_intensified = 0;
    size_t branches_relaxed = 0;
    size_t branches_loss_of_constraint = 0;
    size_t branches_verified_pseudogene = 0;
    size_t branches_dispersed_core_relaxation = 0;
    size_t branches_localized_assembly_alert = 0;
    size_t coevolution_pairs_total_q10 = 0;
    size_t coevolution_pairs_total_q20 = 0;

    std::shared_ptr<const core::HierarchicalComponentMeta> hierarchical_meta;
    nlohmann::json horizon_bubbles_json = nlohmann::json::array();

    bool esm_enabled = false;
    CharacterizeESMBaseline esm_baseline;
    size_t sites_esm_pervasive_diversifying = 0;
    size_t sites_esm_hyper_purifying = 0;
    size_t sites_esm_episodic_diversifying = 0;
    size_t sites_esm_simes_fdr_significant = 0;
    size_t sites_mg94_purified_by_esm = 0;
    size_t sites_esm_cryptic_unmasked = 0;

    double runtime_seconds = 0.0;
};

class CharacterizeEngine {
public:
    CharacterizeSettings settings;

    explicit CharacterizeEngine(CharacterizeSettings s = CharacterizeSettings{})
        : settings(std::move(s)) {}

    // Benjamini-Hochberg step-up FDR q-values from a vector of raw p-values
    static std::vector<Scalar> compute_bh_q_values(const std::vector<Scalar>& p_vals) {
        size_t M = p_vals.size();
        std::vector<Scalar> q_vals(M, 1.0);
        if (M == 0) return q_vals;

        std::vector<Scalar> clean_p(M, 1.0);
        for (size_t i = 0; i < M; ++i) {
            clean_p[i] = std::isfinite(p_vals[i]) ? std::clamp<Scalar>(p_vals[i], 0.0, 1.0) : Scalar(1.0);
        }

        std::vector<size_t> order(M);
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
            return clean_p[a] < clean_p[b];
        });

        Scalar running_min = 1.0;
        for (size_t idx = M; idx-- > 0;) {
            size_t orig = order[idx];
            Scalar p = clean_p[orig];
            Scalar q = (p * static_cast<Scalar>(M)) / static_cast<Scalar>(idx + 1);
            running_min = std::min(running_min, q);
            q_vals[orig] = std::min<Scalar>(1.0, running_min);
        }
        return q_vals;
    }

    // Simes (1986) combined p-value across a family of K test p-values at a single site
    static Scalar compute_simes_p_value(std::vector<Scalar> p_family) {
        if (p_family.empty()) return 1.0;
        for (Scalar& p : p_family) {
            p = std::isfinite(p) ? std::clamp<Scalar>(p, 0.0, 1.0) : Scalar(1.0);
        }
        std::sort(p_family.begin(), p_family.end());
        size_t K = p_family.size();
        Scalar best = 1.0;
        for (size_t j = 0; j < K; ++j) {
            Scalar cand = (static_cast<Scalar>(K) * p_family[j])
                        / static_cast<Scalar>(j + 1);
            best = std::min(best, cand);
        }
        return std::min<Scalar>(1.0, best);
    }

    CharacterizeResult run_from_unaligned_file(
        const std::string& filepath,
        std::shared_ptr<const GeneticCode> gcode = nullptr
    ) {
        if (!gcode) gcode = GeneticCode::universal();
        auto seqs = JointAlignEngine::load_unaligned_fasta(filepath, gcode);
        return run_from_unaligned(seqs, gcode);
    }

    static bool tree_has_model_tags(const Tree& t) {
        for (const auto& nd : t.nodes) {
            if (nd.id != t.root_id && !nd.model_tag.empty()) return true;
        }
        return false;
    }

    static void transfer_model_tags(const Tree& src, Tree& dst, const Alignment& aln) {
        if (src.nodes.empty() || dst.nodes.empty()) return;
        bool direct_match = (dst.nodes.size() == src.nodes.size() && dst.root_id == src.root_id);
        if (direct_match) {
            for (size_t i = 0; i < src.nodes.size(); ++i) {
                if (dst.nodes[i].name != src.nodes[i].name ||
                    dst.nodes[i].is_leaf != src.nodes[i].is_leaf) {
                    direct_match = false;
                    break;
                }
            }
        }
        if (direct_match) {
            for (size_t i = 0; i < src.nodes.size(); ++i) {
                dst.nodes[i].model_tag = src.nodes[i].model_tag;
            }
            return;
        }
        const size_t N = aln.num_taxa;
        if (N == 0) return;
        std::vector<uint64_t> z_tax(N, 0ULL);
        uint64_t all_xor = 0ULL;
        for (size_t t = 0; t < N; ++t) {
            uint64_t z = static_cast<uint64_t>(t + 1) * 0x9E3779B97F4A7C15ULL;
            z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
            z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
            z_tax[t] = z ^ (z >> 31);
            all_xor ^= z_tax[t];
        }
        auto build_hashes = [&](const Tree& t_in,
                                std::vector<uint64_t>& out_h,
                                std::vector<size_t>& out_sz) {
            Tree t_tmp = t_in;
            t_tmp.compute_post_order();
            auto l2t = LikelihoodEngine::build_leaf_to_taxon_map(t_tmp, aln);
            out_h.assign(t_tmp.num_nodes(), 0ULL);
            out_sz.assign(t_tmp.num_nodes(), 0);
            for (int32_t nid : t_tmp.post_order) {
                if (nid < 0 || static_cast<size_t>(nid) >= t_tmp.num_nodes()) continue;
                if (t_tmp.nodes[nid].is_leaf) {
                    if (static_cast<size_t>(nid) < l2t.size() && l2t[nid] < N) {
                        out_h[nid] = z_tax[l2t[nid]];
                        out_sz[nid] = 1;
                    }
                } else {
                    for (int32_t ch : t_tmp.nodes[nid].children) {
                        if (ch >= 0 && static_cast<size_t>(ch) < out_h.size()) {
                            out_h[nid] ^= out_h[ch];
                            out_sz[nid] += out_sz[ch];
                        }
                    }
                }
            }
        };
        std::vector<uint64_t> src_h, dst_h;
        std::vector<size_t> src_sz, dst_sz;
        build_hashes(src, src_h, src_sz);
        build_hashes(dst, dst_h, dst_sz);

        std::unordered_map<uint64_t, std::vector<size_t>> src_by_h;
        src_by_h.reserve(src.num_nodes() * 2);
        for (size_t sid = 0; sid < src.num_nodes(); ++sid) {
            if (static_cast<int32_t>(sid) == src.root_id || src_sz[sid] == 0) continue;
            src_by_h[src_h[sid]].push_back(sid);
        }
        for (size_t did = 0; did < dst.num_nodes(); ++did) {
            if (static_cast<int32_t>(did) == dst.root_id || dst_sz[did] == 0) continue;
            const bool dst_is_leaf = dst.nodes[did].is_leaf;
            const uint64_t h_dir = dst_h[did];
            const uint64_t h_cmp = all_xor ^ h_dir;
            const size_t sz_dir = dst_sz[did];
            const size_t sz_cmp = (N >= sz_dir) ? (N - sz_dir) : 0;
            size_t best_sid = src.num_nodes();
            bool best_has_tag = false;
            auto check_key = [&](uint64_t hk, size_t req_sz, bool require_internal) {
                auto it = src_by_h.find(hk);
                if (it == src_by_h.end()) return;
                for (size_t sid : it->second) {
                    if (src_sz[sid] != req_sz) continue;
                    if (dst_is_leaf) {
                        if (!src.nodes[sid].is_leaf || src.nodes[sid].name != dst.nodes[did].name) continue;
                    } else if (require_internal && src.nodes[sid].is_leaf) {
                        continue;
                    }
                    const bool has_tag = !src.nodes[sid].model_tag.empty();
                    if (best_sid == src.num_nodes() ||
                        (has_tag && !best_has_tag) ||
                        (has_tag == best_has_tag && sid < best_sid)) {
                        best_sid = sid;
                        best_has_tag = has_tag;
                    }
                }
            };
            check_key(h_dir, sz_dir, !dst_is_leaf);
            if (!dst_is_leaf) check_key(h_cmp, sz_cmp, true);
            if (best_sid < src.num_nodes() && best_has_tag) {
                dst.nodes[did].model_tag = src.nodes[best_sid].model_tag;
            }
        }
    }

    CharacterizeResult run_from_unaligned(
        const std::vector<Sequence>& unaligned_seqs,
        std::shared_ptr<const GeneticCode> gcode = nullptr,
        std::optional<Tree> input_tree = std::nullopt
    ) {
        auto t0 = std::chrono::steady_clock::now();
        if (!gcode) gcode = GeneticCode::universal();
        (void)Tree::normalize_internal_label_mode(settings.internal_nodes_mode);
        if (!settings.label_map_file.empty()) {
            (void)Tree::parse_label_map_file(settings.label_map_file);
        }

        std::optional<Tree> original_tagged_tree;
        bool has_user_partition = (!settings.foreground_tag.empty() || !settings.label_map_file.empty());
        if (input_tree.has_value() && tree_has_model_tags(*input_tree)) {
            has_user_partition = true;
            original_tagged_tree = *input_tree;
        }

        std::vector<std::pair<std::string, std::string>> gc_raw_pairs;
        gc_raw_pairs.reserve(unaligned_seqs.size());
        for (const auto& sq : unaligned_seqs) gc_raw_pairs.emplace_back(sq.name, sq.raw_seq);
        auto gc_audit = CodeScanAnalyzer::run_stage0_genetic_code_audit(
            gc_raw_pairs, gcode, input_tree, settings.auto_genetic_code);
        if (gc_audit.auto_switched) {
            gcode = GeneticCode::from_name(gc_audit.active_code);
            settings.genetic_code_name = gcode->name;
        }

        JointAlignSettings jas;
        jas.p_value_threshold = settings.p_value_threshold;
        jas.enable_coupled_topology_search = settings.enable_coupled_spr &&
            (!has_user_partition || settings.force_spr_on_tagged_tree);
        jas.keep_pseudogenes = settings.keep_pseudogenes;
        jas.max_msa_expansion_ratio = settings.max_msa_expansion_ratio;
        jas.min_homology_z = settings.min_homology_z;
        jas.min_cohort_median_z = settings.min_cohort_median_z;
        jas.min_edge_aa_identity = settings.min_edge_aa_identity;
        jas.divergent_homology_mode = settings.divergent_homology_mode;
        jas.run_marginalized_fel = true;
        jas.emit_poa_and_stockholm = settings.emit_alignment_exports;
        jas.quiet = settings.quiet;

        JointAlignEngine jae(jas);
        auto ja_res = jae.run_from_unaligned(unaligned_seqs, gcode, input_tree);
        if (original_tagged_tree.has_value()) {
            transfer_model_tags(*original_tagged_tree, ja_res.optimized_tree, ja_res.map_alignment);
        }

        auto res = run_unified_tensor_characterization(std::move(ja_res));
        res.genetic_code_audit = std::move(gc_audit);
        res.input_mode = "unaligned";
        res.tree_source = input_tree.has_value() ? "user_supplied" : "de_novo_inferred";
        res.genetic_code_name = gcode->name.empty() ? settings.genetic_code_name : gcode->name;
        settings.genetic_code_name = res.genetic_code_name;
        res.p_value_threshold = settings.p_value_threshold;
        res.fdr_threshold = settings.fdr_threshold;
        auto t1 = std::chrono::steady_clock::now();
        res.runtime_seconds = std::chrono::duration<double>(t1 - t0).count();
        return res;
    }

    CharacterizeResult run_from_alignment(
        const Alignment& input_aln,
        std::optional<Tree> input_tree = std::nullopt
    ) {
        auto t0 = std::chrono::steady_clock::now();
        (void)Tree::normalize_internal_label_mode(settings.internal_nodes_mode);
        if (!settings.label_map_file.empty()) {
            (void)Tree::parse_label_map_file(settings.label_map_file);
        }

        std::optional<Tree> original_tagged_tree;
        bool has_user_partition = (!settings.foreground_tag.empty() || !settings.label_map_file.empty());
        if (input_tree.has_value()) {
            if (tree_has_model_tags(*input_tree)) {
                has_user_partition = true;
                original_tagged_tree = *input_tree;
            }
        } else if (!input_aln.embedded_tree_newick.empty()) {
            try {
                Tree emb = Tree::from_newick(input_aln.embedded_tree_newick);
                if (tree_has_model_tags(emb)) {
                    has_user_partition = true;
                    original_tagged_tree = std::move(emb);
                }
            } catch (...) {}
        }

        JointAlignSettings jas;
        jas.p_value_threshold = settings.p_value_threshold;
        jas.enable_coupled_topology_search = settings.enable_coupled_spr &&
            (!has_user_partition || settings.force_spr_on_tagged_tree);
        jas.keep_pseudogenes = settings.keep_pseudogenes;
        jas.max_msa_expansion_ratio = settings.max_msa_expansion_ratio;
        jas.min_homology_z = settings.min_homology_z;
        jas.min_cohort_median_z = settings.min_cohort_median_z;
        jas.min_edge_aa_identity = settings.min_edge_aa_identity;
        jas.divergent_homology_mode = settings.divergent_homology_mode;
        if (input_aln.hierarchical_meta != nullptr) {
            jas.skip_window_realignment = true;
            jas.enable_coupled_topology_search = false;
        }
        if (input_tree.has_value() && !jas.enable_coupled_topology_search) {
            jas.em_iterations = 1;
        }
        jas.run_marginalized_fel = true;
        jas.emit_poa_and_stockholm = settings.emit_alignment_exports;
        jas.quiet = settings.quiet;

        std::vector<std::pair<std::string, std::string>> gc_raw_pairs;
        gc_raw_pairs.reserve(input_aln.sequences.size());
        for (const auto& sq : input_aln.sequences) gc_raw_pairs.emplace_back(sq.name, sq.raw_seq);
        auto base_gc = input_aln.code ? input_aln.code : GeneticCode::from_name(settings.genetic_code_name);
        auto gc_audit = CodeScanAnalyzer::run_stage0_genetic_code_audit(
            gc_raw_pairs, base_gc, input_tree, settings.auto_genetic_code);
        Alignment switched_aln;
        if (gc_audit.auto_switched) {
            auto active_gc = GeneticCode::from_name(gc_audit.active_code);
            switched_aln = input_aln;
            switched_aln.finalize(active_gc);
            settings.genetic_code_name = active_gc->name;
        }
        const Alignment& active_aln = gc_audit.auto_switched ? switched_aln : input_aln;

        const Alignment* jae_aln_ptr = &active_aln;
        Alignment sliced_core_aln;
        if (active_aln.hierarchical_meta != nullptr &&
            active_aln.hierarchical_meta->site_scales.size() == active_aln.num_codons) {
            const auto& hm = *active_aln.hierarchical_meta;
            std::vector<size_t> core_sites;
            core_sites.reserve(active_aln.num_codons);
            for (size_t s = 0; s < active_aln.num_codons; ++s) {
                if (hm.site_scales[s] == core::ColumnScale::GlobalFine) {
                    core_sites.push_back(s);
                }
            }
            if (core_sites.size() >= 20 && core_sites.size() < active_aln.num_codons) {
                auto core_meta = std::make_shared<core::HierarchicalComponentMeta>(hm);
                core_meta->orig_col_map.clear();
                core_meta->site_scales.clear();
                core_meta->site_owner_nodes.clear();
                core_meta->site_owner_labels.clear();
                core_meta->site_owner_leaves.clear();
                std::vector<std::string> rows(active_aln.num_taxa);
                for (auto& r : rows) r.reserve(core_sites.size() * 3);
                std::vector<Scalar> core_pp;
                core_pp.reserve(core_sites.size());

                for (size_t s : core_sites) {
                    for (size_t t = 0; t < active_aln.num_taxa; ++t) {
                        const auto& rs = active_aln.sequences[t].raw_seq;
                        if (3 * s + 3 <= rs.size()) {
                            rows[t].append(rs, 3 * s, 3);
                        } else {
                            rows[t].append("---");
                        }
                    }
                    core_pp.push_back(
                        (s < active_aln.site_homology_posteriors.size())
                            ? active_aln.site_homology_posteriors[s] : 1.0);
                    if (s < hm.orig_col_map.size()) core_meta->orig_col_map.push_back(hm.orig_col_map[s]);
                    core_meta->site_scales.push_back(hm.site_scales[s]);
                    if (s < hm.site_owner_nodes.size()) core_meta->site_owner_nodes.push_back(hm.site_owner_nodes[s]);
                    if (s < hm.site_owner_labels.size()) core_meta->site_owner_labels.push_back(hm.site_owner_labels[s]);
                    if (s < hm.site_owner_leaves.size()) core_meta->site_owner_leaves.push_back(hm.site_owner_leaves[s]);
                }
                for (size_t t = 0; t < active_aln.num_taxa; ++t) {
                    sliced_core_aln.add_sequence(active_aln.sequences[t].name, std::move(rows[t]));
                }
                sliced_core_aln.embedded_tree_newick = active_aln.embedded_tree_newick;
                sliced_core_aln.site_homology_posteriors = std::move(core_pp);
                sliced_core_aln.hierarchical_meta = std::move(core_meta);
                sliced_core_aln.finalize(active_aln.code);
                jae_aln_ptr = &sliced_core_aln;
            }
        }

        JointAlignEngine jae(jas);
        auto ja_res = jae.run(*jae_aln_ptr, input_tree);
        if (original_tagged_tree.has_value()) {
            transfer_model_tags(*original_tagged_tree, ja_res.optimized_tree, ja_res.map_alignment);
        }

        auto res = run_unified_tensor_characterization(std::move(ja_res));
        res.genetic_code_audit = std::move(gc_audit);
        if (active_aln.hierarchical_meta != nullptr) {
            res.hierarchical_meta = active_aln.hierarchical_meta;
            auto bres = HorizonBubbleAnalyzer::analyze(
                *active_aln.hierarchical_meta, active_aln.code.get());
            res.horizon_bubbles_json = HorizonBubbleAnalyzer::to_json(bres);
        }
        res.input_mode = "aligned";
        if (input_tree.has_value()) {
            res.tree_source = "user_supplied";
        } else if (!active_aln.embedded_tree_newick.empty()) {
            res.tree_source = "embedded_in_alignment";
        } else {
            res.tree_source = "de_novo_inferred";
        }
        res.genetic_code_name = (active_aln.code && !active_aln.code->name.empty())
                              ? active_aln.code->name : settings.genetic_code_name;
        settings.genetic_code_name = res.genetic_code_name;
        res.p_value_threshold = settings.p_value_threshold;
        res.fdr_threshold = settings.fdr_threshold;
        auto t1 = std::chrono::steady_clock::now();
        res.runtime_seconds = std::chrono::duration<double>(t1 - t0).count();
        return res;
    }

    static std::string to_json(const CharacterizeResult& res) {
        using json = nlohmann::json;
        auto finite_vec = [](const auto& vec) {
            json arr = json::array();
            for (const auto& v : vec) {
                arr.push_back(finite_or_null(static_cast<double>(v)));
            }
            return arr;
        };

        json j;
        j["$schema"] = "https://hyphy.org/schemas/v3/characterize.v3.schema.json";
        j["schema_version"] = "3.0.0";
        j["software"] = software_block();
        {
            Provenance auto_prov;
            auto_prov.invocation.cli_command = "hyphy3 characterize";
            auto_prov.invocation.working_directory = Provenance::get_cwd();
            auto_prov.execution.start_time = Provenance::current_iso8601();
            auto_prov.execution.end_time = auto_prov.execution.start_time;
            auto_prov.execution.wall_time_seconds = std::isfinite(res.runtime_seconds) ? res.runtime_seconds : 0.0;
#ifdef _OPENMP
            auto_prov.execution.cpu_threads = std::max(1, omp_get_max_threads());
#else
            auto_prov.execution.cpu_threads = 1;
#endif
            auto_prov.execution.hostname = Provenance::get_hostname();
            auto_prov.execution.os = Provenance::detect_os();
            auto_prov.execution.compiler = Provenance::detect_compiler();
            j["provenance"] = auto_prov.to_json();
        }
        j["analysis"] = {
            {"id", "characterize"},
            {"name", "HyPhy 3 One-Button Evolutionary Characterization"},
            {"version", "3.0.0"},
            {"schema_version", "3.0.0"},
            {"genetic_code", res.genetic_code_name},
            {"input_mode", res.input_mode},
            {"tree_source", res.tree_source},
            {"p_value_threshold", finite_or_null(res.p_value_threshold)},
            {"fdr_threshold", finite_or_null(res.fdr_threshold)},
            {"runtime_seconds", finite_or_null(res.runtime_seconds)}
        };

        const auto& adm = res.joint_align.admission_report;
        json adm_entries = json::array();
        for (const auto& e : adm.entries) {
            adm_entries.push_back({
                {"name", e.name},
                {"status", e.status},
                {"reason", e.reason},
                {"frame_offset", e.frame_offset},
                {"reverse_complemented", e.reverse_complemented},
                {"raw_nt_length", e.raw_nt_length},
                {"codon_length", e.codon_length},
                {"internal_stops_frame0", e.internal_stops_frame0},
                {"repaired_frameshifts", e.repaired_frameshifts},
                {"masked_internal_stops", e.masked_internal_stops},
                {"max_homology_z", finite_or_null(e.max_homology_z)},
                {"max_aa_identity", finite_or_null(e.max_aa_identity)}
            });
        }
        j["input_admission_audit"] = {
            {"total_input_sequences", adm.total_input_sequences},
            {"admitted_sequences", adm.admitted_sequences},
            {"rescued_frame_or_strand", adm.rescued_frame_or_strand},
            {"quarantined_sequences", adm.quarantined_sequences},
            {"keep_pseudogenes", adm.keep_pseudogenes},
            {"max_msa_expansion_ratio", finite_or_null(adm.max_msa_expansion_ratio)},
            {"msa_expansion_ratio", finite_or_null(adm.msa_expansion_ratio)},
            {"median_pairwise_z", finite_or_null(adm.median_pairwise_z)},
            {"median_aa_identity", finite_or_null(adm.median_aa_identity)},
            {"taxa", adm_entries}
        };

        j["alignment_and_network"] = {
            {"num_taxa", res.joint_align.map_alignment.num_taxa},
            {"num_codons", res.joint_align.map_alignment.num_codons},
            {"total_gap_codons", res.alignment_objective.total_gap_codons},
            {"mg94_sub_log_l", finite_or_null(res.alignment_objective.mg94_sub_log_l)},
            {"branch_indel_events", res.alignment_objective.branch_indel_events},
            {"branch_indel_codons", res.alignment_objective.branch_indel_codons},
            {"branch_indel_log_l", finite_or_null(res.alignment_objective.branch_indel_log_l)},
            {"option1_joint_log_l", finite_or_null(res.alignment_objective.joint_log_l)},
            {"option3_loto_cv_log_l", finite_or_null(res.alignment_objective.loto_cv_log_l)},
            {"option5_mean_column_posterior", finite_or_null(res.alignment_objective.mean_column_posterior)},
            {"option5_min_column_posterior", finite_or_null(res.alignment_objective.min_column_posterior)},
            {"coupled_spr_moves_accepted", res.joint_align.total_coupled_moves_accepted},
            {"wheatstone_bridges", res.joint_align.ohmic_network.bridges.size()},
            {"polytomy_busbars", res.joint_align.ohmic_network.num_collapsed_polytomies},
            {"tree_newick", res.joint_align.optimized_tree.to_newick()},
            {"extended_newick", res.joint_align.extended_newick}
        };

        json bridges_arr = json::array();
        for (const auto& br : res.recombination_segments) {
            bridges_arr.push_back({
                {"clade_u", br.clade_u_name},
                {"target_v", br.target_v_name},
                {"conductance", finite_or_null(br.bridge_conductance)},
                {"peak_start_codon", br.peak_start_codon + 1},
                {"peak_end_codon", br.peak_end_codon + 1},
                {"segment_delta_log_l", finite_or_null(br.segment_delta_log_l)},
                {"network_bridges_total", br.network_bridges_total},
                {"proposals_tested_bonferroni_m", br.proposals_tested_bonferroni_m},
                {"permutation_replicates_b", br.permutation_replicates_b},
                {"permutation_exceedances", br.permutation_exceedances},
                {"p_value_raw", finite_or_null(br.raw_p_value)},
                {"p_value", finite_or_null(br.p_value)},
                {"routed_to_spr_tree", br.routed_to_spr_tree}
            });
        }
        j["recombination_bridges"] = bridges_arr;

        j["genetic_code_audit"] = {
            {"evaluated", res.genetic_code_audit.evaluated},
            {"conflict_detected", res.genetic_code_audit.conflict_detected},
            {"auto_switched", res.genetic_code_audit.auto_switched},
            {"requested_code", res.genetic_code_audit.requested_code},
            {"active_code", res.genetic_code_audit.active_code},
            {"recommended_code", res.genetic_code_audit.recommended_code},
            {"internal_base_stops", res.genetic_code_audit.internal_base_stops},
            {"taxa_with_internal_base_stops", res.genetic_code_audit.taxa_with_internal_base_stops},
            {"base_m0_log_l", finite_or_null(res.genetic_code_audit.base_m0_log_l)},
            {"best_m0_log_l", finite_or_null(res.genetic_code_audit.best_m0_log_l)},
            {"delta_log_l", finite_or_null(res.genetic_code_audit.delta_log_l)},
            {"delta_bic", finite_or_null(res.genetic_code_audit.delta_bic)},
            {"warning", res.genetic_code_audit.warning}
        };

        j["compositional_audit"] = {
            {"is_heterogeneous", res.composition_test.is_heterogeneous},
            {"chi2_overall", finite_or_null(res.composition_test.chi2_overall)},
            {"p_value_overall", finite_or_null(res.composition_test.p_value_overall)},
            {"chi2_cp3", finite_or_null(res.composition_test.chi2_cp3)},
            {"p_value_cp3", finite_or_null(res.composition_test.p_value_cp3)},
            {"directional_drift_active", res.directional_drift_active},
            {"chosen_root_branch", res.chosen_root_branch},
            {"chosen_root_weight", finite_or_null(res.chosen_root_weight)}
        };

        j["gene_wide_selection"] = {
            {"omega_classes", finite_vec(res.gene_wide.omega_classes)},
            {"omega_weights", finite_vec(res.gene_wide.omega_weights)},
            {"error_sink_omega", finite_or_null(res.gene_wide.error_sink_omega)},
            {"error_sink_weight", finite_or_null(res.gene_wide.error_sink_weight)},
            {"unconstrained_log_l", finite_or_null(res.gene_wide.unconstrained_log_l)},
            {"null_log_l", finite_or_null(res.gene_wide.null_log_l)},
            {"lrt", finite_or_null(res.gene_wide.busted_lrt)},
            {"p_value", finite_or_null(res.gene_wide.busted_p_value)},
            {"has_positive_selection", res.gene_wide.has_gene_wide_positive_selection}
        };

        json rg_arr = json::array();
        for (const auto& rg : res.clade_macro_regime.regime_groups) {
            rg_arr.push_back({
                {"name", rg.name},
                {"num_branches", rg.num_branches},
                {"relax_k", finite_or_null(rg.relax_k)},
                {"relax_lrt", finite_or_null(rg.relax_lrt)},
                {"relax_p_value", finite_or_null(rg.relax_p_value)},
                {"relax_call", rg.relax_call}
            });
        }
        json dfits_arr = json::array();
        for (const auto& df : res.clade_macro_regime.domain_fits) {
            dfits_arr.push_back({
                {"name", df.name},
                {"range_1based", df.range_1based},
                {"num_codons", df.num_codons},
                {"k", finite_or_null(df.k)},
                {"log_l_null", finite_or_null(df.log_l_null)},
                {"log_l_alt", finite_or_null(df.log_l_alt)},
                {"lrt", finite_or_null(df.lrt)},
                {"p_value", finite_or_null(df.p_value)},
                {"holm_p_value", finite_or_null(df.holm_p_value)},
                {"call", df.call},
                {"mean_test_coverage", finite_or_null(df.mean_test_coverage)},
                {"mean_reference_coverage", finite_or_null(df.mean_reference_coverage)},
                {"test_to_ref_coverage_ratio", finite_or_null(df.test_to_ref_coverage_ratio)},
                {"truncation_flag", df.truncation_flag}
            });
        }
        j["clade_macro_regime"] = {
            {"triggered", res.clade_macro_regime.triggered},
            {"partition_source", res.clade_macro_regime.partition_source},
            {"test_regime_label", res.clade_macro_regime.test_regime_label},
            {"reference_regime_label", res.clade_macro_regime.reference_regime_label},
            {"num_test_branches", res.clade_macro_regime.num_test_branches},
            {"num_reference_branches", res.clade_macro_regime.num_reference_branches},
            {"clade_relax_k", finite_or_null(res.clade_macro_regime.clade_relax_k)},
            {"clade_relax_lrt", finite_or_null(res.clade_macro_regime.clade_relax_lrt)},
            {"clade_relax_delta_bic", finite_or_null(res.clade_macro_regime.clade_relax_delta_bic)},
            {"clade_relax_p_value", finite_or_null(res.clade_macro_regime.clade_relax_p_value)},
            {"clade_relax_call", res.clade_macro_regime.clade_relax_call},
            {"contrast_fel_differing_sites", res.clade_macro_regime.contrast_fel_differing_sites},
            {"regime_groups", rg_arr},
            {"domain_relax_enabled", res.clade_macro_regime.domain_relax_enabled},
            {"domain_omega_mode", res.clade_macro_regime.domain_omega_mode},
            {"domain_heterogeneity_lrt", finite_or_null(res.clade_macro_regime.domain_heterogeneity_lrt)},
            {"domain_heterogeneity_p_value", finite_or_null(res.clade_macro_regime.domain_heterogeneity_p_value)},
            {"domains_decoupled", res.clade_macro_regime.domains_decoupled},
            {"domain_fits", dfits_arr}
        };

        json dom_arr = json::array();
        for (const auto& d : res.spatial_domains) {
            dom_arr.push_back({
                {"start_codon", d.start_codon + 1},
                {"end_codon", d.end_codon + 1},
                {"domain_type", d.domain_type},
                {"mean_alpha", finite_or_null(d.mean_alpha)},
                {"mean_beta", finite_or_null(d.mean_beta)},
                {"mean_omega", finite_or_null(d.mean_omega)},
                {"mean_gap_fraction", finite_or_null(d.mean_gap_fraction)},
                {"mean_n_eff", finite_or_null(d.mean_n_eff)}
            });
        }
        j["spatial_domains"] = dom_arr;

        json isl_arr = json::array();
        for (const auto& isl : res.synonymous_islands) {
            isl_arr.push_back({
                {"start_codon", isl.start_codon + 1},
                {"end_codon", isl.end_codon + 1},
                {"mean_alpha", finite_or_null(isl.mean_alpha)},
                {"gene_mean_alpha", finite_or_null(isl.gene_mean_alpha)},
                {"suppression_ratio", finite_or_null(isl.suppression_ratio)},
                {"z_score", finite_or_null(isl.z_score)},
                {"p_value", finite_or_null(isl.p_value)},
                {"mechanism_call", isl.mechanism_call},
                {"best_alt_frame", isl.best_alt_frame},
                {"rho_rna", finite_or_null(isl.rho_rna)},
                {"omega_alt", finite_or_null(isl.omega_alt)},
                {"alt_stop_free_fraction", finite_or_null(isl.alt_stop_free_fraction)},
                {"dll_rna_vs_f0", finite_or_null(isl.dll_rna_vs_f0)},
                {"dll_dual_vs_rna", finite_or_null(isl.dll_dual_vs_rna)},
                {"dll_dual_vs_stopfree", finite_or_null(isl.dll_dual_vs_stopfree)}
            });
        }
        j["synonymous_constraint_islands"] = isl_arr;

        j["mutational_context_alert"] = {
            {"triggered", res.mutational_context_alert.triggered},
            {"num_selected_sites_evaluated", res.mutational_context_alert.num_selected_sites_evaluated},
            {"cpg_driven_selected_sites", res.mutational_context_alert.cpg_driven_selected_sites},
            {"apobec_driven_selected_sites", res.mutational_context_alert.apobec_driven_selected_sites},
            {"cpg_enrichment_fold", finite_or_null(res.mutational_context_alert.cpg_enrichment_fold)},
            {"cpg_fisher_p", finite_or_null(res.mutational_context_alert.cpg_fisher_p)},
            {"flagged_cpg_sites", res.mutational_context_alert.flagged_cpg_sites},
            {"flagged_apobec_sites", res.mutational_context_alert.flagged_apobec_sites},
            {"alert_summary", res.mutational_context_alert.alert_summary}
        };

        json coev_arr = json::array();
        for (const auto& cp : res.coevolution_pairs) {
            json cj = {
                {"site_i", cp.site_i + 1},
                {"site_j", cp.site_j + 1},
                {"shared_branches", finite_or_null(cp.shared_branches)},
                {"expected_shared", finite_or_null(cp.expected_shared)},
                {"cosine_similarity", finite_or_null(cp.cosine_similarity)},
                {"p_value", finite_or_null(cp.p_value)},
                {"bh_q_value", finite_or_null(cp.bh_q_value)},
                {"top_co_mutating_branches", cp.top_co_mutating_branches}
            };
            if (cp.j_frobenius.has_value()) {
                cj["j_frobenius"] = finite_or_null(*cp.j_frobenius);
                cj["j_ref_pair"] = finite_or_null(cp.j_ref_pair.value_or(0.0));
                cj["esm2_contact_prob"] = finite_or_null(cp.esm2_contact_prob.value_or(0.0));
                cj["top_favorable_pairs"] = cp.top_favorable_pairs;
                cj["top_clash_pairs"] = cp.top_clash_pairs;
            }
            coev_arr.push_back(std::move(cj));
        }
        j["coevolution_pairs"] = coev_arr;

        json br_arr = json::array();
        for (const auto& bp : res.branch_profiles) {
            br_arr.push_back({
                {"branch_name", bp.branch_name},
                {"model_tag", bp.model_tag},
                {"is_leaf", bp.is_leaf},
                {"branch_length_subs", finite_or_null(bp.branch_length_subs)},
                {"synonymous_subs_per_site", finite_or_null(bp.synonymous_subs_per_site)},
                {"nonsynonymous_subs_per_site", finite_or_null(bp.nonsynonymous_subs_per_site)},
                {"compositional_regime", bp.compositional_regime},
                {"directional_weights", finite_vec(bp.directional_weights)},
                {"gc_cp3", finite_or_null(bp.gc_cp3)},
                {"macro_regime", bp.macro_regime},
                {"omega_bg", finite_or_null(bp.omega_bg)},
                {"omega_plus", finite_or_null(bp.omega_plus)},
                {"weight_plus", finite_or_null(bp.weight_plus)},
                {"absrel_lrt", finite_or_null(bp.absrel_lrt)},
                {"absrel_p_value", finite_or_null(bp.absrel_p_value)},
                {"absrel_holm_p", finite_or_null(bp.absrel_holm_p)},
                {"absrel_bh_q", finite_or_null(bp.absrel_bh_q)},
                {"relax_k", finite_or_null(bp.relax_k)},
                {"relax_lrt", finite_or_null(bp.relax_lrt)},
                {"relax_p_value", finite_or_null(bp.relax_p_value)},
                {"relax_bh_q", finite_or_null(bp.relax_bh_q)},
                {"relax_call", bp.relax_call},
                {"core_nonsyn_expected", finite_or_null(bp.core_nonsyn_Expected)},
                {"core_nonsyn_observed", finite_or_null(bp.core_nonsyn_Observed)},
                {"lof_bayes_factor", finite_or_null(bp.lof_bayes_factor)},
                {"lof_p_value", finite_or_null(bp.lof_p_value)},
                {"lof_flagged", bp.lof_flagged},
                {"has_frame_or_stop_disruption", bp.has_frame_or_stop_disruption},
                {"repaired_frameshifts", bp.repaired_frameshifts},
                {"masked_internal_stops", bp.masked_internal_stops},
                {"all_descendants_frame_disrupted", bp.all_descendants_frame_disrupted},
                {"constraint_anomaly_tier", bp.constraint_anomaly_tier},
                {"core_invaded_sites", bp.core_invaded_sites},
                {"episodic_site_count", bp.episodic_site_count}
            });
        }
        j["branch_profiles"] = br_arr;

        json site_arr = json::array();
        for (const auto& s : res.site_atlas) {
            json rb_obj = json::object();
            for (const auto& [r_name, r_beta] : s.regime_betas) {
                rb_obj[r_name] = finite_or_null(r_beta);
            }
            json site_obj = {
                {"site", s.site_index + 1},
                {"column_homology_posterior", finite_or_null(s.column_homology_posterior)},
                {"gap_fraction", finite_or_null(s.gap_fraction)},
                {"in_indel_window", s.in_indel_window},
                {"ensemble_paths_evaluated", s.ensemble_paths_evaluated},
                {"active_topology_label", s.active_topology_label},
                {"spatial_domain", s.spatial_domain},
                {"in_synonymous_island", s.in_synonymous_island},
                {"invariant_aa_zero_ds", s.invariant_aa_zero_ds},
                {"expected_neutral_nonsyn", finite_or_null(s.expected_neutral_nonsyn)},
                {"alpha", finite_or_null(s.alpha)},
                {"beta_pervasive", finite_or_null(s.beta_pervasive)},
                {"fel_lrt", finite_or_null(s.fel_lrt)},
                {"fel_p_value", finite_or_null(s.fel_p_value)},
                {"fel_bh_q", finite_or_null(s.fel_bh_q)},
                {"dfel_lrt", finite_or_null(s.dfel_lrt)},
                {"dfel_p_value", finite_or_null(s.dfel_p_value)},
                {"dfel_bh_q", finite_or_null(s.dfel_bh_q)},
                {"beta_minus", finite_or_null(s.beta_minus)},
                {"beta_plus", finite_or_null(s.beta_plus)},
                {"weight_plus", finite_or_null(s.weight_plus)},
                {"meme_lrt", finite_or_null(s.meme_lrt)},
                {"meme_p_value", finite_or_null(s.meme_p_value)},
                {"meme_bh_q", finite_or_null(s.meme_bh_q)},
                {"meme_polished", s.meme_polished},
                {"num_episodic_branches", s.num_episodic_branches},
                {"top_episodic_branches", s.top_episodic_branches},
                {"max_branch_ebf", finite_or_null(s.max_branch_ebf)},
                {"beta_reference", finite_or_null(s.beta_reference)},
                {"beta_test", finite_or_null(s.beta_test)},
                {"contrast_fel_lrt", finite_or_null(s.contrast_fel_lrt)},
                {"contrast_fel_p_value", finite_or_null(s.contrast_fel_p_value)},
                {"contrast_fel_bh_q", finite_or_null(s.contrast_fel_bh_q)},
                {"regime_betas", rb_obj},
                {"top_contrast", s.top_contrast},
                {"expected_nonsyn_subs", finite_or_null(s.expected_nonsyn_subs)},
                {"effective_aa_alphabet", finite_or_null(s.effective_aa_alphabet)},
                {"expected_neutral_n_eff", finite_or_null(s.expected_neutral_n_eff)},
                {"pair_concentration", finite_or_null(s.pair_concentration)},
                {"max_convergent_transitions", s.max_convergent_transitions},
                {"dominant_target_aa", std::string(1, s.dominant_target_aa)},
                {"exchangeability_stat", finite_or_null(s.exchangeability_stat)},
                {"exchangeability_raw_p_value", finite_or_null(s.exchangeability_raw_p_value)},
                {"exchangeability_p_value", finite_or_null(s.exchangeability_p_value)},
                {"exchangeability_bh_q", finite_or_null(s.exchangeability_bh_q)},
                {"exchangeability_mode", s.exchangeability_mode},
                {"key_property_driver", s.key_property_driver},
                {"toggle_active_set", s.toggle_active_set},
                {"toggle_n_aa", s.toggle_n_aa},
                {"toggle_is_1step", s.toggle_is_1step},
                {"toggle_omega_in", finite_or_null(s.toggle_omega_in)},
                {"toggle_omega_out", finite_or_null(s.toggle_omega_out)},
                {"toggle_lrt_super", finite_or_null(s.toggle_lrt_super)},
                {"toggle_p_super", finite_or_null(s.toggle_p_super)},
                {"toggle_lrt_closed", finite_or_null(s.toggle_lrt_closed)},
                {"toggle_p_closed", finite_or_null(s.toggle_p_closed)},
                {"toggle_p_joint", finite_or_null(s.toggle_p_joint)},
                {"toggle_bh_q", finite_or_null(s.toggle_bh_q)},
                {"toggle_parsimony_in", s.toggle_parsimony_in},
                {"toggle_frac_depth_shared", finite_or_null(s.toggle_frac_depth_shared)},
                {"toggle_regime", s.toggle_regime},
                {"cpg_hypermutable_context", s.cpg_hypermutable_context},
                {"apobec_motif_context", s.apobec_motif_context},
                {"rate_simes_bh_q", finite_or_null(s.rate_simes_bh_q)},
                {"simes_omnibus_div_p", finite_or_null(s.simes_omnibus_div_p)},
                {"simes_omnibus_div_q", finite_or_null(s.simes_omnibus_div_q)},
                {"simes_omnibus_p", finite_or_null(s.simes_omnibus_p)},
                {"simes_omnibus_q", finite_or_null(s.simes_omnibus_q)},
                {"purifying_p_value", finite_or_null(s.purifying_p_value)},
                {"purifying_bh_q", finite_or_null(s.purifying_bh_q)},
                {"fdr_significant", s.fdr_significant},
                {"fdr_family", s.fdr_family},
                {"classification", s.classification},
                {"artifact_eliminated", s.rigid_alignment_artifact_eliminated}
            };
            if (res.esm_enabled) {
                site_obj["expected_omega_esm"] = finite_or_null(s.expected_omega_esm);
                site_obj["esm_alpha"] = finite_or_null(s.esm_alpha);
                site_obj["esm_omega_e"] = finite_or_null(s.esm_omega_e);
                site_obj["esm_fel_lrt"] = finite_or_null(s.esm_fel_lrt);
                site_obj["esm_fel_p_value"] = finite_or_null(s.esm_fel_p_value);
                site_obj["esm_fel_p_diversifying"] = finite_or_null(s.esm_fel_p_diversifying);
                site_obj["esm_fel_bh_q"] = finite_or_null(s.esm_fel_bh_q);
                site_obj["esm_omega_minus"] = finite_or_null(s.esm_omega_minus);
                site_obj["esm_omega_plus"] = finite_or_null(s.esm_omega_plus);
                site_obj["esm_weight_plus"] = finite_or_null(s.esm_weight_plus);
                site_obj["esm_meme_lrt"] = finite_or_null(s.esm_meme_lrt);
                site_obj["esm_meme_p_value"] = finite_or_null(s.esm_meme_p_value);
                site_obj["esm_meme_bh_q"] = finite_or_null(s.esm_meme_bh_q);
                site_obj["esm_max_branch_ebf"] = finite_or_null(s.esm_max_branch_ebf);
                site_obj["esm_busted_ebf_adaptive"] = finite_or_null(s.esm_busted_ebf_adaptive);
                site_obj["esm_busted_ebf_neutral_escape"] = finite_or_null(s.esm_busted_ebf_neutral_escape);
                site_obj["esm_simes_omnibus_p"] = finite_or_null(s.esm_simes_omnibus_p);
                site_obj["esm_simes_omnibus_q"] = finite_or_null(s.esm_simes_omnibus_q);
                site_obj["esm_classification"] = s.esm_classification;
            }
            site_arr.push_back(std::move(site_obj));
        }
        j["site_atlas"] = site_arr;

        j["summary_counts"] = {
            {"sites_pervasive_diversifying", res.sites_pervasive_diversifying},
            {"sites_pervasive_purifying", res.sites_pervasive_purifying},
            {"sites_episodic_diversifying", res.sites_episodic_diversifying},
            {"sites_regime_differential", res.sites_regime_differential},
            {"sites_oligo_balancing", res.sites_oligo_balancing},
            {"sites_exchangeability_or_convergent", res.sites_property_constrained_or_shifting},
            {"sites_simes_fdr_significant", res.sites_simes_fdr_significant},
            {"sites_simes_diversifying", res.sites_simes_diversifying},
            {"sites_simes_purifying", res.sites_simes_purifying},
            {"spatial_domains_detected", res.spatial_domains.size()},
            {"synonymous_constraint_islands", res.synonymous_islands.size()},
            {"branches_episodic_diversifying", res.branches_episodic_diversifying},
            {"branches_episodic_diversifying_holm", res.branches_episodic_diversifying_holm},
            {"branches_intensified", res.branches_intensified},
            {"branches_relaxed", res.branches_relaxed},
            {"branches_loss_of_constraint", res.branches_loss_of_constraint},
            {"branches_verified_pseudogene", res.branches_verified_pseudogene},
            {"branches_dispersed_core_relaxation", res.branches_dispersed_core_relaxation},
            {"branches_localized_assembly_alert", res.branches_localized_assembly_alert},
            {"coevolution_pairs_total_q10", res.coevolution_pairs_total_q10},
            {"coevolution_pairs_total_q20", res.coevolution_pairs_total_q20},
            {"false_positive_sites_eliminated", res.joint_align.false_positive_sites_eliminated},
            {"true_positive_sites_rescued", res.joint_align.true_positive_sites_rescued}
        };

        if (res.esm_enabled) {
            j["esm_baseline"] = {
                {"model_name", res.esm_baseline.model_name},
                {"reference_mode", res.esm_baseline.reference_mode},
                {"alignment_sha256", res.esm_baseline.alignment_sha256},
                {"windowed_inference", res.esm_baseline.windowed_inference},
                {"beta_0", finite_or_null(res.esm_baseline.beta_0)},
                {"omega_0", finite_or_null(res.esm_baseline.omega_0)},
                {"expected_omega_esm", finite_or_null(res.esm_baseline.expected_omega_esm)},
                {"mg94_log_likelihood", finite_or_null(res.esm_baseline.mg94_log_l)},
                {"esm_log_likelihood", finite_or_null(res.esm_baseline.esm_log_l)},
                {"delta_log_likelihood", finite_or_null(res.esm_baseline.delta_log_l)},
                {"delta_aic", finite_or_null(res.esm_baseline.delta_aic)},
                {"esm_omega_lrt", finite_or_null(res.esm_baseline.esm_omega_lrt)},
                {"esm_omega_p_value", finite_or_null(res.esm_baseline.esm_omega_p_value)},
                {"busted_escape_lrt", finite_or_null(res.esm_baseline.busted_escape_lrt)},
                {"busted_escape_p_value", finite_or_null(res.esm_baseline.busted_escape_p_value)},
                {"busted_has_positive_selection", res.esm_baseline.busted_has_positive_selection},
                {"busted_class_omegas", sanitized_doubles(std::vector<double>(res.esm_baseline.busted_class_omegas.begin(), res.esm_baseline.busted_class_omegas.end()))},
                {"busted_class_weights", sanitized_doubles(std::vector<double>(res.esm_baseline.busted_class_weights.begin(), res.esm_baseline.busted_class_weights.end()))}
            };
            j["summary_counts"]["sites_esm_pervasive_diversifying"] = res.sites_esm_pervasive_diversifying;
            j["summary_counts"]["sites_esm_hyper_purifying"] = res.sites_esm_hyper_purifying;
            j["summary_counts"]["sites_esm_episodic_diversifying"] = res.sites_esm_episodic_diversifying;
            j["summary_counts"]["sites_esm_simes_fdr_significant"] = res.sites_esm_simes_fdr_significant;
            j["summary_counts"]["sites_mg94_purified_by_esm"] = res.sites_mg94_purified_by_esm;
            j["summary_counts"]["sites_esm_cryptic_unmasked"] = res.sites_esm_cryptic_unmasked;
        }

        if (res.hierarchical_meta != nullptr) {
            j["hierarchical"] = HorizonBubbleAnalyzer::build_hierarchical_json_block(
                *res.hierarchical_meta, true,
                res.joint_align.map_alignment.code.get(),
                &res.horizon_bubbles_json);
        }

        return j.dump(2);
    }

    // Decision 7: Optional legacy JSON bundle emission (.FEL.json, .MEME.json, .BUSTED.json)
    static void write_legacy_json_bundle(const CharacterizeResult& res, const std::string& base_prefix) {
        using json = nlohmann::json;
        const size_t N = res.joint_align.map_alignment.num_taxa;
        const size_t C = res.joint_align.map_alignment.num_codons;
        const std::string nwk = res.joint_align.optimized_tree.to_newick();

        json common_input = {
            {"file name", base_prefix},
            {"number of sequences", N},
            {"number of sites", C},
            {"partition count", 1},
            {"trees", {{"0", nwk}}}
        };
        json tested_map = json::object();
        json branch_attrs = json::object();
        for (const auto& bp : res.branch_profiles) {
            tested_map[bp.branch_name] = "test";
            branch_attrs[bp.branch_name] = {
                {"Global MG94xREV", finite_or_null(bp.branch_length_subs)},
                {"Nucleotide GTR", finite_or_null(bp.branch_length_subs)}
            };
        }

        json common_fits = {
            {"Global MG94xREV", {
                {"Log Likelihood", finite_or_null(res.gene_wide.null_log_l)},
                {"estimated parameters", res.branch_profiles.size() + 8}
            }},
            {"Nucleotide GTR", {
                {"Log Likelihood", finite_or_null(res.gene_wide.null_log_l)},
                {"estimated parameters", res.branch_profiles.size() + 5}
            }}
        };

        // 1. Legacy FEL JSON
        {
            json jf;
            jf["analysis"] = {
                {"info", "HyPhy 3 Characterize Legacy-Compatible FEL Export"},
                {"version", "3.0.0"}
            };
            jf["input"] = common_input;
            jf["tested"] = {{"0", tested_map}};
            jf["branch attributes"] = {{"0", branch_attrs}};
            jf["fits"] = common_fits;
            jf["MLE"]["headers"] = json::array({
                json::array({"alpha", "Synonymous substitution rate at a site"}),
                json::array({"beta", "Non-synonymous substitution rate at a site"}),
                json::array({"alpha=beta", "Neutral rate estimate under H0"}),
                json::array({"LRT", "Likelihood ratio test statistic for beta = alpha"}),
                json::array({"p-value", "Asymptotic p-value for FEL/dFEL test"}),
                json::array({"Total branch length", "Column homology posterior confidence"})
            });
            json content = json::array();
            for (const auto& s : res.site_atlas) {
                Scalar p = res.directional_drift_active ? s.dfel_p_value : s.fel_p_value;
                Scalar lrt = res.directional_drift_active ? s.dfel_lrt : s.fel_lrt;
                content.push_back({
                    finite_or_null(s.alpha),
                    finite_or_null(s.beta_pervasive),
                    finite_or_null(s.alpha),
                    finite_or_null(lrt),
                    finite_or_null(p),
                    finite_or_null(s.column_homology_posterior)
                });
            }
            jf["MLE"]["content"]["0"] = content;
            std::ofstream out(base_prefix + ".FEL.json");
            if (!out.is_open()) {
                throw std::runtime_error("Cannot open output file for writing: " + base_prefix + ".FEL.json");
            }
            out << jf.dump(2);
            core::close_or_throw(out, base_prefix + ".FEL.json");
        }
        // 2. Legacy MEME JSON
        {
            json jm;
            jm["analysis"] = {
                {"info", "HyPhy 3 Characterize Legacy-Compatible MEME Export"},
                {"version", "3.0.0"}
            };
            jm["input"] = common_input;
            jm["tested"] = {{"0", tested_map}};
            jm["branch attributes"] = {{"0", branch_attrs}};
            jm["fits"] = common_fits;
            jm["MLE"]["headers"] = json::array({
                json::array({"alpha", "Synonymous substitution rate at a site"}),
                json::array({"beta-", "Non-synonymous rate for the purifying/neutral branch class"}),
                json::array({"p-", "Mixture weight for beta-"}),
                json::array({"beta+", "Non-synonymous rate for the diversifying branch class"}),
                json::array({"p+", "Mixture weight for beta+"}),
                json::array({"LRT", "Likelihood ratio test statistic for episodic diversifying selection"}),
                json::array({"p-value", "Asymptotic mixture chi-squared p-value"}),
                json::array({"# branches under selection", "Branches with Empirical Bayes Factor >= 10"})
            });
            json content = json::array();
            for (const auto& s : res.site_atlas) {
                content.push_back({
                    finite_or_null(s.meme_alpha),
                    finite_or_null(s.beta_minus),
                    finite_or_null(1.0 - s.weight_plus),
                    finite_or_null(s.beta_plus),
                    finite_or_null(s.weight_plus),
                    finite_or_null(s.meme_lrt),
                    finite_or_null(s.meme_p_value),
                    s.num_episodic_branches
                });
            }
            jm["MLE"]["content"]["0"] = content;
            std::ofstream out(base_prefix + ".MEME.json");
            if (!out.is_open()) {
                throw std::runtime_error("Cannot open output file for writing: " + base_prefix + ".MEME.json");
            }
            out << jm.dump(2);
            core::close_or_throw(out, base_prefix + ".MEME.json");
        }
        // 3. Legacy BUSTED JSON
        {
            json jb;
            jb["analysis"] = {
                {"info", "HyPhy 3 Characterize Legacy-Compatible BUSTED-E Export"},
                {"version", "3.0.0"}
            };
            jb["input"] = common_input;
            jb["tested"] = {{"0", tested_map}};
            jb["branch attributes"] = {{"0", branch_attrs}};
            jb["test results"] = {
                {"LRT", finite_or_null(res.gene_wide.busted_lrt)},
                {"p-value", finite_or_null(res.gene_wide.busted_p_value)}
            };
            jb["fits"]["Unconstrained model"] = {
                {"Log Likelihood", finite_or_null(res.gene_wide.unconstrained_log_l)},
                {"Rate Distributions", {
                    {"Test", {
                        {"0", {{"omega", finite_or_null(res.gene_wide.omega_classes[0])}, {"proportion", finite_or_null(res.gene_wide.omega_weights[0])}}},
                        {"1", {{"omega", finite_or_null(res.gene_wide.omega_classes[1])}, {"proportion", finite_or_null(res.gene_wide.omega_weights[1])}}},
                        {"2", {{"omega", finite_or_null(res.gene_wide.omega_classes[2])}, {"proportion", finite_or_null(res.gene_wide.omega_weights[2])}}}
                    }}
                }}
            };
            jb["fits"]["Constrained model"] = {
                {"Log Likelihood", finite_or_null(res.gene_wide.null_log_l)}
            };
            std::ofstream out(base_prefix + ".BUSTED.json");
            if (!out.is_open()) {
                throw std::runtime_error("Cannot open output file for writing: " + base_prefix + ".BUSTED.json");
            }
            out << jb.dump(2);
            core::close_or_throw(out, base_prefix + ".BUSTED.json");
        }
    }

    // Decision 7: Unified, self-contained interactive 6-stage multi-tab SPA (.CHARACTERIZE.html)
    static std::string render_standalone_html_from_json_string(
        const std::string& raw_json_payload,
        const std::string& dataset_label
    ) {
        // Safely escape '<' as \u003c so no sequence (e.g. "</SCRIPT" or "<!--") can break out of <script>
        std::string safe_json;
        safe_json.reserve(raw_json_payload.size() + 32);
        for (char c : raw_json_payload) {
            if (c == '<') safe_json += "\\u003c";
            else safe_json += c;
        }

        std::string safe_label;
        for (char c : dataset_label) {
            if (c == '<') safe_label += "&lt;";
            else if (c == '>') safe_label += "&gt;";
            else if (c == '&') safe_label += "&amp;";
            else if (c == '"') safe_label += "&quot;";
            else if (c == '\'') safe_label += "&#39;";
            else safe_label += c;
        }

        std::ostringstream html;
        html << R"WALRUS_HTML(<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>WALRUS • Evolutionary Characterization — )WALRUS_HTML" << safe_label << R"WALRUS_HTML(</title>
<style>
  :root {
    --bg: #f4f5f7;
    --card: #ffffff;
    --ink: #0f172a;
    --ink-2: #334155;
    --muted: #64748b;
    --border: #e2e8f0;
    --border-strong: #cbd5e1;
    --accent: #ea580c;
    --pos: #dc2626;
    --pos-bg: #fef2f2;
    --epi: #7c3aed;
    --epi-bg: #f5f3ff;
    --neg: #2563eb;
    --neg-bg: #eff6ff;
    --prop: #0d9488;
    --prop-bg: #f0fdfa;
    --warn: #d97706;
    --warn-bg: #fffbeb;
    --ok: #16a34a;
    --ok-bg: #f0fdf4;
  }
  * { box-sizing: border-box; margin: 0; padding: 0; }
  body {
    background: var(--bg);
    color: var(--ink);
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Inter, Roboto, Helvetica, Arial, sans-serif;
    line-height: 1.48;
    padding: 20px 24px 60px;
    font-size: 13px;
  }
  .container { max-width: 1520px; margin: 0 auto; }

  /* Header */
  header.top-bar {
    background: linear-gradient(135deg, #0f172a 0%, #1e293b 100%);
    color: #fff;
    padding: 18px 24px;
    border-radius: 10px;
    display: flex;
    justify-content: space-between;
    align-items: center;
    gap: 16px;
    margin-bottom: 14px;
    box-shadow: 0 4px 14px rgba(15, 23, 42, 0.10);
  }
  header.top-bar h1 {
    font-size: 18px;
    font-weight: 800;
    letter-spacing: 0.4px;
    display: flex;
    align-items: center;
    gap: 10px;
  }
  header.top-bar .sub {
    color: #cbd5e1;
    font-size: 12.5px;
    margin-top: 4px;
  }
  .header-actions {
    display: flex;
    gap: 8px;
    align-items: center;
    flex-wrap: wrap;
  }
  .btn {
    background: rgba(255,255,255,0.12);
    color: #fff;
    border: 1px solid rgba(255,255,255,0.22);
    padding: 7px 12px;
    border-radius: 6px;
    font-size: 12px;
    font-weight: 600;
    cursor: pointer;
    transition: all 0.15s;
  }
  .btn:hover { background: rgba(255,255,255,0.22); }
  .btn-light {
    background: #fff;
    color: var(--ink);
    border: 1px solid var(--border-strong);
  }
  .btn-light:hover { background: #f8fafc; border-color: var(--ink-2); }

  /* 6-Stage Stepper Ribbon */
  .stage-ribbon {
    display: grid;
    grid-template-columns: repeat(6, 1fr);
    gap: 10px;
    margin-bottom: 14px;
  }
  @media (max-width: 1200px) {
    .stage-ribbon { grid-template-columns: repeat(3, 1fr); }
  }
  .stage-card {
    background: var(--card);
    border: 1px solid var(--border);
    border-top: 3px solid var(--muted);
    border-radius: 8px;
    padding: 11px 13px;
    cursor: pointer;
    transition: transform 0.12s, box-shadow 0.12s, border-color 0.12s;
    position: relative;
  }
  .stage-card:hover {
    transform: translateY(-1px);
    box-shadow: 0 4px 12px rgba(15, 23, 42, 0.07);
    border-color: var(--ink-2);
  }
  .stage-card.st-ok { border-top-color: var(--ok); }
  .stage-card.st-active { border-top-color: var(--prop); }
  .stage-card.st-warn { border-top-color: var(--warn); }
  .stage-card.st-sig { border-top-color: var(--pos); }
  .stage-card .st-head {
    display: flex;
    justify-content: space-between;
    align-items: center;
    font-size: 10.5px;
    font-weight: 700;
    text-transform: uppercase;
    letter-spacing: 0.6px;
    color: var(--muted);
    margin-bottom: 4px;
  }
  .stage-card .st-title {
    font-size: 12.5px;
    font-weight: 700;
    color: var(--ink);
    margin-bottom: 3px;
  }
  .stage-card .st-val {
    font-size: 15px;
    font-weight: 800;
    color: var(--ink);
    font-variant-numeric: tabular-nums;
  }
  .stage-card .st-sub {
    font-size: 11px;
    color: var(--muted);
    margin-top: 3px;
    line-height: 1.35;
  }

  /* What WALRUS Changed Strip */
  .delta-banner {
    background: linear-gradient(90deg, #fff7ed 0%, #f0fdfa 100%);
    border: 1px solid #fed7aa;
    border-left: 4px solid var(--accent);
    border-radius: 8px;
    padding: 10px 16px;
    margin-bottom: 16px;
    display: flex;
    align-items: center;
    justify-content: space-between;
    flex-wrap: wrap;
    gap: 12px;
  }
  .delta-banner .delta-title {
    font-weight: 800;
    color: #9a3412;
    font-size: 12.5px;
    display: flex;
    align-items: center;
    gap: 8px;
  }
  .delta-chips {
    display: flex;
    flex-wrap: wrap;
    gap: 8px;
  }
  .delta-chip {
    background: #ffffff;
    border: 1px solid var(--border-strong);
    border-radius: 999px;
    padding: 3px 10px;
    font-size: 11.5px;
    font-weight: 600;
    color: var(--ink-2);
  }
  .delta-chip b { color: var(--ink); }

  /* Tabs */
  .tabs {
    display: flex;
    gap: 8px;
    margin-bottom: 16px;
    border-bottom: 2px solid var(--border);
    padding-bottom: 8px;
    flex-wrap: wrap;
  }
  .tab-btn {
    background: var(--card);
    border: 1px solid var(--border-strong);
    border-radius: 7px;
    padding: 9px 16px;
    font-size: 13px;
    font-weight: 700;
    color: var(--ink-2);
    cursor: pointer;
    transition: all 0.12s;
  }
  .tab-btn:hover { background: #f8fafc; color: var(--ink); }
  .tab-btn.active {
    background: var(--ink);
    color: #fff;
    border-color: var(--ink);
  }
  .tab-panel { display: none; }
  .tab-panel.active { display: block; }

  /* Cards & Grids */
  .card {
    background: var(--card);
    border: 1px solid var(--border);
    border-radius: 10px;
    padding: 16px 18px;
    margin-bottom: 16px;
    box-shadow: 0 1px 3px rgba(15, 23, 42, 0.03);
  }
  .card-header {
    display: flex;
    justify-content: space-between;
    align-items: baseline;
    flex-wrap: wrap;
    gap: 8px;
    margin-bottom: 10px;
  }
  .card-title {
    font-size: 14px;
    font-weight: 800;
    color: var(--ink);
  }
  .card-subtitle {
    font-size: 12px;
    color: var(--muted);
  }
  .grid-2 { display: grid; grid-template-columns: 1.25fr 1fr; gap: 16px; }
  .grid-2-eq { display: grid; grid-template-columns: 1fr 1fr; gap: 16px; }
  .grid-3 { display: grid; grid-template-columns: repeat(3, 1fr); gap: 14px; }
  @media (max-width: 1024px) {
    .grid-2, .grid-2-eq, .grid-3 { grid-template-columns: 1fr; }
  }

  /* Pills & Badges */
  .pill {
    display: inline-block;
    padding: 2px 8px;
    border-radius: 999px;
    font-size: 11px;
    font-weight: 700;
    white-space: nowrap;
  }
  .pill-pos { background: #fee2e2; color: #b91c1c; }
  .pill-epi { background: #ede9fe; color: #6d28d9; }
  .pill-diff { background: #ffedd5; color: #c2410c; }
  .pill-neg { background: #dbeafe; color: #1d4ed8; }
  .pill-prop { background: #ccfbf1; color: #0f766e; }
  .pill-warn { background: #fef3c7; color: #b45309; }
  .pill-ok { background: #dcfce7; color: #15803d; }
  .pill-neu { background: #f1f5f9; color: #475569; }
  .site-chip {
    display: inline-block;
    padding: 2px 7px;
    margin: 2px;
    border-radius: 5px;
    font-size: 11px;
    font-weight: 700;
    background: #f1f5f9;
    border: 1px solid var(--border-strong);
    color: var(--ink);
    cursor: pointer;
  }
  .site-chip:hover { background: var(--ink); color: #fff; }

  /* Filter Toolbar & Preset Pills */
  .toolbar {
    display: flex;
    gap: 10px;
    align-items: center;
    flex-wrap: wrap;
    margin-bottom: 12px;
  }
  .toolbar input[type="text"], .toolbar select {
    padding: 6px 11px;
    border: 1px solid var(--border-strong);
    border-radius: 6px;
    font-size: 12.5px;
    background: #fff;
    color: var(--ink);
  }
  .filter-pills {
    display: flex;
    gap: 6px;
    flex-wrap: wrap;
    margin-bottom: 12px;
  }
  .filter-pill {
    background: #f8fafc;
    border: 1px solid var(--border-strong);
    border-radius: 999px;
    padding: 4px 11px;
    font-size: 11.5px;
    font-weight: 600;
    color: var(--ink-2);
    cursor: pointer;
  }
  .filter-pill:hover { border-color: var(--ink); color: var(--ink); }
  .filter-pill.active {
    background: var(--ink);
    color: #fff;
    border-color: var(--ink);
  }

  /* Tables */
  .table-wrap {
    max-height: 580px;
    overflow: auto;
    border: 1px solid var(--border);
    border-radius: 8px;
  }
  table {
    width: 100%;
    border-collapse: collapse;
    font-size: 12px;
  }
  th, td {
    padding: 7px 10px;
    border-bottom: 1px solid var(--border);
    text-align: left;
  }
  th {
    background: #f8fafc;
    font-weight: 700;
    font-size: 11px;
    text-transform: uppercase;
    letter-spacing: 0.4px;
    color: var(--ink-2);
    position: sticky;
    top: 0;
    z-index: 2;
    cursor: pointer;
    user-select: none;
    white-space: nowrap;
  }
  th:hover { background: #e2e8f0; }
  td.num, th.num {
    text-align: right;
    font-variant-numeric: tabular-nums;
  }
  tbody tr { cursor: pointer; transition: background 0.08s; }
  tbody tr:hover { background: #f1f5f9; }
  tbody tr.row-selected { background: #fff7ed !important; outline: 1px solid var(--accent); }

  /* Floating Tooltip */
  #walrus-tooltip {
    position: fixed;
    pointer-events: none;
    background: rgba(15, 23, 42, 0.96);
    color: #fff;
    padding: 10px 13px;
    border-radius: 8px;
    font-size: 12px;
    line-height: 1.45;
    max-width: 340px;
    z-index: 9999;
    display: none;
    box-shadow: 0 8px 24px rgba(0, 0, 0, 0.25);
    border: 1px solid rgba(255,255,255,0.15);
  }

  /* Slide-Over Site Forensics Drawer */
  .drawer-backdrop {
    position: fixed;
    inset: 0;
    background: rgba(15, 23, 42, 0.35);
    z-index: 1000;
    display: none;
  }
  .drawer-backdrop.open { display: block; }
  .site-drawer {
    position: fixed;
    top: 0;
    right: -520px;
    width: 480px;
    max-width: 92vw;
    height: 100vh;
    background: #fff;
    z-index: 1001;
    box-shadow: -8px 0 30px rgba(15, 23, 42, 0.18);
    transition: right 0.22s ease;
    display: flex;
    flex-direction: column;
  }
  .site-drawer.open { right: 0; }
  .drawer-head {
    background: var(--ink);
    color: #fff;
    padding: 16px 20px;
    display: flex;
    justify-content: space-between;
    align-items: center;
  }
  .drawer-body {
    padding: 18px 20px;
    overflow-y: auto;
    flex: 1;
  }
  .kv-grid {
    display: grid;
    grid-template-columns: 1fr 1fr;
    gap: 8px 12px;
    margin-top: 8px;
  }
  .kv-box {
    background: #f8fafc;
    border: 1px solid var(--border);
    border-radius: 6px;
    padding: 8px 10px;
  }
  .kv-box .k { font-size: 10.5px; text-transform: uppercase; color: var(--muted); font-weight: 700; }
  .kv-box .v { font-size: 14px; font-weight: 800; color: var(--ink); margin-top: 2px; font-variant-numeric: tabular-nums; }
  .svg-container {
    width: 100%;
    overflow-x: auto;
  }
  svg text { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; }
</style>
</head>
<body>
<div id="walrus-tooltip"></div>

<!-- Slide-Over Site Forensics Drawer -->
<div id="drawerBackdrop" class="drawer-backdrop" onclick="closeSiteDrawer()"></div>
<aside id="siteDrawer" class="site-drawer">
  <div class="drawer-head">
    <div>
      <div style="font-size:11px;color:#94a3b8;text-transform:uppercase;font-weight:700;">Stage 5 • Site Forensics Inspector</div>
      <div id="drawerTitle" style="font-size:18px;font-weight:800;margin-top:2px;">Codon —</div>
    </div>
    <div style="display:flex;gap:6px;align-items:center;">
      <button class="btn" onclick="stepSiteDrawer(-1)" title="Previous Codon">&larr;</button>
      <button class="btn" onclick="stepSiteDrawer(1)" title="Next Codon">&rarr;</button>
      <button class="btn" onclick="closeSiteDrawer()">&#10005;</button>
    </div>
  </div>
  <div id="drawerContent" class="drawer-body"></div>
</aside>

<div class="container">
  <header class="top-bar">
    <div>
      <h1>
        <span>WALRUS &bull; UNIFIED EVOLUTIONARY CHARACTERIZATION</span>
        <span class="pill" style="background:#ea580c;color:#fff;font-size:11px;">HyPhy 3</span>
      </h1>
      <div class="sub" id="headerSubtitle">Loading dataset...</div>
    </div>
    <div class="header-actions">
      <button class="btn" onclick="exportSiteCSV()">Export Site Atlas CSV</button>
      <button class="btn" onclick="downloadEmbeddedJSON()">Download Full JSON</button>
    </div>
  </header>

  <!-- 6-Stage Pipeline Ribbon -->
  <div id="stageRibbon" class="stage-ribbon"></div>

  <!-- What WALRUS Changed vs Standard Pipeline Strip -->
  <div id="deltaBanner" class="delta-banner"></div>

  <!-- Top-Level Navigation Tabs -->
  <div class="tabs">
    <button class="tab-btn active" id="btn-tab-overview" onclick="switchTab('tab-overview')">1. Overview &amp; 5-Second CDS Map</button>
    <button class="tab-btn" id="btn-tab-integrity" onclick="switchTab('tab-integrity')">2. Stage 0–2 Integrity, Homology &amp; Reticulation</button>
    <button class="tab-btn" id="btn-tab-tree" onclick="switchTab('tab-tree')">3. Stage 3–4 Interactive Phylogram &amp; Lineages</button>
    <button class="tab-btn" id="btn-tab-sites" onclick="switchTab('tab-sites')">4. Stage 5 Site, dFEL &amp; Convergence Explorer</button>
  </div>

  <!-- ===================================================================== -->
  <!-- TAB 1: OVERVIEW & 5-SECOND INTERACTIVE CDS ARCHITECTURE MAP           -->
  <!-- ===================================================================== -->
  <div id="tab-overview" class="tab-panel active">
    <div class="card">
      <div class="card-header">
        <div>
          <div class="card-title">Interactive 5-Second CDS Architecture, Reticulation &amp; Bidirectional Selection Profile</div>
          <div class="card-subtitle">Upward bars: Diversifying (Red/Purple) &amp; Convergent/Toggle (Teal) selection (&minus;log<sub>10</sub> q). Downward bars: Purifying constraint (Blue). Hover or click any codon to inspect.</div>
        </div>
        <div style="display:flex;gap:10px;align-items:center;font-size:11.5px;font-weight:600;">
          <span style="display:inline-flex;align-items:center;gap:4px;"><span style="width:10px;height:10px;background:#dc2626;display:inline-block;border-radius:2px;"></span>Episodic/Pervasive Div.</span>
          <span style="display:inline-flex;align-items:center;gap:4px;"><span style="width:10px;height:10px;background:#7c3aed;display:inline-block;border-radius:2px;"></span>Convergent/Toggle</span>
          <span style="display:inline-flex;align-items:center;gap:4px;"><span style="width:10px;height:10px;background:#2563eb;display:inline-block;border-radius:2px;"></span>Purifying</span>
          <span style="display:inline-flex;align-items:center;gap:4px;"><span style="width:12px;height:10px;background:#fed7aa;border:1px solid #f97316;display:inline-block;border-radius:2px;"></span>Stage 2 Recombination Bridge</span>
        </div>
      </div>
      <div id="cdsPlotContainer" class="svg-container"></div>
    </div>

    <div class="grid-2">
      <div class="card">
        <div class="card-header">
          <div class="card-title">Automated 6-Stage Evolutionary Synthesis</div>
          <span class="pill pill-neu">Plain-English Forensic Summary</span>
        </div>
        <div id="narrativeContainer" style="font-size:13px;line-height:1.6;color:var(--ink-2);"></div>
      </div>
      <div class="card">
        <div class="card-header">
          <div class="card-title">Stage 4 Gene-Wide Selection (BUSTED-E) &amp; Error-Sink Decomposition</div>
          <span id="bustedVerdictPill" class="pill pill-neu"></span>
        </div>
        <div id="bustedBreakdownContainer"></div>
      </div>
    </div>
  </div>

  <!-- ===================================================================== -->
  <!-- TAB 2: STAGE 0-2 INTEGRITY, HOMOLOGY & RETICULATION FORENSICS         -->
  <!-- ===================================================================== -->
  <div id="tab-integrity" class="tab-panel">
    <div class="grid-2-eq">
      <div class="card">
        <div class="card-header">
          <div>
            <div class="card-title">Stage 2: Recombination &amp; Paralog Conversion Bridges</div>
            <div class="card-subtitle">Localized Ohmic Wheatstone bridges and alternate SPR topologies routed during cavity evaluation</div>
          </div>
          <span id="bridgeCountPill" class="pill pill-neu"></span>
        </div>
        <div id="bridgesContainer"></div>
      </div>

      <div class="card">
        <div class="card-header">
          <div>
            <div class="card-title">Stage 1: Alignment Objective &amp; Indel Error-Sink Suppressed Sites</div>
            <div class="card-subtitle">Sites where POA homology uncertainty or flanking indels triggered false-positive calls under rigid alignments</div>
          </div>
          <span id="artifactCountPill" class="pill pill-neu"></span>
        </div>
        <div id="artifactContainer"></div>
      </div>
    </div>

    <div class="grid-2-eq">
      <div class="card">
        <div class="card-header">
          <div>
            <div class="card-title">Stage 4C: 1D Spatial Selective Domains &amp; Synonymous Constraint Islands</div>
            <div class="card-subtitle">Penalized BIC segmentation of log(&omega;) and binomial scan for dual-coding / RNA structure islands</div>
          </div>
        </div>
        <div id="domainsAndIslandsContainer"></div>
      </div>

      <div class="card">
        <div class="card-header">
          <div>
            <div class="card-title">Stage 4D: Mutational Context (CpG / APOBEC) &amp; Coevolution</div>
            <div class="card-subtitle">Dinucleotide hypermutability enrichment among selected sites and epistatic co-substitution pairs</div>
          </div>
        </div>
        <div id="contextAndCoevContainer"></div>
      </div>
    </div>

    <div id="hierarchicalDossierCard" class="card" style="display:none;">
      <div class="card-header">
        <div>
          <div class="card-title">Hierarchical Homology, Repaired Frameshifts &amp; Horizon Bubbles</div>
          <div class="card-subtitle">Multi-scale SQUINT alignment provenance, programmed/sequencing frameshifts, and evolutionary clade-transition bubbles</div>
        </div>
        <span id="hierarchicalCountPill" class="pill pill-active"></span>
      </div>
      <div id="hierarchicalDossierContainer"></div>
    </div>

    <div class="card">
      <div class="card-header">
        <div>
          <div class="card-title">Stage 0: Input Sequence Admission, Reading-Frame Triage &amp; Quarantine Audit</div>
          <div class="card-subtitle">Pre-alignment screening for frameshifts, premature stop codons, fragment coverage, and non-homologous outliers</div>
        </div>
        <div class="toolbar" style="margin-bottom:0;">
          <input type="text" id="admSearch" placeholder="Search sequence name or reason..." oninput="renderAdmissionTable()">
          <select id="admStatusFilter" onchange="renderAdmissionTable()">
            <option value="ALL">All Input Sequences</option>
            <option value="QUARANTINED">Quarantined Only</option>
            <option value="RESCUED">Frame/Strand Rescued</option>
            <option value="ADMITTED">Admitted</option>
          </select>
        </div>
      </div>
      <div id="admissionTableContainer" class="table-wrap"></div>
    </div>
  </div>

  <!-- ===================================================================== -->
  <!-- TAB 3: STAGE 3-4 INTERACTIVE PHYLOGRAM & LINEAGE REGIMES              -->
  <!-- ===================================================================== -->
  <div id="tab-tree" class="tab-panel">
    <div class="card">
      <div class="card-header">
        <div>
          <div class="card-title">Interactive Phylogenetic Tree &amp; Lineage Regime Explorer</div>
          <div class="card-subtitle">Hover or click any branch to inspect its GC3 drift regime, episodic diversifying selection (aBSREL), RELAX intensity parameter K<sub>b</sub>, and core-invasion LoF audit.</div>
        </div>
        <div class="toolbar" style="margin-bottom:0;">
          <label style="font-weight:700;font-size:12px;">Color Branches By:</label>
          <select id="treeColorMode" onchange="renderPhylogram()">
            <option value="gc3">Stage 3: 3rd-Position GC3% &amp; Drift Regime</option>
            <option value="absrel">Stage 4: Episodic Diversifying (aBSREL p &le; 0.05)</option>
            <option value="relax">Stage 4: Selection Intensity Shift (RELAX K_b)</option>
            <option value="lof">Stage 4B: Loss-of-Constraint / LoF Alert</option>
            <option value="macro">Stage 4: Macro-Regime Partition (Test vs Ref)</option>
          </select>
          <label style="display:inline-flex;align-items:center;gap:4px;font-weight:600;font-size:12px;cursor:pointer;">
            <input type="checkbox" id="treeShowBridges" checked onchange="renderPhylogram()"> Show Recombination Bridges
          </label>
          <label style="display:inline-flex;align-items:center;gap:4px;font-weight:600;font-size:12px;cursor:pointer;">
            <input type="checkbox" id="treeCladogram" onchange="renderPhylogram()"> Cladogram (Equal Branch Lengths)
          </label>
          <label style="font-weight:600;font-size:12px;">Row Height:</label>
          <input type="range" id="treeRowHeight" min="11" max="26" value="15" oninput="renderPhylogram()" style="width:90px;">
        </div>
      </div>
      <div id="treeLegendBar" style="margin-bottom:8px;font-size:12px;color:var(--ink-2);display:flex;gap:14px;flex-wrap:wrap;align-items:center;"></div>
      <div id="treeSvgContainer" class="svg-container" style="max-height:640px;overflow:auto;border:1px solid var(--border);border-radius:8px;background:#fafaf9;"></div>
    </div>

    <div class="card">
      <div class="card-header">
        <div>
          <div class="card-title">Lineage Evolutionary Profiles (aBSREL / RELAX / GC3 / Loss-of-Constraint)</div>
          <div class="card-subtitle">Click any column header to sort; click any invaded core site pill to open the Site Forensics Drawer.</div>
        </div>
        <div class="toolbar" style="margin-bottom:0;">
          <input type="text" id="branchSearch" placeholder="Search branch or taxon name..." oninput="renderBranchTable(); renderPhylogram();" style="width:240px;">
          <select id="branchFilter" onchange="renderBranchTable()">
            <option value="ALL">All Branches</option>
            <option value="ABSREL_SIG">aBSREL Significant (p &le; 0.05)</option>
            <option value="LOF_ALERT">LoF / Core-Invasion Flagged</option>
            <option value="RELAX_SHIFT">RELAX Intensified or Relaxed</option>
            <option value="LEAVES">Terminal Taxa (Leaves) Only</option>
            <option value="INTERNAL">Internal Branches Only</option>
          </select>
        </div>
      </div>
      <div class="table-wrap">
        <table id="branchTable">
          <thead>
            <tr>
              <th onclick="sortBranches('branch_name')">Branch</th>
              <th onclick="sortBranches('macro_regime')">Macro-Regime</th>
              <th class="num" onclick="sortBranches('branch_length_subs')">Length (subs/codon)</th>
              <th class="num" onclick="sortBranches('gc_cp3')">GC3% (Regime)</th>
              <th class="num" onclick="sortBranches('omega_plus')">&omega;<sup>+</sup> (w<sup>+</sup>)</th>
              <th class="num" onclick="sortBranches('absrel_p_value')">aBSREL p (Holm / q)</th>
              <th class="num" onclick="sortBranches('relax_k')">RELAX K<sub>b</sub></th>
              <th class="num" onclick="sortBranches('relax_p_value')">RELAX p (Call)</th>
              <th class="num" onclick="sortBranches('core_nonsyn_observed')">Core Subs Obs (Exp)</th>
              <th class="num" onclick="sortBranches('lof_bayes_factor')">LoF BF (p)</th>
              <th>Invaded Core Sites</th>
            </tr>
          </thead>
          <tbody id="branchTableBody"></tbody>
        </table>
      </div>
    </div>
  </div>

  <!-- ===================================================================== -->
  <!-- TAB 4: STAGE 5 SITE, dFEL & CONVERGENCE EXPLORER                      -->
  <!-- ===================================================================== -->
  <div id="tab-sites" class="tab-panel">
    <div class="grid-2-eq">
      <div class="card">
        <div class="card-header">
          <div>
            <div class="card-title">Stationary FEL vs. Non-Reversible dFEL (Threshold-Crossing Sites)</div>
            <div class="card-subtitle">Sites where directional GC3 drift correction unmasks hidden selection or suppresses stationary artifacts (dashed line: p = 0.05, LRT = 3.84)</div>
          </div>
        </div>
        <div id="dfelPlotContainer" class="svg-container"></div>
      </div>

      <div class="card">
        <div class="card-header">
          <div>
            <div class="card-title">Convergent Evolution &amp; Amino-Acid Toggle Lollipop Atlas</div>
            <div class="card-subtitle">Independent phylogenetic lineages converging on the same target amino acid (colored by &minus;log<sub>10</sub> p; click any lollipop to inspect)</div>
          </div>
        </div>
        <div id="convPlotContainer" class="svg-container"></div>
      </div>
    </div>

    <div class="card">
      <div class="card-header">
        <div>
          <div class="card-title">Unified Site Atlas (FEL / dFEL / MEME / Exchangeability / Homology Forensics)</div>
          <div class="card-subtitle">Click any row to open the Site Forensics Drawer; click any column header to sort.</div>
        </div>
        <div class="toolbar" style="margin-bottom:0;">
          <input type="text" id="siteSearchInput" placeholder="Search site #, classification, branch, AA, driver..." oninput="renderSiteTable()" style="width:280px;">
          <button class="btn btn-light" onclick="exportSiteCSV()">Export Filtered CSV</button>
        </div>
      </div>

      <div id="siteFilterPills" class="filter-pills"></div>

      <div class="table-wrap">
        <table id="siteAtlasTable">
          <thead>
            <tr>
              <th class="num" onclick="sortSites('site')">Codon</th>
              <th onclick="sortSites('classification')">Unified Classification</th>
              <th onclick="sortSites('spatial_domain')">1D Domain / Topo</th>
              <th class="num" onclick="sortSites('column_homology_posterior')">POA PP (Gap%)</th>
              <th class="num" onclick="sortSites('simes_omnibus_p')">Simes p (BH q)</th>
              <th class="num" onclick="sortSites('alpha')">&alpha;</th>
              <th class="num" onclick="sortSites('beta_pervasive')">&beta;<sub>perv</sub></th>
              <th class="num" onclick="sortSites('fel_p_value')">Stationary FEL p</th>
              <th class="num" onclick="sortSites('dfel_p_value')">Directional dFEL p</th>
              <th class="num" onclick="sortSites('meme_p_value')">MEME p (&beta;<sup>+</sup>)</th>
              <th class="num" onclick="sortSites('effective_aa_alphabet')">N<sub>eff</sub> / E[N<sub>eff</sub>]</th>
              <th class="num" onclick="sortSites('max_convergent_transitions')">Conv. Lineages (AA)</th>
              <th>Driving Branches / Context</th>
            </tr>
          </thead>
          <tbody id="siteAtlasTableBody"></tbody>
        </table>
      </div>
    </div>
  </div>
</div>

<script id="walrus-data" type="application/json">)WALRUS_HTML"
             << safe_json
             << R"WALRUS_HTML(</script>

<script>
const DATA = JSON.parse(document.getElementById('walrus-data').textContent);
const DATASET_LABEL = )WALRUS_HTML" << [&]() {
            std::string raw = nlohmann::json(dataset_label).dump();
            std::string out;
            out.reserve(raw.size());
            for (char c : raw) {
                if (c == '<') out += "\\u003c";
                else out += c;
            }
            return out;
        }() << R"WALRUS_HTML(;

// Global UI state
let currentSiteFilter = 'ALL';
let siteSortKey = 'site';
let siteSortAsc = true;
let branchSortKey = 'absrel_p_value';
let branchSortAsc = true;
let selectedCodon = null;
let selectedBranchName = null;

const siteByNumber = {};
(DATA.site_atlas || []).forEach(s => { siteByNumber[s.site] = s; });
const branchByName = {};
(DATA.branch_profiles || []).forEach(b => { branchByName[b.branch_name] = b; });

function isFiniteNum(x) {
  return typeof x === 'number' && Number.isFinite(x);
}
function finiteOr(x, fallback) {
  return isFiniteNum(x) ? x : fallback;
}
function pAtMost(x, thr) {
  return isFiniteNum(x) && x <= thr;
}
function pAbove(x, thr) {
  return isFiniteNum(x) && x > thr;
}
function getFdrThreshold() {
  const t = DATA && DATA.analysis ? DATA.analysis.fdr_threshold : undefined;
  return (isFiniteNum(t) && t >= 0 && t <= 1) ? t : 0.10;
}
function getPThreshold() {
  const t = DATA && DATA.analysis ? DATA.analysis.p_value_threshold : undefined;
  return (isFiniteNum(t) && t >= 0 && t <= 1) ? t : 0.10;
}
function erfcApprox(t) {
  const x = Math.abs(t);
  const z = 1 / (1 + 0.3275911 * x);
  const poly = (((((1.061405429 * z - 1.453152027) * z + 1.421413741) * z - 0.284496736) * z + 0.254829592) * z);
  const r = poly * Math.exp(-x * x);
  return t >= 0 ? r : 2 - r;
}
function chi2Df1Crit(p) {
  if (!isFiniteNum(p) || p <= 0) return 100.0;
  if (p >= 1) return 0.0;
  let lo = 0.0, hi = 10.0;
  while (hi < 40.0 && erfcApprox(Math.sqrt(hi / 2)) > p) hi *= 2;
  for (let iter = 0; iter < 48; ++iter) {
    const mid = 0.5 * (lo + hi);
    if (erfcApprox(Math.sqrt(mid / 2)) > p) lo = mid;
    else hi = mid;
  }
  return 0.5 * (lo + hi);
}
function getSiteFdrFamily(s, thr = getFdrThreshold()) {
  if (!s || s.artifact_eliminated) return 'none';
  if (pAtMost(s.simes_omnibus_div_q, thr)) return 'diversifying';
  if (Object.prototype.hasOwnProperty.call(s, 'purifying_bh_q')) {
    return (pAtMost(s.purifying_bh_q, thr) && isFiniteNum(s.alpha) && isFiniteNum(s.beta_pervasive) && s.alpha > s.beta_pervasive)
      ? 'purifying' : 'none';
  }
  if (pAtMost(s.simes_omnibus_q, thr)) {
    return (isFiniteNum(s.alpha) && isFiniteNum(s.beta_pervasive) && s.alpha > s.beta_pervasive)
      ? 'purifying' : 'diversifying';
  }
  return 'none';
}
function isSiteFdrSignificant(s, thr = getFdrThreshold()) {
  return getSiteFdrFamily(s, thr) !== 'none';
}
function fmtP(p) {
  if (!isFiniteNum(p)) return '—';
  if (p < 1e-4) return p.toExponential(1);
  return p.toFixed(4);
}
function fmtNum(x, d = 2) {
  if (!isFiniteNum(x)) return '—';
  return Number(x).toFixed(d);
}
function escHtml(s) {
  return String(s ?? '').replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;').replace(/"/g,'&quot;').replace(/'/g,'&#39;');
}

function showTooltip(evt, htmlContent) {
  const tt = document.getElementById('walrus-tooltip');
  tt.innerHTML = htmlContent;
  tt.style.display = 'block';
  const pad = 14;
  let x = evt.clientX + pad;
  let y = evt.clientY + pad;
  if (x + 350 > window.innerWidth) x = evt.clientX - 350;
  if (y + 220 > window.innerHeight) y = Math.max(10, evt.clientY - 200);
  tt.style.left = x + 'px';
  tt.style.top = y + 'px';
}
function hideTooltip() {
  document.getElementById('walrus-tooltip').style.display = 'none';
}

function switchTab(tabId) {
  document.querySelectorAll('.tab-panel').forEach(el => el.classList.remove('active'));
  document.querySelectorAll('.tab-btn').forEach(el => el.classList.remove('active'));
  const panel = document.getElementById(tabId);
  if (panel) panel.classList.add('active');
  const btn = document.getElementById('btn-' + tabId);
  if (btn) btn.classList.add('active');
  if (tabId === 'tab-tree') renderPhylogram();
}

function getClassificationPillClass(cls) {
  if (!cls) return 'pill-neu';
  if (cls.includes('Pervasive') && cls.includes('Diversifying')) return 'pill-pos';
  if (cls.includes('Episodic')) return 'pill-epi';
  if (cls.includes('Regime')) return 'pill-diff';
  if (cls.includes('Purifying')) return 'pill-neg';
  if (cls.includes('Balancing') || cls.includes('Toggle') || cls.includes('Convergent')) return 'pill-prop';
  return 'pill-neu';
}

function isDfelDiscordant(s) {
  const pThr = getPThreshold();
  const fSig = pAtMost(s.fel_p_value, pThr);
  const dSig = pAtMost(s.dfel_p_value, pThr);
  return fSig !== dSig;
}

// ============================================================================
// 1. HEADER, 6-STAGE RIBBON & WHAT WALRUS CHANGED BANNER
// ============================================================================
function renderHeaderAndRibbon() {
  const aln = DATA.alignment_and_network || {};
  const adm = DATA.input_admission_audit || {};
  const comp = DATA.compositional_audit || {};
  const gw = DATA.gene_wide_selection || {};
  const counts = DATA.summary_counts || {};
  const bridges = DATA.recombination_bridges || [];
  const rt = (DATA.analysis && DATA.analysis.runtime_seconds) ? DATA.analysis.runtime_seconds : 0;

  document.getElementById('headerSubtitle').innerHTML =
    `Dataset: <b>${escHtml(DATASET_LABEL)}</b> &bull; <b>${aln.num_taxa || 0}</b> admitted taxa &times; <b>${aln.num_codons || 0}</b> codons &bull; Mean Homology PP = <b>${fmtNum(aln.option5_mean_column_posterior, 4)}</b> &bull; Runtime: <b>${fmtNum(rt, 2)} s</b>`;

  const nQuar = adm.quarantined_sequences || 0;
  const nResc = adm.rescued_frame_or_strand || 0;
  const nArt = (DATA.site_atlas || []).filter(s => s.artifact_eliminated).length;
  const nBridges = bridges.length;
  const nRouted = bridges.filter(b => b.routed_to_spr_tree === true).length;
  const nDisc = (DATA.site_atlas || []).filter(isDfelDiscordant).length;
  const pThr = getPThreshold();
  const nUnmasked = (DATA.site_atlas || []).filter(s => pAtMost(s.dfel_p_value, pThr) && pAbove(s.fel_p_value, pThr)).length;

  const stages = [
    {
      num: 'Stage 0',
      badge: nQuar > 0 ? 'Quarantined' : 'Clean',
      cls: nQuar > 0 ? 'st-warn' : 'st-ok',
      title: 'Input Admission & Triage',
      val: `${adm.admitted_sequences || aln.num_taxa}/${adm.total_input_sequences || aln.num_taxa} Taxa`,
      sub: `${nQuar} quarantined &bull; ${nResc} frame-rescued`,
      tab: 'tab-integrity'
    },
    {
      num: 'Stage 1',
      badge: nArt > 0 ? `${nArt} Filtered` : 'High PP',
      cls: nArt > 0 ? 'st-active' : 'st-ok',
      title: 'POA Homology & Indels',
      val: `PP = ${fmtNum(aln.option5_mean_column_posterior, 3)}`,
      sub: `${nArt} indel-artifact site(s) suppressed`,
      tab: 'tab-integrity'
    },
    {
      num: 'Stage 2',
      badge: nRouted > 0 ? `${nRouted} Routed` : 'No SPR Routing',
      cls: nRouted > 0 ? 'st-warn' : 'st-ok',
      title: 'Reticulation & SPR Routing',
      val: `${nBridges} Candidate(s) / ${nRouted} Routed`,
      sub: nRouted > 0 ? 'Accepted candidates use local SPR topologies' : 'No candidate routed to a local SPR tree',
      tab: 'tab-integrity'
    },
    {
      num: 'Stage 3',
      badge: comp.directional_drift_active ? '3-Regime dFEL' : 'Stationary',
      cls: comp.directional_drift_active ? 'st-active' : 'st-ok',
      title: 'GC3 Compositional Drift',
      val: `CP3 p = ${fmtP(comp.p_value_cp3)}`,
      sub: comp.directional_drift_active ? `χ² = ${fmtNum(comp.chi2_cp3, 1)} &bull; ${nUnmasked} sites unmasked` : `χ² = ${fmtNum(comp.chi2_cp3, 1)} (Stationary FEL)`,
      tab: 'tab-tree'
    },
    {
      num: 'Stage 4',
      badge: gw.has_positive_selection ? 'POSITIVE' : 'Purifying/Neutral',
      cls: gw.has_positive_selection ? 'st-sig' : 'st-ok',
      title: 'Gene-Wide & 1D Domains',
      val: `p = ${fmtP(gw.p_value)}`,
      sub: `BUSTED-E LRT = ${fmtNum(gw.lrt, 2)} &bull; ${counts.spatial_domains_detected || 1} domain(s)`,
      tab: 'tab-overview'
    },
    {
      num: 'Stage 5',
      badge: `${counts.sites_simes_fdr_significant || 0} FDR Sites`,
      cls: (counts.sites_episodic_diversifying || 0) > 0 ? 'st-sig' : 'st-active',
      title: 'Site & Convergence Atlas',
      val: `${counts.sites_episodic_diversifying || 0} Epi / ${counts.sites_pervasive_diversifying || 0} Perv`,
      sub: `${counts.sites_pervasive_purifying || 0} purifying &bull; ${counts.sites_exchangeability_or_convergent || 0} toggle/conv`,
      tab: 'tab-sites'
    }
  ];

  document.getElementById('stageRibbon').innerHTML = stages.map(s => `
    <div class="stage-card ${s.cls}" onclick="switchTab('${s.tab}')">
      <div class="st-head"><span>${s.num}</span><span class="pill pill-neu" style="font-size:10px;padding:1px 6px;">${s.badge}</span></div>
      <div class="st-title">${s.title}</div>
      <div class="st-val">${s.val}</div>
      <div class="st-sub">${s.sub}</div>
    </div>
  `).join('');

  document.getElementById('deltaBanner').innerHTML = `
    <div class="delta-title">
      <span>&#9889; What WALRUS Resolved on ${escHtml(DATASET_LABEL)}:</span>
    </div>
    <div class="delta-chips">
      <span class="delta-chip">Quarantined Sequences: <b>${nQuar}</b></span>
      <span class="delta-chip">Indel-Artifact Sites Suppressed: <b>${nArt}</b></span>
      <span class="delta-chip">Recombination / Conversion Candidates: <b>${nBridges}</b> (${nRouted} SPR-routed)</span>
      <span class="delta-chip">dFEL vs Stationary FEL Discordant Sites: <b>${nDisc}</b> (<b>${nUnmasked}</b> unmasked)</span>
      <span class="delta-chip">Episodic Selected Branches (aBSREL): <b>${counts.branches_episodic_diversifying || 0}</b></span>
      <span class="delta-chip">Loss-of-Constraint (LoF) Lineages: <b>${counts.branches_loss_of_constraint || 0}</b></span>
    </div>
  `;
}

// ============================================================================
// 2. TAB 1: INTERACTIVE 5-SECOND CDS ARCHITECTURE & SELECTION PLOT
// ============================================================================
function renderOverviewTab() {
  const sites = DATA.site_atlas || [];
  const domains = DATA.spatial_domains || [];
  const islands = DATA.synonymous_constraint_islands || [];
  const bridges = DATA.recombination_bridges || [];
  const routedBridges = bridges.filter(b => b.routed_to_spr_tree === true);
  const C = sites.length || 1;

  const W = 1380, H = 370;
  const padL = 62, padR = 26, padT = 56, padB = 64;
  const plotW = W - padL - padR;
  const plotH = H - padT - padB;
  const zeroY = padT + plotH * 0.48;
  const maxUp = 4.2, maxDown = 4.2;

  const xOf = c => padL + ((c - 0.5) / C) * plotW;
  const wCod = Math.max(1.5, plotW / C);
  const yUp = val => zeroY - (Math.min(maxUp, Math.max(0, val)) / maxUp) * (plotH * 0.46);
  const yDown = val => zeroY + (Math.min(maxDown, Math.max(0, val)) / maxDown) * (plotH * 0.46);

  let svg = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="auto" style="display:block;user-select:none;">`;

  // Horizontal grid lines
  [-4, -2, 0, 2, 4].forEach(gv => {
    const yy = gv >= 0 ? yUp(gv) : yDown(-gv);
    const lbl = gv === 4 ? '4 (Div.)' : (gv === -4 ? '4 (Pur.)' : String(Math.abs(gv)));
    svg += `<line x1="${padL}" y1="${yy}" x2="${W - padR}" y2="${yy}" stroke="${gv === 0 ? '#334155' : '#e2e8f0'}" stroke-width="${gv === 0 ? 1.3 : 1}" stroke-dasharray="${gv === 0 ? '' : '3,3'}"/>`;
    svg += `<text x="${padL - 8}" y="${yy + 4}" text-anchor="end" font-size="11" fill="#475569" font-weight="${gv === 0 ? '700' : '500'}">${lbl}</text>`;
  });
  svg += `<text x="16" y="${zeroY}" transform="rotate(-90 16 ${zeroY})" text-anchor="middle" font-size="11.5" font-weight="700" fill="#1e293b">Selection Signal (−log10 q)</text>`;

  // Stage 2 Recombination Bridge shaded regions
  bridges.forEach(b => {
    const x1 = xOf(b.peak_start_codon) - wCod * 0.5;
    const x2 = xOf(b.peak_end_codon) + wCod * 0.5;
    svg += `<rect x="${x1}" y="${padT}" width="${Math.max(4, x2 - x1)}" height="${plotH * 0.94}" fill="#fed7aa" fill-opacity="0.42" stroke="#f97316" stroke-width="1" stroke-dasharray="4,3" rx="4"/>`;
    svg += `<text x="${0.5 * (x1 + x2)}" y="${padT + 14}" text-anchor="middle" font-size="10.5" font-weight="700" fill="#9a3412">Bridge: ${escHtml(b.clade_u)} ↔ ${escHtml(b.target_v)} (Codons ${b.peak_start_codon}–${b.peak_end_codon}, ΔlnL=+${fmtNum(b.segment_delta_log_l, 1)})</text>`;
  });

  // Top 1D Spatial Domain Architecture Pills
  domains.forEach(d => {
    const x1 = xOf(d.start_codon) - wCod * 0.4;
    const x2 = xOf(d.end_codon) + wCod * 0.4;
    let col = '#0284c7';
    if ((d.domain_type || '').includes('Hypervariable')) col = '#ea580c';
    else if ((d.domain_type || '').includes('Permissive')) col = '#0d9488';
    const dw = Math.max(6, x2 - x1 - 2);
    svg += `<rect x="${x1 + 1}" y="10" width="${dw}" height="22" rx="6" fill="${col}"/>`;
    if (dw > 75) {
      svg += `<text x="${x1 + 1 + dw / 2}" y="25" text-anchor="middle" font-size="10.5" font-weight="700" fill="#fff">${escHtml(d.domain_type)} (${d.start_codon}–${d.end_codon}, ω=${fmtNum(d.mean_omega, 2)})</text>`;
    }
  });

  // Synonymous Constraint Island Pills (between domains and plot)
  islands.forEach(isl => {
    const x1 = xOf(isl.start_codon) - wCod * 0.4;
    const x2 = xOf(isl.end_codon) + wCod * 0.4;
    svg += `<rect x="${x1}" y="35" width="${Math.max(8, x2 - x1)}" height="14" rx="4" fill="#16a34a"/>`;
    svg += `<text x="${0.5 * (x1 + x2)}" y="45" text-anchor="middle" font-size="9.5" font-weight="700" fill="#fff">SynIsl ${isl.start_codon}–${isl.end_codon}</text>`;
  });

  // Site bars + bottom POA Homology Posterior strip
  const ppStripY = H - 36;
  svg += `<text x="${padL - 8}" y="${ppStripY + 8}" text-anchor="end" font-size="10" font-weight="700" fill="#475569">POA PP</text>`;

  sites.forEach(s => {
    const cx = xOf(s.site);
    const cls = s.classification || 'Neutral';
    const qPlot = (cls.includes('Purifying') && isFiniteNum(s.purifying_bh_q)) ? s.purifying_bh_q : finiteOr(s.simes_omnibus_q, 1.0);
    const qLog = Math.min(maxUp, -Math.log10(Math.max(qPlot, 1e-5)));

    let upVal = 0, downVal = 0, barCol = '#94a3b8';
    const isConstrainedToggle = (s.exchangeability_mode || '').startsWith('Constrained Toggle');
    if (cls.includes('Diversifying')) {
      upVal = Math.max(0.9, qLog);
      barCol = cls.includes('Pervasive') ? '#dc2626' : '#7c3aed';
    } else if (cls.includes('Balancing')) {
      upVal = Math.max(0.9, qLog);
      barCol = '#0d9488';
    } else if (cls.includes('Toggle') || cls.includes('Convergent') || (!isConstrainedToggle && s.max_convergent_transitions >= 3 && pAtMost(s.exchangeability_p_value, 0.05))) {
      upVal = Math.max(0.7, Math.min(3.4, -Math.log10(Math.max(finiteOr(s.exchangeability_p_value, 1.0), 1e-4))));
      barCol = '#0d9488';
    } else if (cls.includes('Purifying')) {
      downVal = Math.max(0.5, qLog);
      barCol = '#2563eb';
    }

    if (upVal > 0) {
      const yy = yUp(upVal);
      svg += `<rect x="${cx - wCod * 0.42}" y="${yy}" width="${Math.max(1.6, wCod * 0.84)}" height="${zeroY - yy}" fill="${barCol}" opacity="0.92"/>`;
    }
    if (downVal > 0) {
      const yy = yDown(downVal);
      svg += `<rect x="${cx - wCod * 0.38}" y="${zeroY}" width="${Math.max(1.4, wCod * 0.76)}" height="${yy - zeroY}" fill="${barCol}" opacity="0.80"/>`;
    }

    // Bottom POA Homology Posterior cell
    const pp = s.column_homology_posterior ?? 1.0;
    const ppCol = s.artifact_eliminated ? '#dc2626' : (pp >= 0.99 ? '#16a34a' : (pp >= 0.90 ? '#f59e0b' : '#ef4444'));
    svg += `<rect x="${cx - wCod * 0.5}" y="${ppStripY}" width="${Math.max(1.2, wCod)}" height="10" fill="${ppCol}"/>`;

    // Invisible full-height interactive hitbox for smooth hovering & clicking
    svg += `<rect x="${cx - wCod * 0.5}" y="${padT}" width="${Math.max(2.0, wCod)}" height="${H - padT - 20}" fill="transparent" style="cursor:pointer;" onmousemove="hoverCodon(event, ${s.site})" onmouseout="hideTooltip()" onclick="openSiteDrawer(${s.site})"/>`;
  });

  // X-axis ticks
  const step = C <= 120 ? 10 : (C <= 300 ? 25 : (C <= 700 ? 50 : 100));
  for (let c = step; c <= C; c += step) {
    const xx = xOf(c);
    svg += `<line x1="${xx}" y1="${ppStripY + 10}" x2="${xx}" y2="${ppStripY + 15}" stroke="#64748b"/>`;
    svg += `<text x="${xx}" y="${H - 8}" text-anchor="middle" font-size="10.5" fill="#475569">${c}</text>`;
  }
  svg += `<text x="${padL + plotW / 2}" y="${H - 2}" text-anchor="middle" font-size="11.5" font-weight="700" fill="#1e293b">Codon Position (1 to ${C})</text>`;
  svg += `</svg>`;
  document.getElementById('cdsPlotContainer').innerHTML = svg;

  // Render Narrative & BUSTED-E Breakdown
  const aln = DATA.alignment_and_network || {};
  const comp = DATA.compositional_audit || {};
  const gw = DATA.gene_wide_selection || {};
  const counts = DATA.summary_counts || {};
  const mca = DATA.mutational_context_alert || {};

  document.getElementById('narrativeContainer').innerHTML = `
    <p style="margin-bottom:8px;"><b>1. Homology, Indel &amp; Reticulation Integrity (Stages 0–2):</b> Across <b>${aln.num_taxa}</b> admitted sequences and <b>${aln.num_codons}</b> codons, POA column homology achieved mean posterior <b>PP = ${fmtNum(aln.option5_mean_column_posterior, 4)}</b> (min <b>${fmtNum(aln.option5_min_column_posterior, 3)}</b>), with <b>${aln.branch_indel_events || 0}</b> branch indel events. ${bridges.length > 0 ? `Ohmic Wheatstone screening reported <b>${bridges.length} candidate recombination / gene-conversion bridge(s)</b>; <b>${routedBridges.length} SPR-routed</b> and <b>${bridges.length - routedBridges.length} audit-only</b>. ${routedBridges.length > 0 ? 'Only accepted candidates use local SPR topologies.' : 'No candidate was routed to a local SPR tree.'}` : `No non-tree-like recombination bridges exceeded the routing threshold.`}</p>
    <p style="margin-bottom:8px;"><b>2. Compositional Drift &amp; Lineage Regimes (Stage 3):</b> 3rd-codon-position nucleotide heterogeneity reported <b>CP3 &chi;&sup2; = ${fmtNum(comp.chi2_cp3, 1)}</b> (p = <b>${fmtP(comp.p_value_cp3)}</b>), activating <b>${comp.directional_drift_active ? 'Non-Reversible 3-Regime Directional Softmax Kernels (dFEL)' : 'Stationary Reversible Codon Kernels (FEL)'}</b>. Lineage-specific core-invasion screening flagged <b>${counts.branches_loss_of_constraint || 0} branch(es)</b> for potential relaxation of purifying core constraint.</p>
    <p style="margin-bottom:8px;"><b>3. Gene-Wide Selection &amp; 1D Architecture (Stage 4):</b> Error-compensated <b>BUSTED-E</b> ${gw.has_positive_selection ? '<b style="color:#dc2626;">detected statistically significant gene-wide episodic diversifying selection</b>' : '<b>did not detect gene-wide diversifying selection</b>'} (LRT = <b>${fmtNum(gw.lrt, 2)}</b>, p = <b>${fmtP(gw.p_value)}</b>). 1D spatial segmentation partitioned the protein into <b>${domains.length} selective domain(s)</b> and <b>${islands.length} synonymous constraint island(s)</b>.</p>
    <p><b>4. Site &amp; Mechanism Resolution (Stage 5):</b> Active-set polish identified <b>${counts.sites_episodic_diversifying || 0} episodic diversifying</b> (MEME), <b>${counts.sites_pervasive_diversifying || 0} pervasive diversifying</b> (${comp.directional_drift_active ? 'dFEL' : 'FEL'}), <b>${counts.sites_pervasive_purifying || 0} pervasive purifying</b>, and <b>${counts.sites_exchangeability_or_convergent || 0} convergent / amino-acid toggle</b> sites (${counts.sites_simes_fdr_significant || 0} significant at BH/Simes FDR q &le; ${fmtNum(getFdrThreshold(), 2)}: ${counts.sites_simes_diversifying || 0} diversifying, ${counts.sites_simes_purifying || 0} purifying).</p>
    ${mca.triggered ? `<div style="margin-top:10px;padding:8px 12px;background:#fef2f2;border:1px solid #fecaca;border-radius:6px;color:#991b1b;font-weight:600;font-size:12px;">&#9888; Mutational Context Alert: ${escHtml(mca.alert_summary)}</div>` : ''}
  `;

  const vp = document.getElementById('bustedVerdictPill');
  vp.className = 'pill ' + (gw.has_positive_selection ? 'pill-pos' : 'pill-neu');
  vp.textContent = gw.has_positive_selection ? `POSITIVE SELECTION (p = ${fmtP(gw.p_value)})` : `NO GENE-WIDE SIGNAL (p = ${fmtP(gw.p_value)})`;

  const omC = gw.omega_classes || [0, 1, 1];
  const omW = gw.omega_weights || [0, 0, 0];
  document.getElementById('bustedBreakdownContainer').innerHTML = `
    <div class="kv-grid" style="margin-bottom:12px;">
      <div class="kv-box"><div class="k">BUSTED-E LRT (p-value)</div><div class="v">${fmtNum(gw.lrt, 2)} (p = ${fmtP(gw.p_value)})</div></div>
      <div class="kv-box"><div class="k">Error-Sink &omega;<sub>err</sub> (Weight)</div><div class="v">${fmtNum(gw.error_sink_omega, 1)} (${fmtNum((gw.error_sink_weight || 0) * 100, 2)}%)</div></div>
    </div>
    <table style="font-size:12px;">
      <thead><tr><th>Rate Class</th><th class="num">&omega; = dN/dS</th><th class="num">Proportion</th><th>Visual Weight</th></tr></thead>
      <tbody>
        <tr><td><span class="pill pill-neg">Purifying (&omega;<sub>1</sub>)</span></td><td class="num">${fmtNum(omC[0], 3)}</td><td class="num">${fmtNum((omW[0] || 0) * 100, 1)}%</td><td><div style="background:#dbeafe;height:10px;border-radius:4px;width:${Math.min(100, (omW[0] || 0) * 100)}%;"></div></td></tr>
        <tr><td><span class="pill pill-neu">Neutral / Relaxed (&omega;<sub>2</sub>)</span></td><td class="num">${fmtNum(omC[1], 3)}</td><td class="num">${fmtNum((omW[1] || 0) * 100, 1)}%</td><td><div style="background:#cbd5e1;height:10px;border-radius:4px;width:${Math.min(100, (omW[1] || 0) * 100)}%;"></div></td></tr>
        <tr><td><span class="pill pill-pos">Diversifying (&omega;<sub>3</sub>)</span></td><td class="num"><b>${fmtNum(omC[2], 2)}</b></td><td class="num"><b>${fmtNum((omW[2] || 0) * 100, 2)}%</b></td><td><div style="background:#dc2626;height:10px;border-radius:4px;width:${Math.min(100, Math.max(2, (omW[2] || 0) * 100))}%;"></div></td></tr>
      </tbody>
    </table>
  `;
}

function hoverCodon(evt, siteNum) {
  const s = siteByNumber[siteNum];
  if (!s) return;
  const html = `
    <div style="font-weight:800;font-size:13px;margin-bottom:4px;">Codon ${s.site} &bull; ${escHtml(s.classification)}</div>
    <div>Domain: <b>${escHtml(s.spatial_domain)}</b> ${s.in_synonymous_island ? '<span style="color:#4ade80;">[Synonymous Island]</span>' : ''}</div>
    <div>Diversifying Simes: <b>p = ${fmtP(s.simes_omnibus_div_p ?? s.simes_omnibus_p)}</b> (BH q = ${fmtNum(s.simes_omnibus_div_q ?? s.simes_omnibus_q, 3)})</div>
    ${isFiniteNum(s.purifying_bh_q) ? `<div>Purifying BH q = <b>${fmtNum(s.purifying_bh_q, 3)}</b> &bull; FDR Call: <b>${escHtml(getSiteFdrFamily(s))}</b></div>` : `<div>FDR Call: <b>${escHtml(getSiteFdrFamily(s))}</b></div>`}
    <div>Rates: <b>&alpha; = ${fmtNum(s.alpha, 2)}</b>, <b>&beta;<sub>perv</sub> = ${fmtNum(s.beta_pervasive, 2)}</b>, <b>&beta;<sup>+</sup> = ${fmtNum(s.beta_plus, 2)}</b></div>
    <div>FEL p = <b>${fmtP(s.fel_p_value)}</b> &bull; dFEL p = <b>${fmtP(s.dfel_p_value)}</b> &bull; MEME p = <b>${fmtP(s.meme_p_value)}</b></div>
    <div>Convergence: <b>${s.max_convergent_transitions || 0} lineages (&rarr; ${escHtml(s.dominant_target_aa)})</b>, N<sub>eff</sub> = ${fmtNum(s.effective_aa_alphabet, 2)}</div>
    <div>Homology PP = <b>${fmtNum(s.column_homology_posterior, 3)}</b> &bull; Gaps = <b>${fmtNum((s.gap_fraction || 0) * 100, 1)}%</b> ${s.artifact_eliminated ? '<br><b style="color:#f87171;">[Indel Artifact Suppressed]</b>' : ''}</div>
    <div style="margin-top:4px;color:#94a3b8;font-size:11px;">Click to open full Site Forensics Drawer</div>
  `;
  showTooltip(evt, html);
}

// ============================================================================
// 3. TAB 2: STAGE 0-2 INTEGRITY, HOMOLOGY & RETICULATION FORENSICS
// ============================================================================
function renderIntegrityTab() {
  const bridges = DATA.recombination_bridges || [];
  const nRouted = bridges.filter(b => b.routed_to_spr_tree === true).length;
  document.getElementById('bridgeCountPill').textContent = `${bridges.length} Candidate(s) / ${nRouted} Routed`;
  document.getElementById('bridgeCountPill').className = 'pill ' + (bridges.length > 0 ? 'pill-warn' : 'pill-ok');

  if (bridges.length === 0) {
    document.getElementById('bridgesContainer').innerHTML = `<div style="padding:14px;color:var(--muted);">No localized recombination or paralog conversion bridges exceeded the routing threshold (all segments consistent with the single species/gene tree).</div>`;
  } else {
    document.getElementById('bridgesContainer').innerHTML = `
      <div class="table-wrap">
        <table>
          <thead><tr><th>Recipient Clade (u)</th><th>Donor Target (v)</th><th class="num">Codon Window</th><th class="num">Segment &Delta;lnL</th><th class="num">p-value</th><th>SPR Routed</th></tr></thead>
          <tbody>
            ${bridges.map(b => `
              <tr>
                <td><b>${escHtml(b.clade_u)}</b></td>
                <td><b>${escHtml(b.target_v)}</b></td>
                <td class="num">${b.peak_start_codon}–${b.peak_end_codon}</td>
                <td class="num" style="color:#c2410c;font-weight:700;">+${fmtNum(b.segment_delta_log_l, 2)}</td>
                <td class="num">${fmtP(b.p_value)}</td>
                <td><span class="pill ${b.routed_to_spr_tree ? 'pill-warn' : 'pill-neu'}">${b.routed_to_spr_tree ? 'Routed' : 'Audit Only'}</span></td>
              </tr>
            `).join('')}
          </tbody>
        </table>
      </div>
    `;
  }

  const artSites = (DATA.site_atlas || []).filter(s => s.artifact_eliminated);
  const aln = DATA.alignment_and_network || {};
  document.getElementById('artifactCountPill').textContent = `${artSites.length} Suppressed`;
  document.getElementById('artifactCountPill').className = 'pill ' + (artSites.length > 0 ? 'pill-prop' : 'pill-ok');

  document.getElementById('artifactContainer').innerHTML = `
    <div class="kv-grid" style="margin-bottom:10px;">
      <div class="kv-box"><div class="k">Option 1 Joint lnL (MG94 + Indel)</div><div class="v">${fmtNum(aln.option1_joint_log_l, 1)}</div></div>
      <div class="kv-box"><div class="k">Mean / Min Homology Posterior PP</div><div class="v">${fmtNum(aln.option5_mean_column_posterior, 4)} / ${fmtNum(aln.option5_min_column_posterior, 3)}</div></div>
    </div>
    <div style="font-size:12px;color:var(--ink-2);margin-bottom:6px;">
      <b>Indel-Window / Low-Homology False-Positive Sites Eliminated (${artSites.length}):</b>
    </div>
    <div>
      ${artSites.length === 0
        ? `<span style="color:var(--muted);font-size:12px;">Zero alignment-artifact sites detected.</span>`
        : artSites.map(s => `<span class="site-chip" onclick="openSiteDrawer(${s.site})" title="PP=${fmtNum(s.column_homology_posterior,3)}, Gap=${fmtNum(s.gap_fraction*100,1)}%">Codon ${s.site} (PP=${fmtNum(s.column_homology_posterior, 2)})</span>`).join('')}
    </div>
  `;

  // Domains & Synonymous Constraint Islands
  const domains = DATA.spatial_domains || [];
  const islands = DATA.synonymous_constraint_islands || [];
  document.getElementById('domainsAndIslandsContainer').innerHTML = `
    <div style="font-weight:700;font-size:12px;margin-bottom:6px;">1D Selective Domains (${domains.length}):</div>
    <div class="table-wrap" style="margin-bottom:12px;">
      <table>
        <thead><tr><th>Codons</th><th>Domain Type</th><th class="num">Mean &omega;</th><th class="num">Mean &alpha;</th><th class="num">Mean &beta;</th><th class="num">Gap%</th><th class="num">Mean N<sub>eff</sub></th></tr></thead>
        <tbody>
          ${domains.map(d => `
            <tr>
              <td class="num"><b>${d.start_codon}–${d.end_codon}</b></td>
              <td><span class="pill ${(d.domain_type||'').includes('Purifying') ? 'pill-neg' : ((d.domain_type||'').includes('Hyper') ? 'pill-diff' : 'pill-prop')}">${escHtml(d.domain_type)}</span></td>
              <td class="num">${fmtNum(d.mean_omega, 2)}</td>
              <td class="num">${fmtNum(d.mean_alpha, 2)}</td>
              <td class="num">${fmtNum(d.mean_beta, 2)}</td>
              <td class="num">${fmtNum((d.mean_gap_fraction || 0) * 100, 1)}%</td>
              <td class="num">${fmtNum(d.mean_n_eff, 2)}</td>
            </tr>
          `).join('')}
        </tbody>
      </table>
    </div>
    <div style="font-weight:700;font-size:12px;margin-bottom:6px;">Synonymous Constraint Islands (${islands.length}):</div>
    ${islands.length === 0
      ? `<div style="color:var(--muted);font-size:12px;">No statistically significant synonymous constraint islands detected.</div>`
      : `<div class="table-wrap"><table><thead><tr><th>Codons</th><th class="num">Island &alpha;</th><th class="num">Gene &alpha;</th><th class="num">Suppression Ratio</th><th class="num">Z-Score</th><th class="num">p-value</th></tr></thead><tbody>
          ${islands.map(isl => `<tr><td class="num"><b>${isl.start_codon}–${isl.end_codon}</b></td><td class="num">${fmtNum(isl.mean_alpha, 3)}</td><td class="num">${fmtNum(isl.gene_mean_alpha, 2)}</td><td class="num">${fmtNum(isl.suppression_ratio, 3)}</td><td class="num">${fmtNum(isl.z_score, 2)}</td><td class="num">${fmtP(isl.p_value)}</td></tr>`).join('')}
        </tbody></table></div>`}
  `;

  // Mutational Context & Coevolution
  const mca = DATA.mutational_context_alert || {};
  const coev = DATA.coevolution_pairs || [];
  document.getElementById('contextAndCoevContainer').innerHTML = `
    <div class="kv-grid" style="margin-bottom:10px;">
      <div class="kv-box"><div class="k">CpG Selected Sites (Enrichment)</div><div class="v">${mca.cpg_driven_selected_sites || 0} / ${mca.num_selected_sites_evaluated || 0} (${fmtNum(mca.cpg_enrichment_fold, 1)}x, p=${fmtP(mca.cpg_fisher_p)})</div></div>
      <div class="kv-box"><div class="k">APOBEC Motif Selected Sites</div><div class="v">${mca.apobec_driven_selected_sites || 0}</div></div>
    </div>
    <div style="margin-bottom:10px;font-size:12px;">
      <b>Flagged CpG Selected Codons:</b> ${(mca.flagged_cpg_sites || []).length === 0 ? 'None' : mca.flagged_cpg_sites.map(c => `<span class="site-chip" onclick="openSiteDrawer(${c})">Codon ${c}</span>`).join('')}
    </div>
    <div style="font-weight:700;font-size:12px;margin-bottom:6px;">Epistatic Co-Mutating Site Pairs (${coev.length}):</div>
    ${coev.length === 0
      ? `<div style="color:var(--muted);font-size:12px;">No epistatic coevolution pairs reported (enable with <code>--coevolution</code>).</div>`
      : `<div class="table-wrap"><table><thead><tr><th>Site Pair</th><th class="num">Shared Branches</th><th class="num">Cosine r</th><th class="num">p (BH q)</th><th>Top Co-Mutating Lineages</th></tr></thead><tbody>
          ${coev.map(cp => `<tr><td><span class="site-chip" onclick="openSiteDrawer(${cp.site_i})">${cp.site_i}</span> &harr; <span class="site-chip" onclick="openSiteDrawer(${cp.site_j})">${cp.site_j}</span></td><td class="num">${fmtNum(cp.shared_branches, 1)}</td><td class="num">${fmtNum(cp.cosine_similarity, 2)}</td><td class="num">${fmtP(cp.p_value)} (${fmtNum(cp.bh_q_value, 2)})</td><td>${escHtml(cp.top_co_mutating_branches)}</td></tr>`).join('')}
        </tbody></table></div>`}
  `;

  renderHierarchicalDossier();
  renderAdmissionTable();
}

function renderHierarchicalDossier() {
  const h = DATA.hierarchical;
  const card = document.getElementById('hierarchicalDossierCard');
  if (!h || !card) return;
  card.style.display = '';
  const bubs = h.horizon_bubbles || [];
  const fshifts = h.frameshifts_repaired || [];
  document.getElementById('hierarchicalCountPill').textContent =
    `Comp ${h.active_component_id ?? 0}/${h.components_total ?? 1} · ${bubs.length} Bubble(s) · ${fshifts.length} Frameshift(s)`;

  let html = `
    <div class="kv-grid" style="margin-bottom:12px;">
      <div class="kv-box"><div class="k">Archive Mode / Columns</div><div class="v">${escHtml(h.mode || 'codon')} (${h.num_columns || 0} cols)</div></div>
      <div class="kv-box"><div class="k">Global Core Columns</div><div class="v">${h.num_global_fine_cols || 0} (mean PP=${fmtNum(h.mean_core_posterior, 3)})</div></div>
      <div class="kv-box"><div class="k">Clade-Local / Private</div><div class="v">${h.num_clade_local_cols || 0} / ${h.num_lineage_private_cols || 0}</div></div>
      <div class="kv-box"><div class="k">Horizon Bubbles / Frameshifts</div><div class="v">${bubs.length} / ${fshifts.length}</div></div>
    </div>
  `;

  if (fshifts.length > 0) {
    html += `
      <div style="font-weight:700;font-size:12px;margin:10px 0 6px;">Repaired Frameshifts (${fshifts.length}):</div>
      <div class="table-wrap" style="margin-bottom:12px;">
        <table>
          <thead><tr><th>Taxon</th><th class="num">NT Pos</th><th class="num">Approx Codon</th><th class="num">Phase Shift</th><th class="num">MDL Gain (nats)</th></tr></thead>
          <tbody>
            ${fshifts.map(f => `
              <tr>
                <td><b>${escHtml(f.seq_name)}</b></td>
                <td class="num">${f.nt_pos}</td>
                <td class="num">${f.approx_codon_pos}</td>
                <td class="num"><span class="pill pill-warn">+${f.phase_shift} nt</span></td>
                <td class="num">${fmtNum(f.mdl_gain_nats, 2)}</td>
              </tr>
            `).join('')}
          </tbody>
        </table>
      </div>
    `;
  }

  if (bubs.length > 0) {
    html += `
      <div style="font-weight:700;font-size:12px;margin:10px 0 6px;">Horizon Bubbles &amp; Clade Transitions (${bubs.length}):</div>
      <div class="table-wrap">
        <table>
          <thead><tr><th>Split (Left vs Right)</th><th class="num">Spans</th><th>Dominant Class</th><th class="num">Length Diff (MW p)</th><th class="num">Charge/Res g (MW p)</th><th class="num">Hydro g (MW p)</th></tr></thead>
          <tbody>
            ${bubs.map(b => {
              const ft = b.feature_tests || {};
              const fl = ft.length_tokens || ft.length_nt || {};
              const fc = ft.net_charge_per_res || {};
              const fh = ft.mean_hydropathy || {};
              return `
                <tr>
                  <td><b>${escHtml(b.left_clade_label || ('Node ' + b.left_node_id))}</b> (n=${b.left_clade_size}) vs <b>${escHtml(b.right_clade_label || ('Node ' + b.right_node_id))}</b> (n=${b.right_clade_size})</td>
                  <td class="num">${b.left_col_span} vs ${b.right_col_span}</td>
                  <td><span class="pill pill-prop">${escHtml(b.dominant_biophys_class || '—')}</span></td>
                  <td class="num">${fmtNum(fl.delta_mean, 1)} (p=${fmtP(fl.mann_whitney_p)})</td>
                  <td class="num">${fmtNum(fc.hedges_g, 2)} (p=${fmtP(fc.mann_whitney_p)})</td>
                  <td class="num">${fmtNum(fh.hedges_g, 2)} (p=${fmtP(fh.mann_whitney_p)})</td>
                </tr>
              `;
            }).join('')}
          </tbody>
        </table>
      </div>
    `;
  } else {
    html += `<div style="color:var(--muted);font-size:12px;">No horizon bubbles recorded in active hierarchical component.</div>`;
  }

  document.getElementById('hierarchicalDossierContainer').innerHTML = html;
}

function renderAdmissionTable() {
  const adm = DATA.input_admission_audit || {};
  const taxa = adm.taxa || [];
  const q = (document.getElementById('admSearch')?.value || '').toLowerCase();
  const st = document.getElementById('admStatusFilter')?.value || 'ALL';

  const filtered = taxa.filter(t => {
    const statusUp = (t.status || '').toUpperCase();
    if (st === 'QUARANTINED' && !statusUp.includes('QUARANTIN')) return false;
    if (st === 'RESCUED' && !t.reverse_complemented && (t.frame_offset || 0) === 0) return false;
    if (st === 'ADMITTED' && statusUp.includes('QUARANTIN')) return false;
    if (q && !`${t.name} ${t.status} ${t.reason}`.toLowerCase().includes(q)) return false;
    return true;
  });

  document.getElementById('admissionTableContainer').innerHTML = `
    <table>
      <thead>
        <tr>
          <th>Sequence / Assembly</th>
          <th>Admission Status</th>
          <th class="num">Codon Length</th>
          <th class="num">Frame Offset (RC)</th>
          <th class="num">Internal Stops</th>
          <th class="num">Max Homology Z</th>
          <th class="num">Max AA Identity</th>
          <th>Diagnostic Reason</th>
        </tr>
      </thead>
      <tbody>
        ${filtered.map(t => {
          const isQ = (t.status || '').toUpperCase().includes('QUARANTIN');
          return `
            <tr>
              <td><b>${escHtml(t.name)}</b></td>
              <td><span class="pill ${isQ ? 'pill-pos' : 'pill-ok'}">${escHtml(t.status)}</span></td>
              <td class="num">${t.codon_length || 0}</td>
              <td class="num">${t.frame_offset || 0}${t.reverse_complemented ? ' (RC)' : ''}</td>
              <td class="num">${t.internal_stops_frame0 || 0}</td>
              <td class="num">${fmtNum(t.max_homology_z, 1)}</td>
              <td class="num">${fmtNum((t.max_aa_identity || 0) * 100, 1)}%</td>
              <td>${escHtml(t.reason || 'Admitted in-frame')}</td>
            </tr>
          `;
        }).join('')}
      </tbody>
    </table>
  `;
}

// ============================================================================
// 4. TAB 3: INTERACTIVE ZERO-DEPENDENCY SVG PHYLOGRAM & LINEAGE TABLE
// ============================================================================
function parseNewick(nwk) {
  if (!nwk) return null;
  let i = 0;
  const n = nwk.length;
  let autoId = 1;
  function skipWs() { while (i < n && /\s/.test(nwk[i])) i++; }
  function skipComment() {
    if (i >= n || nwk[i] !== '[') return;
    let depth = 0;
    while (i < n) {
      if (nwk[i] === '[') depth++;
      else if (nwk[i] === ']') { depth--; if (depth === 0) { i++; break; } }
      i++;
    }
  }
  function skipWsAndComments() {
    while (i < n) {
      if (/\s/.test(nwk[i])) i++;
      else if (nwk[i] === '[') skipComment();
      else break;
    }
  }
  function readTag() {
    if (i >= n || nwk[i] !== '{') return '';
    i++; // '{'
    let t = '';
    while (i < n && nwk[i] !== '}') t += nwk[i++];
    if (i < n && nwk[i] === '}') i++;
    return t.trim();
  }
  function parseSubtree() {
    skipWsAndComments();
    const node = { children: [], name: '', length: 0.0, tag: '' };
    if (i < n && nwk[i] === '(') {
      i++; // '('
      while (true) {
        node.children.push(parseSubtree());
        skipWsAndComments();
        if (i < n && nwk[i] === ',') { i++; continue; }
        if (i < n && nwk[i] === ')') { i++; break; }
        break;
      }
    }
    skipWsAndComments();
    // Parse optional quoted/unquoted name, {TAG}, and [&&NHX...] comments
    let rawName = '';
    while (i < n && !/[,():;]/.test(nwk[i])) {
      if (nwk[i] === "'") {
        i++; // opening quote
        while (i < n) {
          if (nwk[i] === "'") {
            if (i + 1 < n && nwk[i + 1] === "'") {
              rawName += "'";
              i += 2;
            } else {
              i++; // closing quote
              break;
            }
          } else {
            rawName += nwk[i++];
          }
        }
      } else if (nwk[i] === '[') {
        skipComment();
      } else if (nwk[i] === '{') {
        const tg = readTag();
        if (tg && !node.tag) node.tag = tg;
      } else {
        rawName += nwk[i++];
      }
    }
    rawName = rawName.trim();
    node.name = rawName || `Node_${autoId++}`;
    skipWsAndComments();
    if (i < n && nwk[i] === ':') {
      i++;
      let lenStr = '';
      while (i < n && !/[,();]/.test(nwk[i])) {
        if (nwk[i] === '[') {
          skipComment();
        } else if (nwk[i] === '{') {
          const tg = readTag();
          if (tg && !node.tag) node.tag = tg;
        } else {
          lenStr += nwk[i++];
        }
      }
      const v = parseFloat(lenStr);
      node.length = Number.isFinite(v) ? Math.max(0.0, v) : 0.0;
    }
    skipWsAndComments();
    return node;
  }
  const root = parseSubtree();
  root.isRoot = true;
  return root;
}

const parsedTreeRoot = parseNewick((DATA.alignment_and_network || {}).tree_newick || (DATA.alignment_and_network || {}).extended_newick || '');

function gc3Color(gcPct) {
  // Smooth blue (30% GC3) -> teal (55%) -> amber (75%) -> crimson (95%)
  const t = Math.max(0, Math.min(1, (gcPct - 30) / 65));
  if (t < 0.4) {
    const u = t / 0.4;
    const r = Math.round(37 + u * (13 - 37));
    const g = Math.round(99 + u * (148 - 99));
    const b = Math.round(235 + u * (136 - 235));
    return `rgb(${r},${g},${b})`;
  } else {
    const u = (t - 0.4) / 0.6;
    const r = Math.round(13 + u * (220 - 13));
    const g = Math.round(148 + u * (38 - 148));
    const b = Math.round(136 + u * (38 - 136));
    return `rgb(${r},${g},${b})`;
  }
}

function renderPhylogram() {
  if (!parsedTreeRoot) return;
  const mode = document.getElementById('treeColorMode')?.value || 'gc3';
  const showBridges = document.getElementById('treeShowBridges')?.checked ?? true;
  const useCladogram = document.getElementById('treeCladogram')?.checked ?? false;
  const rowH = parseInt(document.getElementById('treeRowHeight')?.value || '15', 10);
  const searchQ = (document.getElementById('branchSearch')?.value || '').toLowerCase();

  // Legend update
  const leg = document.getElementById('treeLegendBar');
  if (mode === 'gc3') {
    leg.innerHTML = `<b>GC3% Color Scale:</b> <span style="color:#2563eb;font-weight:700;">&#9644; 30% (AT-Rich)</span> <span style="color:#0d9488;font-weight:700;">&#9644; 55% (Mid)</span> <span style="color:#ea580c;font-weight:700;">&#9644; 75% (GC-Rich)</span> <span style="color:#dc2626;font-weight:700;">&#9644; 95% (Ultra-GC3)</span>`;
  } else if (mode === 'absrel') {
    leg.innerHTML = `<b>aBSREL Episodic Selection:</b> <span style="color:#dc2626;font-weight:700;">&#9644; Holm-corrected q &le; 0.05</span> <span style="color:#ea580c;font-weight:700;">&#9644; Nominal p &le; 0.05</span> <span style="color:#94a3b8;font-weight:700;">&#9644; Background (p &gt; 0.05)</span>`;
  } else if (mode === 'relax') {
    leg.innerHTML = `<b>RELAX Selection Intensity K<sub>b</sub>:</b> <span style="color:#dc2626;font-weight:700;">&#9644; Intensified (K &gt; 1, p &le; 0.05)</span> <span style="color:#2563eb;font-weight:700;">&#9644; Relaxed (K &lt; 1, p &le; 0.05)</span> <span style="color:#94a3b8;font-weight:700;">&#9644; Neutral / Unchanged</span>`;
  } else if (mode === 'lof') {
    leg.innerHTML = `<b>Core-Invasion / Loss-of-Constraint Audit:</b> <span style="color:#dc2626;font-weight:700;">&#9644; Verified Pseudogene / Dispersed LoF</span> <span style="color:#f59e0b;font-weight:700;">&#9644; Localized Stop-Free Cluster (Assembly / Exon Alert)</span> <span style="color:#94a3b8;font-weight:700;">&#9644; Intact Core Constraint</span>`;
  } else {
    const groups = (DATA.clade_macro_regime || {}).regime_groups || [];
    if (groups.length > 2) {
      const palette = ['#7c3aed', '#ea580c', '#2563eb', '#db2777', '#059669', '#0d9488'];
      const items = groups.map((g, idx) => {
        const isRef = /^(r|ref|reference|bg|background)$/i.test(g.name || '');
        const col = isRef ? '#0d9488' : palette[idx % palette.length];
        return `<span style="color:${col};font-weight:700;">&#9644; ${escHtml(g.name)} (${g.num_branches || 0})</span>`;
      }).join(' ');
      leg.innerHTML = `<b>Macro-Regime Partition:</b> ${items}`;
    } else {
      leg.innerHTML = `<b>Macro-Regime Partition:</b> <span style="color:#7c3aed;font-weight:700;">&#9644; Test / Foreground Clade</span> <span style="color:#0d9488;font-weight:700;">&#9644; Reference Clade</span>`;
    }
  }

  // Assign leaf y-positions and x-depths
  let leafIdx = 0;
  let maxDepth = 0;
  const nodeByName = {};

  function layoutPass(nd, depthSubs, depthClado) {
    const bp = branchByName[nd.name];
    const blRaw = bp ? bp.branch_length_subs : nd.length;
    const bl = Number.isFinite(blRaw) ? blRaw : 0;
    nd.effLen = useCladogram ? (nd.isRoot ? 0 : 1.0) : (nd.isRoot ? 0 : Math.max(0.0005, bl));
    nd.xStart = depthSubs;
    nd.xEnd = depthSubs + nd.effLen;
    if (nd.xEnd > maxDepth) maxDepth = nd.xEnd;
    nodeByName[nd.name] = nd;

    if (!nd.children || nd.children.length === 0) {
      nd.y = leafIdx * rowH + 24;
      leafIdx++;
    } else {
      nd.children.forEach(ch => layoutPass(ch, nd.xEnd, depthClado + 1));
      const ys = nd.children.map(c => c.y);
      nd.y = 0.5 * (Math.min(...ys) + Math.max(...ys));
    }
  }
  layoutPass(parsedTreeRoot, 0, 0);

  const numLeaves = Math.max(1, leafIdx);
  const W = 1320;
  const H = Math.max(280, numLeaves * rowH + 44);
  const padL = 24, padR = 260;
  const treeW = W - padL - padR;
  const xScale = maxDepth > 0 ? treeW / maxDepth : 1;

  let svg = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}" style="display:block;">`;

  function branchStroke(nd) {
    const bp = branchByName[nd.name];
    if (!bp) return { col: '#94a3b8', w: 1.6 };
    if (mode === 'gc3') {
      return { col: gc3Color(finiteOr(bp.gc_cp3, 0.5) * 100), w: 2.3 };
    } else if (mode === 'absrel') {
      if (pAtMost(bp.absrel_holm_p, 0.05)) return { col: '#dc2626', w: 3.4 };
      if (pAtMost(bp.absrel_p_value, 0.05)) return { col: '#ea580c', w: 2.8 };
      return { col: '#cbd5e1', w: 1.5 };
    } else if (mode === 'relax') {
      if ((bp.relax_call || '').includes('Intensified')) return { col: '#dc2626', w: 3.0 };
      if ((bp.relax_call || '').includes('Relaxed')) return { col: '#2563eb', w: 3.0 };
      return { col: '#cbd5e1', w: 1.5 };
    } else if (mode === 'lof') {
      if (bp.lof_flagged) return { col: '#dc2626', w: 3.6 };
      if (bp.constraint_anomaly_tier === 'Localized_Core_Cluster_Suspect' || (bp.lof_bayes_factor || 0) >= 10) return { col: '#f59e0b', w: 2.8 };
      return { col: '#cbd5e1', w: 1.5 };
    } else {
      const groups = (DATA.clade_macro_regime || {}).regime_groups || [];
      if (groups.length > 2) {
        const palette = ['#7c3aed', '#ea580c', '#2563eb', '#db2777', '#059669', '#0d9488'];
        const mrLow = (bp.macro_regime || '').toLowerCase();
        const gIdx = groups.findIndex(g => (g.name || '').toLowerCase() === mrLow);
        if (gIdx >= 0) {
          const isRef = /^(r|ref|reference|bg|background)$/i.test(groups[gIdx].name || '');
          return { col: isRef ? '#0d9488' : palette[gIdx % palette.length], w: isRef ? 1.8 : 2.8 };
        }
        return { col: '#94a3b8', w: 1.5 };
      }
      const isTest = (bp.macro_regime || '').toLowerCase().includes('test') || (bp.macro_regime || '').toLowerCase().includes('fg');
      return { col: isTest ? '#7c3aed' : '#0d9488', w: isTest ? 2.8 : 1.8 };
    }
  }

  function drawSubtree(nd) {
    const x1 = padL + nd.xStart * xScale;
    const x2 = padL + nd.xEnd * xScale;
    const y = nd.y;
    const st = branchStroke(nd);
    const isSel = selectedBranchName === nd.name;
    const isMatch = searchQ && nd.name.toLowerCase().includes(searchQ);

    if (!nd.isRoot) {
      svg += `<line x1="${x1}" y1="${y}" x2="${x2}" y2="${y}" stroke="${isSel ? '#0f172a' : st.col}" stroke-width="${isSel ? st.w + 1.8 : st.w}" stroke-linecap="round" style="cursor:pointer;" data-branch="${escHtml(nd.name)}" onmousemove="hoverBranch(event, this.getAttribute('data-branch'))" onmouseout="hideTooltip()" onclick="selectBranch(this.getAttribute('data-branch'))"/>`;
      svg += `<circle cx="${x2}" cy="${y}" r="${isSel || isMatch ? 4.2 : 2.4}" fill="${isMatch ? '#ea580c' : st.col}" style="cursor:pointer;" data-branch="${escHtml(nd.name)}" onmousemove="hoverBranch(event, this.getAttribute('data-branch'))" onmouseout="hideTooltip()" onclick="selectBranch(this.getAttribute('data-branch'))"/>`;
    }

    if (nd.children && nd.children.length > 0) {
      const yMin = Math.min(...nd.children.map(c => c.y));
      const yMax = Math.max(...nd.children.map(c => c.y));
      svg += `<line x1="${x2}" y1="${yMin}" x2="${x2}" y2="${yMax}" stroke="#94a3b8" stroke-width="1.4"/>`;
      nd.children.forEach(drawSubtree);
    } else {
      const bp = branchByName[nd.name];
      let badge = '';
      if (bp) {
        if (mode === 'gc3') badge = ` (${fmtNum((bp.gc_cp3 || 0) * 100, 0)}% GC3)`;
        else if (mode === 'absrel' && pAtMost(bp.absrel_p_value, 0.05)) badge = ` [ω+=${fmtNum(bp.omega_plus, 1)}, p=${fmtP(bp.absrel_p_value)}]`;
        else if (mode === 'relax' && pAtMost(bp.relax_p_value, 0.05)) badge = ` [K=${fmtNum(bp.relax_k, 2)}]`;
        else if (mode === 'lof' && bp.lof_flagged) badge = ` [LoF / Pseudogene]`;
        else if (mode === 'lof' && bp.constraint_anomaly_tier === 'Localized_Core_Cluster_Suspect') badge = ` [Assembly Alert]`;
      }
      const fontW = (isSel || isMatch) ? '800' : '500';
      const fillCol = isMatch ? '#c2410c' : '#0f172a';
      svg += `<text x="${x2 + 6}" y="${y + 3.5}" font-size="${Math.min(12, Math.max(9.5, rowH - 3))}" font-weight="${fontW}" fill="${fillCol}" style="cursor:pointer;" data-branch="${escHtml(nd.name)}" onmousemove="hoverBranch(event, this.getAttribute('data-branch'))" onmouseout="hideTooltip()" onclick="selectBranch(this.getAttribute('data-branch'))">${escHtml(nd.name)}${escHtml(badge)}</text>`;
    }
  }
  drawSubtree(parsedTreeRoot);

  // Stage 2 Recombination Bridge Arcs overlay
  if (showBridges) {
    (DATA.recombination_bridges || []).forEach(b => {
      const uNd = nodeByName[b.clade_u];
      const vNd = nodeByName[b.target_v];
      if (uNd && vNd) {
        const xU = padL + uNd.xEnd * xScale, yU = uNd.y;
        const xV = padL + vNd.xEnd * xScale, yV = vNd.y;
        const cx = Math.max(xU, xV) + 45;
        const cy = 0.5 * (yU + yV);
        svg += `<path d="M ${xU} ${yU} Q ${cx} ${cy} ${xV} ${yV}" fill="none" stroke="#ea580c" stroke-width="2.2" stroke-dasharray="5,4"/>`;
      }
    });
  }

  svg += `</svg>`;
  document.getElementById('treeSvgContainer').innerHTML = svg;
}

function hoverBranch(evt, brName) {
  const bp = branchByName[brName];
  if (!bp) {
    showTooltip(evt, `<b>${escHtml(brName)}</b>`);
    return;
  }
  const html = `
    <div style="font-weight:800;font-size:13px;margin-bottom:4px;">Branch: ${escHtml(bp.branch_name)} ${bp.is_leaf ? '(Leaf)' : '(Internal)'}</div>
    <div>Length: <b>${fmtNum(bp.branch_length_subs, 4)} subs/site</b>${bp.synonymous_subs_per_site != null && bp.nonsynonymous_subs_per_site != null ? ` (syn: <b>${fmtNum(bp.synonymous_subs_per_site, 4)}</b>, nonsyn: <b>${fmtNum(bp.nonsynonymous_subs_per_site, 4)}</b>)` : ''} &bull; Macro-Regime: <b>${escHtml(bp.macro_regime)}</b></div>
    <div>GC3 Drift Regime: <b>${escHtml(bp.compositional_regime)}</b> (CP3 GC = <b>${fmtNum((bp.gc_cp3 || 0) * 100, 1)}%</b>)</div>
    <div>aBSREL: <b>&omega;<sup>+</sup> = ${fmtNum(bp.omega_plus, 2)}</b> (${fmtNum((bp.weight_plus || 0) * 100, 1)}%), p = <b>${fmtP(bp.absrel_p_value)}</b> (Holm p = ${fmtP(bp.absrel_holm_p)})</div>
    <div>RELAX: <b>K<sub>b</sub> = ${fmtNum(bp.relax_k, 2)}</b>, p = <b>${fmtP(bp.relax_p_value)}</b> (<b>${escHtml(bp.relax_call)}</b>)</div>
    <div>Core Subs: Obs = <b>${fmtNum(bp.core_nonsyn_observed, 1)}</b> vs Exp = <b>${fmtNum(bp.core_nonsyn_expected, 2)}</b>, LoF BF = <b>${fmtNum(bp.lof_bayes_factor, 1)}</b> ${bp.lof_flagged ? `<b style="color:#f87171;">[${escHtml(bp.constraint_anomaly_tier || 'LoF ALERT')}]</b>` : (bp.constraint_anomaly_tier === 'Localized_Core_Cluster_Suspect' ? '<b style="color:#fbbf24;">[Assembly / Exon Alert (Stop-Free)]</b>' : '')}</div>
  `;
  showTooltip(evt, html);
}

function selectBranch(brName) {
  selectedBranchName = brName;
  renderPhylogram();
  renderBranchTable();
  const row = document.getElementById('br-row-' + brName);
  if (row) row.scrollIntoView({ behavior: 'smooth', block: 'center' });
}

function sortBranches(key) {
  if (branchSortKey === key) branchSortAsc = !branchSortAsc;
  else { branchSortKey = key; branchSortAsc = (key === 'branch_name' || key.includes('p_value')); }
  renderBranchTable();
}

function renderBranchTable() {
  const q = (document.getElementById('branchSearch')?.value || '').toLowerCase();
  const flt = document.getElementById('branchFilter')?.value || 'ALL';
  let list = (DATA.branch_profiles || []).filter(bp => {
    if (flt === 'ABSREL_SIG' && !pAtMost(bp.absrel_p_value, 0.05)) return false;
    if (flt === 'LOF_ALERT' && !bp.lof_flagged && bp.constraint_anomaly_tier !== 'Localized_Core_Cluster_Suspect' && (bp.lof_bayes_factor || 0) < 10) return false;
    if (flt === 'RELAX_SHIFT' && !pAtMost(bp.relax_p_value, 0.05)) return false;
    if (flt === 'LEAVES' && !bp.is_leaf) return false;
    if (flt === 'INTERNAL' && bp.is_leaf) return false;
    if (q && !`${bp.branch_name} ${bp.compositional_regime} ${bp.macro_regime} ${bp.relax_call}`.toLowerCase().includes(q)) return false;
    return true;
  });

  list.sort((a, b) => {
    const va = a[branchSortKey], vb = b[branchSortKey];
    if (typeof va === 'string' || typeof vb === 'string') {
      const sa = String(va ?? ''), sb = String(vb ?? '');
      return branchSortAsc ? sa.localeCompare(sb) : sb.localeCompare(sa);
    }
    const fa = isFiniteNum(va), fb = isFiniteNum(vb);
    if (!fa && !fb) return 0;
    if (!fa) return 1;
    if (!fb) return -1;
    return branchSortAsc ? (va - vb) : (vb - va);
  });

  document.getElementById('branchTableBody').innerHTML = list.map(bp => {
    const inv = (bp.core_invaded_sites || []).map(c => `<span class="site-chip" onclick="event.stopPropagation(); openSiteDrawer(${c})">${c}</span>`).join('');
    const isSel = selectedBranchName === bp.branch_name;
    let tierPill = '';
    if (bp.constraint_anomaly_tier === 'Verified_Pseudogene') tierPill = '<span class="pill pill-pos">Verified Pseudogene</span>';
    else if (bp.constraint_anomaly_tier === 'Dispersed_Core_Relaxation') tierPill = '<span class="pill pill-pos">Dispersed LoF</span>';
    else if (bp.constraint_anomaly_tier === 'Localized_Core_Cluster_Suspect') tierPill = '<span class="pill pill-warn">Assembly / Exon Alert (Stop-Free)</span>';
    else if (bp.lof_flagged) tierPill = '<span class="pill pill-pos">LoF Alert</span>';
    return `
      <tr id="br-row-${escHtml(bp.branch_name)}" class="${isSel ? 'row-selected' : ''}" data-branch="${escHtml(bp.branch_name)}" onclick="selectBranch(this.getAttribute('data-branch'))">
        <td><b>${escHtml(bp.branch_name)}</b> ${tierPill}</td>
        <td>${escHtml(bp.macro_regime)}</td>
        <td class="num">${fmtNum(bp.branch_length_subs, 4)}</td>
        <td class="num">${fmtNum((bp.gc_cp3 || 0) * 100, 1)}% <span class="pill pill-neu">${escHtml(bp.compositional_regime)}</span></td>
        <td class="num">${fmtNum(bp.omega_plus, 2)} (${fmtNum((bp.weight_plus || 0) * 100, 0)}%)</td>
        <td class="num">${pAtMost(bp.absrel_p_value, 0.05) ? `<b style="color:#dc2626;">${fmtP(bp.absrel_p_value)}</b>` : fmtP(bp.absrel_p_value)} (${fmtNum(bp.absrel_holm_p, 3)} / ${fmtNum(bp.absrel_bh_q, 3)})</td>
        <td class="num">${fmtNum(bp.relax_k, 2)}</td>
        <td class="num">${fmtP(bp.relax_p_value)} <span class="pill ${(bp.relax_call||'').includes('Intens') ? 'pill-pos' : ((bp.relax_call||'').includes('Relax') ? 'pill-neg' : 'pill-neu')}">${escHtml(bp.relax_call)}</span></td>
        <td class="num">${fmtNum(bp.core_nonsyn_observed, 1)} (${fmtNum(bp.core_nonsyn_expected, 2)})</td>
        <td class="num">${fmtNum(bp.lof_bayes_factor, 1)} (${fmtP(bp.lof_p_value)})</td>
        <td>${inv || '—'}</td>
      </tr>
    `;
  }).join('');
}

// ============================================================================
// 5. TAB 4: STAGE 5 SITE, dFEL & CONVERGENCE EXPLORER
// ============================================================================
function renderSitesTab() {
  const sites = DATA.site_atlas || [];
  const fdrThr = getFdrThreshold();
  const fdrLbl = fmtNum(fdrThr, 2);
  const presets = [
    { id: 'ALL', label: `All Codons (${sites.length})` },
    { id: 'SIMES_FDR', label: `FDR q ≤ ${fdrLbl} (${sites.filter(s => isSiteFdrSignificant(s, fdrThr)).length})` },
    { id: 'SIMES_FDR_DIV', label: `Diversifying FDR q ≤ ${fdrLbl} (${sites.filter(s => getSiteFdrFamily(s, fdrThr) === 'diversifying').length})` },
    { id: 'SIMES_FDR_PUR', label: `Purifying FDR q ≤ ${fdrLbl} (${sites.filter(s => getSiteFdrFamily(s, fdrThr) === 'purifying').length})` },
    { id: 'EPISODIC', label: `Episodic Diversifying (${sites.filter(s => (s.classification || '').includes('Episodic')).length})` },
    { id: 'PERVASIVE_POS', label: `Pervasive Diversifying (${sites.filter(s => (s.classification || '').includes('Pervasive') && (s.classification || '').includes('Diversifying')).length})` },
    { id: 'OLIGO_BAL', label: `Oligo-Allelic Balancing (${sites.filter(s => (s.classification || '').includes('Balancing') || s.toggle_regime === 'oligo_balancing').length})` },
    { id: 'DFEL_DISCORD', label: `dFEL vs FEL Discordant (${sites.filter(isDfelDiscordant).length})` },
    { id: 'ARTIFACT_ELIM', label: `Artifact Eliminated (${sites.filter(s => s.artifact_eliminated).length})` },
    { id: 'CONVERGENT', label: `Convergent / Toggle (${sites.filter(s => (!(s.exchangeability_mode || '').startsWith('Constrained Toggle') && (s.max_convergent_transitions || 0) >= 3) || (s.classification || '').includes('Toggle')).length})` },
    { id: 'PURIFYING', label: `Purifying (${sites.filter(s => (s.classification || '').includes('Purifying')).length})` },
    { id: 'CPG_APOBEC', label: `CpG / APOBEC Context (${sites.filter(s => s.cpg_hypermutable_context || s.apobec_motif_context).length})` }
  ];

  document.getElementById('siteFilterPills').innerHTML = presets.map(p => `
    <button class="filter-pill ${currentSiteFilter === p.id ? 'active' : ''}" onclick="setSiteFilter('${p.id}')">${escHtml(p.label)}</button>
  `).join('');

  renderDfelComparisonPlot();
  renderConvergenceLollipopPlot();
  renderSiteTable();
}

function setSiteFilter(fid) {
  currentSiteFilter = fid;
  renderSitesTab();
}

function renderDfelComparisonPlot() {
  const sites = DATA.site_atlas || [];
  const W = 640, H = 260, padL = 54, padR = 24, padT = 20, padB = 42;
  const pw = W - padL - padR, ph = H - padT - padB;
  const pThr = getPThreshold();
  const pLbl = fmtNum(pThr, 2);
  const lrtCrit = chi2Df1Crit(pThr);
  const maxLrt = Math.max(8.0, lrtCrit * 1.25, ...sites.map(s => Math.min(25, Math.max(s.fel_lrt || 0, s.dfel_lrt || 0))));
  const xOf = v => padL + (Math.min(maxLrt, v) / maxLrt) * pw;
  const yOf = v => padT + ph - (Math.min(maxLrt, v) / maxLrt) * ph;
  const thrX = xOf(lrtCrit), thrY = yOf(lrtCrit);

  let svg = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="auto" style="display:block;">`;
  svg += `<line x1="${padL}" y1="${padT + ph}" x2="${padL + pw}" y2="${padT}" stroke="#cbd5e1" stroke-width="1.2" stroke-dasharray="4,4"/>`;
  svg += `<line x1="${thrX}" y1="${padT}" x2="${thrX}" y2="${padT + ph}" stroke="#dc2626" stroke-width="1" stroke-dasharray="3,3"/>`;
  svg += `<line x1="${padL}" y1="${thrY}" x2="${padL + pw}" y2="${thrY}" stroke="#dc2626" stroke-width="1" stroke-dasharray="3,3"/>`;
  svg += `<text x="${padL + 6}" y="${thrY - 6}" font-size="10" font-weight="700" fill="#15803d">Unmasked by dFEL (dFEL p ≤ ${pLbl}, FEL &gt; ${pLbl})</text>`;
  svg += `<text x="${thrX + 6}" y="${padT + ph - 8}" font-size="10" font-weight="700" fill="#b45309">Suppressed by dFEL</text>`;

  sites.forEach(s => {
    const fx = xOf(s.fel_lrt || 0);
    const dy = yOf(s.dfel_lrt || 0);
    const unmasked = pAtMost(s.dfel_p_value, pThr) && pAbove(s.fel_p_value, pThr);
    const suppressed = pAtMost(s.fel_p_value, pThr) && pAbove(s.dfel_p_value, pThr);
    const isDiv = (s.beta_pervasive || 0) > (s.alpha || 0);
    let col = '#94a3b8', r = 3.2;
    if (unmasked) { col = isDiv ? '#dc2626' : '#2563eb'; r = 5.2; }
    else if (suppressed) { col = '#f59e0b'; r = 4.8; }
    svg += `<circle cx="${fx}" cy="${dy}" r="${r}" fill="${col}" stroke="#0f172a" stroke-width="0.6" opacity="0.88" style="cursor:pointer;" onmousemove="hoverCodon(event, ${s.site})" onmouseout="hideTooltip()" onclick="openSiteDrawer(${s.site})"/>`;
  });

  svg += `<line x1="${padL}" y1="${padT + ph}" x2="${padL + pw}" y2="${padT + ph}" stroke="#334155"/>`;
  svg += `<line x1="${padL}" y1="${padT}" x2="${padL}" y2="${padT + ph}" stroke="#334155"/>`;
  svg += `<text x="${padL + pw / 2}" y="${H - 8}" text-anchor="middle" font-size="11" font-weight="700" fill="#1e293b">Stationary FEL LRT (capped at ${fmtNum(maxLrt, 0)})</text>`;
  svg += `<text x="15" y="${padT + ph / 2}" transform="rotate(-90 15 ${padT + ph / 2})" text-anchor="middle" font-size="11" font-weight="700" fill="#1e293b">Directional dFEL LRT</text>`;
  svg += `</svg>`;
  document.getElementById('dfelPlotContainer').innerHTML = svg;
}

function renderConvergenceLollipopPlot() {
  const sites = DATA.site_atlas || [];
  const C = sites.length || 1;
  const convSites = sites.filter(s => (s.max_convergent_transitions || 0) >= 2);
  const maxConv = Math.max(5, ...convSites.map(s => s.max_convergent_transitions || 0));

  const W = 640, H = 260, padL = 48, padR = 20, padT = 24, padB = 42;
  const pw = W - padL - padR, ph = H - padT - padB;
  const xOf = c => padL + ((c - 0.5) / C) * pw;
  const yOf = m => padT + ph - (m / (maxConv * 1.12)) * ph;

  let svg = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="auto" style="display:block;">`;
  svg += `<line x1="${padL}" y1="${padT + ph}" x2="${padL + pw}" y2="${padT + ph}" stroke="#334155"/>`;
  svg += `<line x1="${padL}" y1="${padT}" x2="${padL}" y2="${padT + ph}" stroke="#334155"/>`;

  // Top 5 convergent sites get automatic callout labels
  const top5 = [...convSites].sort((a, b) => {
    const ca = isFiniteNum(a.max_convergent_transitions) ? a.max_convergent_transitions : -Infinity;
    const cb = isFiniteNum(b.max_convergent_transitions) ? b.max_convergent_transitions : -Infinity;
    if (ca !== cb) return cb - ca;
    const pa = isFiniteNum(a.exchangeability_p_value) ? a.exchangeability_p_value : Infinity;
    const pb = isFiniteNum(b.exchangeability_p_value) ? b.exchangeability_p_value : Infinity;
    return pa - pb;
  }).slice(0, 5);
  const topSet = new Set(top5.map(s => s.site));

  convSites.forEach(s => {
    const xx = xOf(s.site);
    const yy = yOf(s.max_convergent_transitions);
    const nlp = Math.min(10, -Math.log10(Math.max(finiteOr(s.exchangeability_p_value, 1.0), 1e-10)));
    const col = nlp >= 4 ? '#dc2626' : (nlp >= 2 ? '#7c3aed' : '#0d9488');
    svg += `<line x1="${xx}" y1="${padT + ph}" x2="${xx}" y2="${yy}" stroke="#94a3b8" stroke-width="1.2"/>`;
    svg += `<circle cx="${xx}" cy="${yy}" r="${topSet.has(s.site) ? 5.2 : 3.6}" fill="${col}" stroke="#0f172a" stroke-width="0.7" style="cursor:pointer;" onmousemove="hoverCodon(event, ${s.site})" onmouseout="hideTooltip()" onclick="openSiteDrawer(${s.site})"/>`;
    if (topSet.has(s.site)) {
      svg += `<text x="${xx}" y="${Math.max(12, yy - 7)}" text-anchor="middle" font-size="9.5" font-weight="800" fill="#0f172a">C${s.site}→${escHtml(s.dominant_target_aa)} (${s.max_convergent_transitions})</text>`;
    }
  });

  svg += `<text x="${padL + pw / 2}" y="${H - 8}" text-anchor="middle" font-size="11" font-weight="700" fill="#1e293b">Codon Position (1 to ${C})</text>`;
  svg += `<text x="15" y="${padT + ph / 2}" transform="rotate(-90 15 ${padT + ph / 2})" text-anchor="middle" font-size="11" font-weight="700" fill="#1e293b">Convergent Lineages</text>`;
  svg += `</svg>`;
  document.getElementById('convPlotContainer').innerHTML = svg;
}

function getFilteredSortedSites() {
  const q = (document.getElementById('siteSearchInput')?.value || '').toLowerCase();
  const fdrThr = getFdrThreshold();
  let list = (DATA.site_atlas || []).filter(s => {
    const cls = s.classification || '';
    if (currentSiteFilter === 'SIMES_FDR' && !isSiteFdrSignificant(s, fdrThr)) return false;
    if (currentSiteFilter === 'SIMES_FDR_DIV' && getSiteFdrFamily(s, fdrThr) !== 'diversifying') return false;
    if (currentSiteFilter === 'SIMES_FDR_PUR' && getSiteFdrFamily(s, fdrThr) !== 'purifying') return false;
    if (currentSiteFilter === 'EPISODIC' && !cls.includes('Episodic')) return false;
    if (currentSiteFilter === 'PERVASIVE_POS' && !(cls.includes('Pervasive') && cls.includes('Diversifying'))) return false;
    if (currentSiteFilter === 'OLIGO_BAL' && !cls.includes('Balancing') && s.toggle_regime !== 'oligo_balancing') return false;
    if (currentSiteFilter === 'DFEL_DISCORD' && !isDfelDiscordant(s)) return false;
    if (currentSiteFilter === 'ARTIFACT_ELIM' && !s.artifact_eliminated) return false;
    if (currentSiteFilter === 'CONVERGENT' && ((s.exchangeability_mode || '').startsWith('Constrained Toggle') || (s.max_convergent_transitions || 0) < 3) && !cls.includes('Toggle')) return false;
    if (currentSiteFilter === 'PURIFYING' && !cls.includes('Purifying')) return false;
    if (currentSiteFilter === 'CPG_APOBEC' && !s.cpg_hypermutable_context && !s.apobec_motif_context) return false;
    if (q) {
      const hay = `${s.site} ${s.classification} ${s.spatial_domain} ${s.key_property_driver} ${(s.top_episodic_branches || []).join(' ')} ${s.dominant_target_aa}`.toLowerCase();
      if (!hay.includes(q)) return false;
    }
    return true;
  });

  list.sort((a, b) => {
    const va = a[siteSortKey], vb = b[siteSortKey];
    if (typeof va === 'string' || typeof vb === 'string') {
      const sa = String(va ?? ''), sb = String(vb ?? '');
      return siteSortAsc ? sa.localeCompare(sb) : sb.localeCompare(sa);
    }
    const fa = isFiniteNum(va), fb = isFiniteNum(vb);
    if (!fa && !fb) return 0;
    if (!fa) return 1;
    if (!fb) return -1;
    return siteSortAsc ? (va - vb) : (vb - va);
  });
  return list;
}

function sortSites(key) {
  if (siteSortKey === key) siteSortAsc = !siteSortAsc;
  else { siteSortKey = key; siteSortAsc = (key === 'site' || key.includes('p_value') || key.includes('omnibus')); }
  renderSiteTable();
}

function renderSiteTable() {
  const list = getFilteredSortedSites();
  const pThr = getPThreshold();
  document.getElementById('siteAtlasTableBody').innerHTML = list.map(s => {
    const pillCls = getClassificationPillClass(s.classification);
    const unmasked = pAtMost(s.dfel_p_value, pThr) && pAbove(s.fel_p_value, pThr);
    const suppressed = pAtMost(s.fel_p_value, pThr) && pAbove(s.dfel_p_value, pThr);
    const brs = (s.top_episodic_branches || []).slice(0, 3).join(', ');
    const fdrFam = getSiteFdrFamily(s);
    let badges = '';
    if (fdrFam === 'diversifying') badges += `<span class="pill pill-pos" style="margin-right:4px;">FDR: Div</span>`;
    else if (fdrFam === 'purifying') badges += `<span class="pill pill-neg" style="margin-right:4px;">FDR: Pur</span>`;
    if (s.artifact_eliminated) badges += `<span class="pill pill-prop" style="margin-right:4px;">Artifact Suppressed</span>`;
    if (unmasked) badges += `<span class="pill pill-ok" style="margin-right:4px;">dFEL Unmasked</span>`;
    if (suppressed) badges += `<span class="pill pill-warn" style="margin-right:4px;">dFEL Suppressed</span>`;
    if (s.cpg_hypermutable_context) badges += `<span class="pill pill-warn" style="margin-right:4px;">CpG</span>`;
    if (s.apobec_motif_context) badges += `<span class="pill pill-warn" style="margin-right:4px;">APOBEC</span>`;

    return `
      <tr class="${selectedCodon === s.site ? 'row-selected' : ''}" onclick="openSiteDrawer(${s.site})">
        <td class="num"><b>${s.site}</b></td>
        <td><span class="pill ${pillCls}">${escHtml(s.classification)}</span></td>
        <td>${escHtml(s.spatial_domain)}${s.in_synonymous_island ? ' <span class="pill pill-ok">SynIsl</span>' : ''}</td>
        <td class="num">${fmtNum(s.column_homology_posterior, 3)} (${fmtNum((s.gap_fraction || 0) * 100, 0)}%)</td>
        <td class="num">${fmtP(s.simes_omnibus_p)} (${fmtNum(s.simes_omnibus_q, 3)})</td>
        <td class="num">${fmtNum(s.alpha, 2)}</td>
        <td class="num">${fmtNum(s.beta_pervasive, 2)}</td>
        <td class="num">${pAtMost(s.fel_p_value, pThr) ? `<b>${fmtP(s.fel_p_value)}</b>` : fmtP(s.fel_p_value)}</td>
        <td class="num">${pAtMost(s.dfel_p_value, pThr) ? `<b style="color:#2563eb;">${fmtP(s.dfel_p_value)}</b>` : fmtP(s.dfel_p_value)}</td>
        <td class="num">${pAtMost(s.meme_p_value, pThr) ? `<b style="color:#dc2626;">${fmtP(s.meme_p_value)}</b>` : fmtP(s.meme_p_value)} (${fmtNum(s.beta_plus, 1)})</td>
        <td class="num">${fmtNum(s.effective_aa_alphabet, 2)} / ${fmtNum(s.expected_neutral_n_eff, 2)}</td>
        <td class="num">${s.max_convergent_transitions || 0} (${escHtml(s.dominant_target_aa)})</td>
        <td>${badges}${escHtml(brs || s.key_property_driver || '—')}</td>
      </tr>
    `;
  }).join('');
}

// ============================================================================
// 6. SLIDE-OVER SITE FORENSICS DRAWER & EXPORTS
// ============================================================================
function openSiteDrawer(siteNum) {
  const s = siteByNumber[siteNum];
  if (!s) return;
  selectedCodon = siteNum;
  document.getElementById('drawerTitle').innerHTML = `Codon ${s.site} &bull; <span class="pill ${getClassificationPillClass(s.classification)}">${escHtml(s.classification)}</span>`;

  const pThr = getPThreshold();
  const unmasked = pAtMost(s.dfel_p_value, pThr) && pAbove(s.fel_p_value, pThr);
  const suppressed = pAtMost(s.fel_p_value, pThr) && pAbove(s.dfel_p_value, pThr);

  document.getElementById('drawerContent').innerHTML = `
    <div style="margin-bottom:14px;">
      <div style="font-size:11.5px;font-weight:800;text-transform:uppercase;color:var(--muted);">1. Omnibus Verdict &amp; Spatial Context</div>
      <div class="kv-grid">
        <div class="kv-box"><div class="k">Diversifying Simes p (BH q)</div><div class="v">${fmtP(s.simes_omnibus_div_p ?? s.simes_omnibus_p)} (q = ${fmtNum(s.simes_omnibus_div_q ?? s.simes_omnibus_q, 3)})</div></div>
        <div class="kv-box"><div class="k">Purifying p (BH q) &bull; FDR Call</div><div class="v">${fmtP(s.purifying_p_value)} (q = ${fmtNum(s.purifying_bh_q, 3)}) &bull; ${escHtml(getSiteFdrFamily(s))}</div></div>
        <div class="kv-box"><div class="k">1D Selective Domain</div><div class="v">${escHtml(s.spatial_domain)}</div></div>
        <div class="kv-box"><div class="k">Active Topology</div><div class="v">${escHtml(s.active_topology_label || 'Primary Tree')}</div></div>
        <div class="kv-box"><div class="k">POA Homology PP (Gaps)</div><div class="v">${fmtNum(s.column_homology_posterior, 3)} (${fmtNum((s.gap_fraction || 0) * 100, 1)}%)</div></div>
      </div>
      ${s.artifact_eliminated ? `<div style="margin-top:8px;padding:8px 10px;background:#f0fdfa;border:1px solid #5eead4;border-radius:6px;color:#0f766e;font-weight:700;font-size:12px;">&#10003; Alignment / Indel Error-Sink Mitigation: Spurious rigid-alignment positive selection call was suppressed at this codon.</div>` : ''}
    </div>

    <div style="margin-bottom:14px;">
      <div style="font-size:11.5px;font-weight:800;text-transform:uppercase;color:var(--muted);">2. Pervasive Selection: Stationary FEL vs. Non-Reversible dFEL</div>
      <div class="kv-grid">
        <div class="kv-box"><div class="k">Synonymous Rate &alpha;</div><div class="v">${fmtNum(s.alpha, 3)}</div></div>
        <div class="kv-box"><div class="k">Pervasive Nonsyn &beta;<sub>perv</sub></div><div class="v">${fmtNum(s.beta_pervasive, 3)}</div></div>
        <div class="kv-box"><div class="k">Stationary FEL LRT (p / q)</div><div class="v">${fmtNum(s.fel_lrt, 2)} (${fmtP(s.fel_p_value)} / ${fmtNum(s.fel_bh_q, 2)})</div></div>
        <div class="kv-box"><div class="k">Directional dFEL LRT (p / q)</div><div class="v">${fmtNum(s.dfel_lrt, 2)} (${fmtP(s.dfel_p_value)} / ${fmtNum(s.dfel_bh_q, 2)})</div></div>
      </div>
      ${unmasked ? `<div style="margin-top:8px;padding:7px 10px;background:#eff6ff;border:1px solid #93c5fd;border-radius:6px;color:#1d4ed8;font-weight:700;font-size:12px;">&#9733; Unmasked by Non-Reversible dFEL: Missed by stationary FEL (p = ${fmtP(s.fel_p_value)}), significant after GC3 drift correction (p = ${fmtP(s.dfel_p_value)}).</div>` : ''}
      ${suppressed ? `<div style="margin-top:8px;padding:7px 10px;background:#fffbeb;border:1px solid #fcd34d;border-radius:6px;color:#b45309;font-weight:700;font-size:12px;">&#9888; Stationary FEL False Call Suppressed by dFEL: Stationary FEL p = ${fmtP(s.fel_p_value)} &rarr; Non-reversible dFEL p = ${fmtP(s.dfel_p_value)}.</div>` : ''}
    </div>

    <div style="margin-bottom:14px;">
      <div style="font-size:11.5px;font-weight:800;text-transform:uppercase;color:var(--muted);">3. Episodic Diversifying Selection (MEME)</div>
      <div class="kv-grid">
        <div class="kv-box"><div class="k">Episodic &beta;<sup>+</sup> (Weight w<sup>+</sup>)</div><div class="v">${fmtNum(s.beta_plus, 2)} (${fmtNum((s.weight_plus || 0) * 100, 1)}%)</div></div>
        <div class="kv-box"><div class="k">MEME LRT (p / BH q)</div><div class="v">${fmtNum(s.meme_lrt, 2)} (${fmtP(s.meme_p_value)} / ${fmtNum(s.meme_bh_q, 2)})</div></div>
        <div class="kv-box"><div class="k">Episodic Branches (EBF &ge; 10)</div><div class="v">${s.num_episodic_branches || 0} (Max EBF = ${fmtNum(s.max_branch_ebf, 1)})</div></div>
        <div class="kv-box"><div class="k">Background &beta;<sup>&minus;</sup></div><div class="v">${fmtNum(s.beta_minus, 3)}</div></div>
      </div>
      <div style="margin-top:8px;font-size:12px;">
        <b>Driving Branches (click to locate on Phylogram):</b><br>
        ${(s.top_episodic_branches || []).length === 0 ? '<span style="color:var(--muted);">None with EBF &ge; 10</span>' : s.top_episodic_branches.map(b => `<span class="site-chip" data-branch="${escHtml(b)}" onclick="closeSiteDrawer(); switchTab('tab-tree'); selectBranch(this.getAttribute('data-branch'));">${escHtml(b)}</span>`).join('')}
      </div>
    </div>

    <div style="margin-bottom:14px;">
      <div style="font-size:11.5px;font-weight:800;text-transform:uppercase;color:var(--muted);">4. Exchangeability, Toggles &amp; Convergent Evolution</div>
      <div class="kv-grid">
        <div class="kv-box"><div class="k">Exchangeability Mode</div><div class="v">${escHtml(s.exchangeability_mode || '—')}</div></div>
        <div class="kv-box"><div class="k">Nonsyn Substitutions (M<sub>s</sub>)</div><div class="v">${fmtNum(s.expected_nonsyn_subs, 1)}</div></div>
        <div class="kv-box"><div class="k">Observed N<sub>eff</sub> vs Neutral E[N<sub>eff</sub>]</div><div class="v">${fmtNum(s.effective_aa_alphabet, 2)} vs ${fmtNum(s.expected_neutral_n_eff, 2)}</div></div>
        <div class="kv-box"><div class="k">Max Convergent Lineages (AA)</div><div class="v">${s.max_convergent_transitions || 0} (&rarr; ${escHtml(s.dominant_target_aa)})</div></div>
        <div class="kv-box"><div class="k">Pair Concentration</div><div class="v">${fmtNum((s.pair_concentration || 0) * 100, 1)}%</div></div>
        <div class="kv-box"><div class="k">Exchangeability p (BH q)</div><div class="v">${fmtP(s.exchangeability_p_value)} (${fmtNum(s.exchangeability_bh_q, 2)})</div></div>
        <div class="kv-box"><div class="k">TOGGLE Repertoire (&omega;<sub>in</sub> / &omega;<sub>out</sub>)</div><div class="v">${escHtml(s.toggle_active_set || '—')} (${fmtNum(s.toggle_omega_in, 2)} / ${fmtNum(s.toggle_omega_out, 3)})</div></div>
        <div class="kv-box"><div class="k">TOGGLE p<sub>super</sub> / p<sub>closed</sub></div><div class="v">${fmtP(s.toggle_p_super)} / ${fmtP(s.toggle_p_closed)}</div></div>
        <div class="kv-box"><div class="k">Shared Depth (Fitch Sw.)</div><div class="v">${fmtNum((s.toggle_frac_depth_shared || 0) * 100, 0)}% (${s.toggle_parsimony_in || 0} sw)</div></div>
      </div>
      <div style="margin-top:8px;font-size:12px;"><b>Mechanism Summary:</b> ${escHtml(s.key_property_driver || 'Consistent with neutral amino-acid breadth')}</div>
    </div>
    ${(DATA.clade_macro_regime || {}).triggered ? (() => {
      const rb = s.regime_betas || {};
      const betaCards = Object.keys(rb).length > 0
        ? Object.entries(rb).map(([k, v]) => `<div class="kv-box"><div class="k">&beta; (${escHtml(k)})</div><div class="v">${fmtNum(v, 3)}</div></div>`).join('')
        : `<div class="kv-box"><div class="k">&beta;<sub>test</sub> vs &beta;<sub>ref</sub></div><div class="v">${fmtNum(s.beta_test, 3)} vs ${fmtNum(s.beta_reference, 3)}</div></div>`;
      return `
        <div style="margin-bottom:14px;">
          <div style="font-size:11.5px;font-weight:800;text-transform:uppercase;color:var(--muted);">5. Macro-Regime Differential Selection (Contrast-FEL)</div>
          <div class="kv-grid">
            <div class="kv-box"><div class="k">Contrast-FEL LRT (p / BH q)</div><div class="v">${fmtNum(s.contrast_fel_lrt, 2)} (${fmtP(s.contrast_fel_p_value)} / ${fmtNum(s.contrast_fel_bh_q, 2)})</div></div>
            <div class="kv-box"><div class="k">Top Contrast</div><div class="v">${escHtml(s.top_contrast || '—')}</div></div>
            ${betaCards}
          </div>
        </div>
      `;
    })() : ''}
  `;

  document.getElementById('drawerBackdrop').classList.add('open');
  document.getElementById('siteDrawer').classList.add('open');
}

function closeSiteDrawer() {
  document.getElementById('drawerBackdrop').classList.remove('open');
  document.getElementById('siteDrawer').classList.remove('open');
}

function stepSiteDrawer(delta) {
  if (!selectedCodon) return;
  const C = (DATA.site_atlas || []).length;
  let next = selectedCodon + delta;
  if (next < 1) next = C;
  if (next > C) next = 1;
  openSiteDrawer(next);
}

function exportSiteCSV() {
  const list = getFilteredSortedSites();
  const cols = ['site','classification','spatial_domain','column_homology_posterior','gap_fraction','simes_omnibus_div_p','simes_omnibus_div_q','rate_simes_bh_q','simes_omnibus_p','simes_omnibus_q','purifying_p_value','purifying_bh_q','fdr_significant','fdr_family','alpha','beta_pervasive','fel_lrt','fel_p_value','dfel_lrt','dfel_p_value','beta_plus','weight_plus','meme_lrt','meme_p_value','effective_aa_alphabet','expected_neutral_n_eff','max_convergent_transitions','dominant_target_aa','exchangeability_raw_p_value','exchangeability_p_value','artifact_eliminated'];
  const rows = [cols.join(',')];
  list.forEach(s => {
    rows.push(cols.map(k => JSON.stringify(s[k] ?? '')).join(','));
  });
  const blob = new Blob([rows.join('\n')], { type: 'text/csv;charset=utf-8;' });
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob);
  a.download = `${DATASET_LABEL}.walrus_sites.csv`;
  a.click();
}

function downloadEmbeddedJSON() {
  const raw = document.getElementById('walrus-data').textContent;
  const blob = new Blob([raw], { type: 'application/json' });
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob);
  a.download = `${DATASET_LABEL}.CHARACTERIZE.json`;
  a.click();
}

// Initialize all views on load
renderHeaderAndRibbon();
renderOverviewTab();
renderIntegrityTab();
renderBranchTable();
renderSitesTab();
</script>
</body>
</html>
)WALRUS_HTML";
        return html.str();
    }

    static std::string render_standalone_html(const CharacterizeResult& res, const std::string& dataset_label) {
        return render_standalone_html_from_json_string(to_json(res), dataset_label);
    }

private:
    CharacterizeResult run_unified_tensor_characterization(JointAlignResult&& ja_res) {
        (void)Tree::normalize_internal_label_mode(settings.internal_nodes_mode);
        std::vector<std::pair<std::string, std::vector<std::string>>> parsed_label_groups;
        std::vector<std::string> csv_group_order;
        if (!settings.label_map_file.empty()) {
            parsed_label_groups = Tree::parse_label_map_file(settings.label_map_file);
            csv_group_order.reserve(parsed_label_groups.size());
            for (const auto& grp : parsed_label_groups) {
                csv_group_order.push_back(grp.first);
            }
        }

        CharacterizeResult res;
        res.joint_align = std::move(ja_res);

        const Alignment& aln = res.joint_align.map_alignment;
        const Tree& tree = res.joint_align.optimized_tree;
        size_t N = aln.num_taxa;
        size_t C = aln.num_codons;
        const auto& gcode = *(aln.code ? aln.code : GeneticCode::universal());
        int S = gcode.num_sense_codons;

        // ---------------------------------------------------------------------
        // Step 1: Objective Alignment Quality Evaluation (Options 1, 3 & 5)
        //         + Ohmic Wheatstone Recombination Segment Localization & Routing
        // ---------------------------------------------------------------------
        if (!settings.quiet) {
            Panel::print_step(
                1, 4,
                "Stage 1-3 (Phase I): Homology, Indel & Reticulation Audit",
                "Options 1/3/5 Alignment Objective • Ohmic Wheatstone Segment Routing"
            );
        }
        // Fit shared baseline GTR + MG94 parameters once (or warm-start from JointAlign result)
        Tree reconciled_tree = tree;
        LikelihoodEngine::reconcile_tree_leaf_names(reconciled_tree, aln);
        MG94Parameters mg_params;
        GTRParameters baseline_gtr_params;
        Tree work_tree = reconciled_tree;
        if (res.joint_align.has_fitted_baseline) {
            mg_params = res.joint_align.fitted_mg94_params;
            baseline_gtr_params = res.joint_align.fitted_gtr_params;
            work_tree = reconciled_tree;
        } else {
            GTRFitter gtr_fitter(reconciled_tree, aln);
            auto gtr_fit = gtr_fitter.fit();
            baseline_gtr_params = gtr_fit.params;
            mg_params.theta_AC = gtr_fit.params.theta_AC;
            mg_params.theta_AT = gtr_fit.params.theta_AT;
            mg_params.theta_CG = gtr_fit.params.theta_CG;
            mg_params.theta_CT = gtr_fit.params.theta_CT;
            mg_params.theta_GT = gtr_fit.params.theta_GT;

            MG94Fitter mg_fitter(gtr_fit.tree, aln);
            auto mg_fit = mg_fitter.fit_omega_and_scale(1.0, mg_params);
            mg_params.alpha = 1.0;
            mg_params.beta = mg_fit.x_opt(0);
            work_tree = mg_fit.tree;
        }

        {
            const bool has_precomp_pp = !res.joint_align.site_homology_posteriors.empty();
            std::vector<std::pair<std::string, Alignment>> cands = {{"MAP_Alignment", aln}};
            JointAlignSettings eval_s;
            eval_s.quiet = true;
            auto evals = JointAlignEngine::evaluate_candidate_alignments(
                cands, std::nullopt, eval_s, &mg_params, &work_tree, !has_precomp_pp
            );
            if (!evals.empty()) {
                res.alignment_objective = evals[0];
                if (has_precomp_pp) {
                    Scalar sum_pp = 0.0, min_pp = 1.0;
                    for (Scalar p : res.joint_align.site_homology_posteriors) {
                        sum_pp += p;
                        min_pp = std::min(min_pp, p);
                    }
                    res.alignment_objective.mean_column_posterior =
                        sum_pp / static_cast<Scalar>(res.joint_align.site_homology_posteriors.size());
                    res.alignment_objective.min_column_posterior = min_pp;
                }
            }
        }

        MG94Matrix mg94_base;
        mg94_base.update(mg_params, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, gcode);
        Scalar conv = (mg94_base.scale_factor > 1e-12) ? (3.0 / mg94_base.scale_factor) : 1.0;
        Vector pi_codon = aln.codon_frequencies_f3x4;
        std::vector<size_t> leaf_to_taxon = LikelihoodEngine::build_leaf_to_taxon_map(work_tree, aln);

        if (!parsed_label_groups.empty()) {
            work_tree.apply_label_map(parsed_label_groups, settings.internal_nodes_mode, settings.label_map_file);
        }

        std::string resolved_fg_spec = settings.foreground_tag;
        if (!resolved_fg_spec.empty()) {
            auto to_low_clean = [](std::string s) {
                size_t a = s.find_first_not_of(" \t\r\n");
                if (a == std::string::npos) return std::string{};
                size_t b = s.find_last_not_of(" \t\r\n");
                s = s.substr(a, b - a + 1);
                if (s.size() >= 2 && s.front() == '{' && s.back() == '}') {
                    s = s.substr(1, s.size() - 2);
                }
                std::transform(s.begin(), s.end(), s.begin(),
                               [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
                return s;
            };
            auto is_fg_syn = [](const std::string& sl) {
                return sl == "fg" || sl == "test" || sl == "foreground" || sl == "t";
            };
            auto is_bg_syn = [](const std::string& sl) {
                return sl == "bg" || sl == "ref" || sl == "reference" || sl == "background" || sl == "r";
            };

            std::vector<std::string> fg_tokens;
            {
                std::stringstream ss(resolved_fg_spec);
                std::string tok;
                while (std::getline(ss, tok, ',')) {
                    std::string tl = to_low_clean(tok);
                    if (!tl.empty()) fg_tokens.push_back(tl);
                }
            }
            bool tag_exists_on_tree = false;
            if (!fg_tokens.empty()) {
                for (const auto& nd : work_tree.nodes) {
                    if (nd.id == work_tree.root_id || nd.model_tag.empty()) continue;
                    std::string mt_low = to_low_clean(nd.model_tag);
                    for (const auto& tok : fg_tokens) {
                        if (mt_low == tok ||
                            (is_fg_syn(tok) && is_fg_syn(mt_low)) ||
                            (is_bg_syn(tok) && is_bg_syn(mt_low))) {
                            tag_exists_on_tree = true;
                            break;
                        }
                    }
                    if (tag_exists_on_tree) break;
                }
            }
            if (!tag_exists_on_tree) {
                work_tree.apply_branch_labels("Foreground", resolved_fg_spec, settings.internal_nodes_mode);
                resolved_fg_spec = "Foreground";
            }
        }

        if (!parsed_label_groups.empty() || !settings.foreground_tag.empty()) {
            auto& opt_tr = res.joint_align.optimized_tree;
            bool direct_match = (opt_tr.nodes.size() == work_tree.nodes.size() &&
                                 opt_tr.root_id == work_tree.root_id);
            if (direct_match) {
                for (size_t i = 0; i < work_tree.nodes.size(); ++i) {
                    if (opt_tr.nodes[i].name != work_tree.nodes[i].name ||
                        opt_tr.nodes[i].is_leaf != work_tree.nodes[i].is_leaf) {
                        direct_match = false;
                        break;
                    }
                }
            }
            if (direct_match) {
                for (size_t i = 0; i < work_tree.nodes.size(); ++i) {
                    opt_tr.nodes[i].model_tag = work_tree.nodes[i].model_tag;
                }
            } else {
                std::vector<uint64_t> z_tax(N, 0ULL);
                uint64_t all_xor = 0ULL;
                for (size_t t = 0; t < N; ++t) {
                    uint64_t z = static_cast<uint64_t>(t + 1) * 0x9E3779B97F4A7C15ULL;
                    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
                    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
                    z_tax[t] = z ^ (z >> 31);
                    all_xor ^= z_tax[t];
                }
                auto build_hashes = [&](const Tree& t_in,
                                        std::vector<uint64_t>& out_h,
                                        std::vector<size_t>& out_sz) {
                    Tree t_tmp = t_in;
                    t_tmp.compute_post_order();
                    auto l2t = LikelihoodEngine::build_leaf_to_taxon_map(t_tmp, aln);
                    out_h.assign(t_tmp.num_nodes(), 0ULL);
                    out_sz.assign(t_tmp.num_nodes(), 0);
                    for (int32_t nid : t_tmp.post_order) {
                        if (nid < 0 || static_cast<size_t>(nid) >= t_tmp.num_nodes()) continue;
                        if (t_tmp.nodes[nid].is_leaf) {
                            if (static_cast<size_t>(nid) < l2t.size() && l2t[nid] < N) {
                                out_h[nid] = z_tax[l2t[nid]];
                                out_sz[nid] = 1;
                            }
                        } else {
                            for (int32_t ch : t_tmp.nodes[nid].children) {
                                if (ch >= 0 && static_cast<size_t>(ch) < out_h.size()) {
                                    out_h[nid] ^= out_h[ch];
                                    out_sz[nid] += out_sz[ch];
                                }
                            }
                        }
                    }
                };
                std::vector<uint64_t> wt_h, opt_h;
                std::vector<size_t> wt_sz, opt_sz;
                build_hashes(work_tree, wt_h, wt_sz);
                build_hashes(opt_tr, opt_h, opt_sz);

                std::unordered_map<uint64_t, std::vector<size_t>> wt_by_h;
                wt_by_h.reserve(work_tree.num_nodes() * 2);
                for (size_t wid = 0; wid < work_tree.num_nodes(); ++wid) {
                    if (static_cast<int32_t>(wid) == work_tree.root_id || wt_sz[wid] == 0) continue;
                    wt_by_h[wt_h[wid]].push_back(wid);
                }

                for (size_t oid = 0; oid < opt_tr.num_nodes(); ++oid) {
                    if (static_cast<int32_t>(oid) == opt_tr.root_id || opt_sz[oid] == 0) continue;
                    const uint64_t h_dir = opt_h[oid];
                    const uint64_t h_cmp = all_xor ^ h_dir;
                    const size_t sz_dir = opt_sz[oid];
                    const size_t sz_cmp = (N >= sz_dir) ? (N - sz_dir) : 0;

                    size_t best_wid = work_tree.num_nodes();
                    auto check_key = [&](uint64_t hk, size_t req_sz, bool require_internal) {
                        auto it = wt_by_h.find(hk);
                        if (it == wt_by_h.end()) return;
                        for (size_t wid : it->second) {
                            if (wt_sz[wid] != req_sz) continue;
                            if (require_internal && work_tree.nodes[wid].is_leaf) continue;
                            if (wid < best_wid) best_wid = wid;
                        }
                    };
                    check_key(h_dir, sz_dir, false);
                    check_key(h_cmp, sz_cmp, true);
                    if (best_wid < work_tree.num_nodes()) {
                        opt_tr.nodes[oid].model_tag = work_tree.nodes[best_wid].model_tag;
                    }
                }
            }
        }

        // Decision 3: Localize Ohmic Wheatstone bridges and store alternate SPR topologies T_{u->v}
        // for any segment with p <= 0.01 so Inside-Outside cavities route through T_{u->v}!
        struct RoutedSegmentTree {
            Tree spr_tree;
            std::vector<size_t> leaf_to_taxon;
            std::string label;
            size_t start_c = 0;
            size_t end_c = 0;
            Scalar segment_delta_log_l = 0.0;
        };
        std::vector<RoutedSegmentTree> routed_spr_trees;
        std::vector<int> site_routed_tree_idx(C, -1);

        if (N >= 4 && C >= 10) {
            std::vector<Matrix> P_base(work_tree.num_nodes());
            for (const auto& nd : work_tree.nodes) {
                if (nd.id != work_tree.root_id && nd.parent_id != INVALID_INDEX) {
                    P_base[nd.id] = mg94_base.transition_matrix(nd.branch_length * conv);
                }
            }
            // Deduplicate codon site columns once for batched BLAS matrix likelihood across Stage 2 SPR screening
            Alignment uniq_aln;
            uniq_aln.taxon_names = aln.taxon_names;
            uniq_aln.num_taxa = N;
            uniq_aln.num_codons = C;
            std::vector<size_t> col_to_pat(C, 0);
            {
                std::unordered_map<std::string, size_t> pat_map;
                pat_map.reserve(C);
                std::string key(N, '\0');
                for (size_t c = 0; c < C; ++c) {
                    for (size_t t = 0; t < N; ++t) {
                        key[t] = static_cast<char>(aln.sequences[t].codons[c] + 2);
                    }
                    auto [it, inserted] = pat_map.emplace(key, uniq_aln.patterns.size());
                    if (inserted) {
                        SitePattern pat;
                        pat.states.resize(N);
                        for (size_t t = 0; t < N; ++t) pat.states[t] = aln.sequences[t].codons[c];
                        pat.weight = 1;
                        uniq_aln.patterns.push_back(std::move(pat));
                    }
                    col_to_pat[c] = it->second;
                }
            }
            const size_t U_pats = uniq_aln.patterns.size();
            LikelihoodEngine::BatchedInsideWorkspace loc_ws;
            std::vector<Scalar> loc_pat_ll(U_pats, 0.0);
            std::vector<Vector> loc_tmp_L;
            std::vector<double> loc_tmp_sc;

            auto eval_cols_batched = [&](const Tree& tr,
                                         const std::vector<size_t>& l2t_tr,
                                         const std::vector<Matrix>& P_tr,
                                         std::vector<Scalar>& out_ll) {
                out_ll.resize(C);
                if (U_pats == 0) {
                    std::fill(out_ll.begin(), out_ll.end(), 0.0);
                    return;
                }
                if (tr.bridges.empty()) {
                    const size_t tile_size = std::min<size_t>(64, std::max<size_t>(1, U_pats));
                    loc_ws.init(tr.num_nodes(), S, tile_size);
                    for (size_t p_start = 0; p_start < U_pats; p_start += tile_size) {
                        size_t p_end = std::min(U_pats, p_start + tile_size);
                        LikelihoodEngine::compute_inside_batch_in_place(
                            tr, uniq_aln, p_start, p_end, l2t_tr, P_tr, mg94_base.pi, S, loc_ws, nullptr
                        );
                        for (size_t p = p_start; p < p_end; ++p) {
                            loc_pat_ll[p] = loc_ws.root_log_L(static_cast<Eigen::Index>(p - p_start));
                        }
                    }
                } else {
                    loc_tmp_L.assign(tr.num_nodes(), Vector::Zero(S));
                    loc_tmp_sc.assign(tr.num_nodes(), 0.0);
                    for (size_t p = 0; p < U_pats; ++p) {
                        loc_pat_ll[p] = FELAnalyzer::compute_pattern_log_likelihood(
                            tr, uniq_aln.patterns[p], l2t_tr, mg94_base, P_tr, loc_tmp_L, loc_tmp_sc
                        );
                    }
                }
                for (size_t c = 0; c < C; ++c) {
                    out_ll[c] = loc_pat_ll[col_to_pat[c]];
                }
            };

            std::vector<Scalar> base_site_ll;
            eval_cols_batched(work_tree, leaf_to_taxon, P_base, base_site_ll);
            std::vector<Scalar> ll_b2_vec(C, 0.0), ll_r1_vec(C, 0.0), ll_r2_vec(C, 0.0);

            // Build work_tree-native candidate SPR moves (u -> v):
            // Map each node on work_tree to its representative leaf taxon index and subtree leaf set.
            std::vector<std::vector<size_t>> wt_leaves(work_tree.num_nodes());
            for (int32_t nid : work_tree.post_order) {
                if (nid < 0 || static_cast<size_t>(nid) >= work_tree.num_nodes()) continue;
                if (work_tree.nodes[nid].is_leaf) {
                    if (nid < static_cast<int32_t>(leaf_to_taxon.size()) && leaf_to_taxon[nid] < N) {
                        wt_leaves[nid].push_back(leaf_to_taxon[nid]);
                    }
                } else {
                    for (int32_t ch : work_tree.nodes[nid].children) {
                        if (ch >= 0 && static_cast<size_t>(ch) < wt_leaves.size()) {
                            wt_leaves[nid].insert(wt_leaves[nid].end(), wt_leaves[ch].begin(), wt_leaves[ch].end());
                        }
                    }
                }
            }

            // Compute pairwise effective resistance bonus on work_tree (supporting both ExactDense and ScalableWoodbury)
            const auto& ohm_net = res.joint_align.ohmic_network;
            bool has_omega = (ohm_net.Omega.rows() == static_cast<Eigen::Index>(N) &&
                              ohm_net.Omega.cols() == static_cast<Eigen::Index>(N)) ||
                             (ohm_net.Z_resistance_coords.rows() > 0 &&
                              ohm_net.taxon_to_super_node.size() == N);

            struct BridgeProposal {
                int32_t u_id;
                int32_t v_id;
                Scalar score;
            };
            std::vector<BridgeProposal> proposals;

            // Source A: Sliding-window codon affinity + Ohmic stretch chords between non-sister nodes on work_tree
            const size_t win_w = std::min<size_t>(30, std::max<size_t>(10, C / 6));
            const size_t win_step = std::max<size_t>(5, win_w / 2);
            const size_t max_u_clade = (N > 128) ? 8 : (N / 2);
            const size_t num_wt_nodes = work_tree.num_nodes();

            // O(1) Euler-tour subtree interval check [tin, tout] + precomputed sibling leaf lists
            std::vector<uint32_t> tin(num_wt_nodes, 0), tout(num_wt_nodes, 0);
            if (work_tree.root_id >= 0 && static_cast<size_t>(work_tree.root_id) < num_wt_nodes) {
                uint32_t timer = 0;
                std::vector<std::pair<int32_t, size_t>> dfs_stk = {{work_tree.root_id, 0}};
                dfs_stk.reserve(num_wt_nodes);
                tin[work_tree.root_id] = ++timer;
                while (!dfs_stk.empty()) {
                    auto& top = dfs_stk.back();
                    const auto& ch_vec = work_tree.nodes[top.first].children;
                    if (top.second < ch_vec.size()) {
                        int32_t cid = ch_vec[top.second++];
                        if (cid >= 0 && static_cast<size_t>(cid) < num_wt_nodes) {
                            tin[cid] = ++timer;
                            dfs_stk.push_back({cid, 0});
                        }
                    } else {
                        tout[top.first] = timer;
                        dfs_stk.pop_back();
                    }
                }
            }
            auto is_in_wt_subtree = [&](int32_t q, int32_t sub_root) -> bool {
                return tin[sub_root] <= tin[q] && tout[q] <= tout[sub_root];
            };

            std::vector<size_t> win_starts;
            for (size_t ws = 0; ws + win_w <= C; ws += win_step) {
                win_starts.push_back(ws);
            }
            const size_t n_wins = win_starts.size();

            std::vector<std::vector<size_t>> node_sib_leaves(num_wt_nodes);
            std::vector<int32_t> cand_u_nodes, cand_v_nodes;
            for (const auto& nd : work_tree.nodes) {
                int32_t id = nd.id;
                if (id == work_tree.root_id || nd.parent_id == INVALID_INDEX) continue;
                int32_t p = nd.parent_id;
                if (p >= 0 && static_cast<size_t>(p) < num_wt_nodes) {
                    auto& sl = node_sib_leaves[id];
                    for (int32_t sib : work_tree.nodes[p].children) {
                        if (sib != id && sib >= 0 && static_cast<size_t>(sib) < wt_leaves.size()) {
                            sl.insert(sl.end(), wt_leaves[sib].begin(), wt_leaves[sib].end());
                        }
                    }
                }
                if (!wt_leaves[id].empty()) {
                    if (wt_leaves[id].size() <= max_u_clade && !node_sib_leaves[id].empty()) {
                        cand_u_nodes.push_back(id);
                    }
                    if (N <= 128 || wt_leaves[id].size() <= 16) {
                        cand_v_nodes.push_back(id);
                    }
                }
            }

            // Precompute stationary donor concordance bonus for each (v, window) once
            std::vector<std::vector<Scalar>> v_donor_bonus(cand_v_nodes.size(), std::vector<Scalar>(n_wins, 0.0));
            #ifdef _OPENMP
            #pragma omp parallel for schedule(static)
            #endif
            for (size_t vi = 0; vi < cand_v_nodes.size(); ++vi) {
                int32_t v = cand_v_nodes[vi];
                const auto& v_sib = node_sib_leaves[v];
                if (v_sib.empty() || wt_leaves[v].empty()) continue;
                const size_t lv0 = wt_leaves[v][0];
                const size_t lvs0 = v_sib[0];
                for (size_t wi = 0; wi < n_wins; ++wi) {
                    const size_t ws = win_starts[wi];
                    int m_vv = 0, v_cnt = 0;
                    for (size_t c = ws; c < ws + win_w; ++c) {
                        int cv = aln.sequences[lv0].codons[c];
                        int cvs = aln.sequences[lvs0].codons[c];
                        if (cv >= 0 && cvs >= 0) {
                            v_cnt++;
                            if (cv == cvs) m_vv++;
                        }
                    }
                    if (v_cnt >= 8) {
                        v_donor_bonus[vi][wi] = 0.25 * (static_cast<Scalar>(m_vv) / static_cast<Scalar>(v_cnt));
                    }
                }
            }

            std::vector<std::optional<BridgeProposal>> u_best_prop(cand_u_nodes.size());
            #ifdef _OPENMP
            #pragma omp parallel for schedule(dynamic, 4)
            #endif
            for (size_t ui = 0; ui < cand_u_nodes.size(); ++ui) {
                const int32_t u = cand_u_nodes[ui];
                const int32_t p_u = work_tree.nodes[u].parent_id;
                const auto& u_leaves = wt_leaves[u];
                const auto& sib_leaves = node_sib_leaves[u];
                const size_t n_lu = u_leaves.size();
                const size_t step_s = (N > 128) ? std::max<size_t>(1, sib_leaves.size() / 4) : 1;

                // Hoist u-vs-sibling window identities out of the donor loop and prune windows
                // where cnt_us < 8 or where (1.0 - id_us) <= 0.08 makes min_leaf_gain > 0.08 impossible.
                std::vector<size_t> active_wins;
                active_wins.reserve(n_wins);
                std::vector<std::vector<Scalar>> u_win_id_us;
                u_win_id_us.reserve(n_wins);

                for (size_t wi = 0; wi < n_wins; ++wi) {
                    const size_t ws = win_starts[wi];
                    std::vector<Scalar> id_us_vec(n_lu, 0.0);
                    bool possible = true;
                    for (size_t li = 0; li < n_lu; ++li) {
                        const size_t lu = u_leaves[li];
                        Scalar sum_us = 0.0, cnt_us = 0.0;
                        for (size_t is = 0; is < sib_leaves.size(); is += step_s) {
                            const size_t ls = sib_leaves[is];
                            for (size_t c = ws; c < ws + win_w; ++c) {
                                int cu = aln.sequences[lu].codons[c];
                                int cs = aln.sequences[ls].codons[c];
                                if (cu >= 0 && cs >= 0) {
                                    cnt_us += 1.0;
                                    if (cu == cs) sum_us += 1.0;
                                }
                            }
                        }
                        if (cnt_us < 8.0) { possible = false; break; }
                        const Scalar id_us = sum_us / cnt_us;
                        if (1.0 - id_us <= 0.08) { possible = false; break; }
                        id_us_vec[li] = id_us;
                    }
                    if (possible) {
                        active_wins.push_back(wi);
                        u_win_id_us.push_back(std::move(id_us_vec));
                    }
                }
                if (active_wins.empty()) continue;

                int32_t best_v = INVALID_INDEX;
                Scalar best_v_score = 0.0;

                for (size_t vi = 0; vi < cand_v_nodes.size(); ++vi) {
                    const int32_t v = cand_v_nodes[vi];
                    const auto& v_nd = work_tree.nodes[v];
                    if (v == u || v == p_u || v_nd.parent_id == p_u) continue;
                    if (is_in_wt_subtree(v, u) || is_in_wt_subtree(u, v)) continue;

                    const auto& v_leaves = wt_leaves[v];
                    const size_t step_v = (N > 128) ? std::max<size_t>(1, v_leaves.size() / 4) : 1;
                    Scalar max_win_gain = 0.0;

                    for (size_t aw = 0; aw < active_wins.size(); ++aw) {
                        const size_t wi = active_wins[aw];
                        const size_t ws = win_starts[wi];
                        const auto& id_us_vec = u_win_id_us[aw];

                        Scalar min_leaf_gain = 1e9;
                        Scalar sum_leaf_gain = 0.0;
                        bool all_leaves_valid = true;

                        for (size_t li = 0; li < n_lu; ++li) {
                            const size_t lu = u_leaves[li];
                            Scalar sum_uv = 0.0, cnt_uv = 0.0;
                            for (size_t iv = 0; iv < v_leaves.size(); iv += step_v) {
                                const size_t lv = v_leaves[iv];
                                for (size_t c = ws; c < ws + win_w; ++c) {
                                    int cu = aln.sequences[lu].codons[c];
                                    int cv = aln.sequences[lv].codons[c];
                                    if (cu >= 0 && cv >= 0) {
                                        cnt_uv += 1.0;
                                        if (cu == cv) sum_uv += 1.0;
                                    }
                                }
                            }
                            if (cnt_uv < 8.0) { all_leaves_valid = false; break; }
                            const Scalar lg = (sum_uv / cnt_uv) - id_us_vec[li];
                            if (lg <= 0.08) { all_leaves_valid = false; break; }
                            min_leaf_gain = std::min(min_leaf_gain, lg);
                            sum_leaf_gain += lg;
                        }
                        if (!all_leaves_valid || min_leaf_gain <= 0.08) continue;

                        const Scalar mean_gain = sum_leaf_gain / static_cast<Scalar>(n_lu);
                        const Scalar win_score = mean_gain + v_donor_bonus[vi][wi];
                        if (win_score > max_win_gain) max_win_gain = win_score;
                    }

                    Scalar ohm_bonus = 0.0;
                    if (has_omega && max_win_gain > 0.0) {
                        const size_t rep_u = u_leaves[0];
                        const size_t rep_v = v_leaves[0];
                        const size_t rep_sib = sib_leaves[0];
                        const Scalar om_uv = ohm_net.taxon_effective_resistance(rep_u, rep_v);
                        const Scalar om_us = ohm_net.taxon_effective_resistance(rep_u, rep_sib);
                        if (om_uv > 1e-6 && om_uv < 1.25 * om_us) {
                            ohm_bonus = 0.10 * (om_us / om_uv);
                        }
                    }

                    const Scalar sc = max_win_gain + ohm_bonus;
                    if (sc > best_v_score) {
                        best_v_score = sc;
                        best_v = v;
                    }
                }
                if (best_v != INVALID_INDEX && best_v_score > 0.15) {
                    u_best_prop[ui] = BridgeProposal{u, best_v, best_v_score};
                }
            }

            for (const auto& opt_p : u_best_prop) {
                if (opt_p.has_value()) proposals.push_back(*opt_p);
            }

            std::sort(proposals.begin(), proposals.end(), [](const auto& a, const auto& b) {
                return a.score > b.score;
            });
            if (proposals.size() > 4) proposals.resize(4);

            const Scalar bonf_factor = static_cast<Scalar>(std::max<size_t>(1, proposals.size()));

            auto apply_bijective_spr_move = [](const Tree& src_tree, int32_t u, int32_t v) -> std::optional<TreeEngine::SPRMoveResult> {
                if (u < 0 || v < 0 || u == v || u == src_tree.root_id || v == src_tree.root_id) {
                    return std::nullopt;
                }
                int32_t p = src_tree.nodes[u].parent_id;
                if (p == INVALID_INDEX || v == p) return std::nullopt;
                // Require binary parent so SPR move is strictly bijective and preserves active branch IDs
                if (src_tree.nodes[p].children.size() != 2) return std::nullopt;
                if (p != src_tree.root_id) {
                    return TreeEngine::apply_spr_move(src_tree, u, v, /*reuse_collapsed_parent=*/true);
                }
                // Check if v is in u's subtree
                std::vector<int32_t> stk = {u};
                while (!stk.empty()) {
                    int32_t curr = stk.back();
                    stk.pop_back();
                    if (curr == v) return std::nullopt;
                    for (int32_t ch : src_tree.nodes[curr].children) stk.push_back(ch);
                }
                int32_t s = (src_tree.nodes[p].children[0] == u)
                          ? src_tree.nodes[p].children[1]
                          : src_tree.nodes[p].children[0];
                if (s == v || src_tree.nodes[s].children.empty()) {
                    return std::nullopt;
                }
                Tree tree = src_tree;
                // Unpack internal child s into root p so root_id remains p and s is freed to become regraft split node w
                Scalar s_bl = tree.nodes[s].branch_length;
                auto s_children = tree.nodes[s].children;
                Scalar share = s_bl / static_cast<Scalar>(s_children.size());
                for (int32_t ch : s_children) {
                    tree.nodes[ch].parent_id = p;
                    tree.nodes[ch].branch_length += share;
                }
                tree.nodes[p].children = s_children;
                tree.nodes[s].children.clear();
                tree.nodes[s].parent_id = INVALID_INDEX;
                tree.nodes[s].branch_length = 0.0;

                // Now split target branch v using freed node w = s
                int32_t w = s;
                int32_t pv = tree.nodes[v].parent_id;
                if (pv == INVALID_INDEX) return std::nullopt;
                Scalar old_v_len = std::max<Scalar>(1e-4, tree.nodes[v].branch_length);
                tree.nodes[w].parent_id = pv;
                tree.nodes[w].branch_length = 0.5 * old_v_len;
                tree.nodes[v].parent_id = w;
                tree.nodes[v].branch_length = 0.5 * old_v_len;
                tree.nodes[u].parent_id = w;
                tree.nodes[u].branch_length = std::max<Scalar>(1e-4, tree.nodes[u].branch_length);
                tree.nodes[w].children = {v, u};
                for (auto& ch : tree.nodes[pv].children) {
                    if (ch == v) {
                        ch = w;
                        break;
                    }
                }
                tree.compute_post_order();
                return TreeEngine::SPRMoveResult{std::move(tree), u, v, w, s};
            };

            for (const auto& prop : proposals) {
                int32_t u_id = prop.u_id;
                int32_t v_id = prop.v_id;
                auto spr_opt = apply_bijective_spr_move(work_tree, u_id, v_id);
                if (!spr_opt.has_value()) continue;
                Tree br_tree = std::move(spr_opt->tree);
                int32_t w_id = spr_opt->w;

                // Build symmetric 2-point local branch-scale transition matrices (standard 50/50 vs near-tip 85/15 transfer)
                // on both work_tree and br_tree so u_id is not penalized by its backbone-inflated length
                // while rate heterogeneity treats both topologies identically.
                std::vector<Matrix> P_base_short = P_base;
                if (u_id >= 0 && static_cast<size_t>(u_id) < work_tree.num_nodes() &&
                    u_id != work_tree.root_id && work_tree.nodes[u_id].parent_id != INVALID_INDEX) {
                    P_base_short[u_id] = mg94_base.transition_matrix(0.20 * work_tree.nodes[u_id].branch_length * conv);
                    int32_t p_u = work_tree.nodes[u_id].parent_id;
                    if (p_u >= 0 && p_u != work_tree.root_id && work_tree.nodes[p_u].children.size() == 2) {
                        int32_t s_u = (work_tree.nodes[p_u].children[0] == u_id)
                                    ? work_tree.nodes[p_u].children[1] : work_tree.nodes[p_u].children[0];
                        Scalar old_ts = work_tree.nodes[s_u].branch_length;
                        Scalar old_tp = work_tree.nodes[p_u].branch_length;
                        P_base_short[s_u] = mg94_base.transition_matrix(0.15 * old_ts * conv);
                        P_base_short[p_u] = mg94_base.transition_matrix((old_tp + 0.85 * old_ts) * conv);
                    }
                }

                std::vector<Matrix> P_br(br_tree.num_nodes());
                std::vector<Matrix> P_br_short(br_tree.num_nodes());
                for (const auto& nd : br_tree.nodes) {
                    if (nd.id != br_tree.root_id && nd.parent_id != INVALID_INDEX) {
                        P_br[nd.id] = mg94_base.transition_matrix(nd.branch_length * conv);
                        P_br_short[nd.id] = P_br[nd.id];
                    }
                }
                if (u_id >= 0 && static_cast<size_t>(u_id) < br_tree.num_nodes() &&
                    u_id != br_tree.root_id && br_tree.nodes[u_id].parent_id != INVALID_INDEX) {
                    P_br_short[u_id] = mg94_base.transition_matrix(0.20 * br_tree.nodes[u_id].branch_length * conv);
                }
                if (v_id >= 0 && static_cast<size_t>(v_id) < work_tree.num_nodes() &&
                    w_id >= 0 && static_cast<size_t>(w_id) < br_tree.num_nodes()) {
                    Scalar old_tv = std::max<Scalar>(1e-4, work_tree.nodes[v_id].branch_length);
                    P_br_short[v_id] = mg94_base.transition_matrix(0.15 * old_tv * conv);
                    P_br_short[w_id] = mg94_base.transition_matrix(0.85 * old_tv * conv);
                }

                auto l2t_br = LikelihoodEngine::build_leaf_to_taxon_map(br_tree, aln);
                eval_cols_batched(work_tree, leaf_to_taxon, P_base_short, ll_b2_vec);
                eval_cols_batched(br_tree, l2t_br, P_br, ll_r1_vec);
                eval_cols_batched(br_tree, l2t_br, P_br_short, ll_r2_vec);

                std::vector<Scalar> site_diffs(C, 0.0);
                Scalar best_sum = 0.0, cur_sum = 0.0;
                size_t best_s = 0, best_e = 0, cur_s = 0;
                for (size_t c = 0; c < C; ++c) {
                    Scalar ll_base_sym = std::max(base_site_ll[c], ll_b2_vec[c]);
                    Scalar ll_br_sym = std::max(ll_r1_vec[c], ll_r2_vec[c]);

                    Scalar diff = ll_br_sym - ll_base_sym;
                    site_diffs[c] = diff;
                    if (cur_sum + diff > 0.0) {
                        cur_sum += diff;
                        if (cur_sum > best_sum) {
                            best_sum = cur_sum;
                            best_s = cur_s;
                            best_e = c;
                        }
                    } else {
                        cur_sum = 0.0;
                        cur_s = c + 1;
                    }
                }

                size_t seg_len = (best_e >= best_s) ? (best_e - best_s + 1) : 0;
                size_t pos_sites = 0;
                for (size_t c = best_s; c <= best_e && c < C; ++c) {
                    if (site_diffs[c] > 0.05) pos_sites++;
                }

                if (best_sum > 3.0 && seg_len >= 8 && pos_sites >= 3) {
                    // Calibrate scan statistic S_max via 2,000 site-order permutations of site_diffs
                    // to control for look-elsewhere random-walk excursions across O(C^2) intervals.
                    constexpr int kNumPerms = 2000;
                    int exceed_count = 0;
                    std::vector<Scalar> perm_diffs = site_diffs;
                    uint64_t rng_state = 0x9E3779B97F4A7C15ULL ^
                        (static_cast<uint64_t>(std::max<int32_t>(0, u_id)) * 1315423911ULL +
                         static_cast<uint64_t>(std::max<int32_t>(0, v_id)) * 2654435761ULL);
                    auto next_u64 = [&]() -> uint64_t {
                        rng_state ^= rng_state >> 12;
                        rng_state ^= rng_state << 25;
                        rng_state ^= rng_state >> 27;
                        return rng_state * 2685821657736338717ULL;
                    };
                    for (int p_it = 0; p_it < kNumPerms; ++p_it) {
                        for (size_t i = C - 1; i > 0; --i) {
                            size_t j = static_cast<size_t>(next_u64() % (i + 1));
                            std::swap(perm_diffs[i], perm_diffs[j]);
                        }
                        Scalar p_best = 0.0, p_cur = 0.0;
                        for (size_t c = 0; c < C; ++c) {
                            p_cur = std::max<Scalar>(0.0, p_cur + perm_diffs[c]);
                            if (p_cur > p_best) p_best = p_cur;
                        }
                        if (p_best >= best_sum - 1e-12) {
                            exceed_count++;
                        }
                    }
                    Scalar p_perm = static_cast<Scalar>(exceed_count + 1) / static_cast<Scalar>(kNumPerms + 1);
                    Scalar p_corr = std::min<Scalar>(1.0, bonf_factor * p_perm);
                    Scalar bic_thresh = 3.0 * std::log(std::max<Scalar>(10.0, static_cast<Scalar>(C)));

                    // Polish local branch lengths (u_id, v_id, w_id) on [best_s, best_e] for downstream cavity routing
                    if (u_id >= 0 && static_cast<size_t>(u_id) < br_tree.num_nodes() &&
                        v_id >= 0 && static_cast<size_t>(v_id) < work_tree.num_nodes() &&
                        w_id >= 0 && static_cast<size_t>(w_id) < br_tree.num_nodes()) {
                        Scalar orig_tu = br_tree.nodes[u_id].branch_length;
                        Scalar orig_tv = std::max<Scalar>(1e-4, work_tree.nodes[v_id].branch_length);
                        Scalar best_seg_ll = -1e30;
                        Scalar best_tu = orig_tu, best_tv = 0.5 * orig_tv, best_tw = 0.5 * orig_tv;
                        std::vector<Vector> nL_br(br_tree.num_nodes(), Vector::Zero(S));
                        std::vector<double> nS_br(br_tree.num_nodes(), 0.0);
                        for (Scalar v_split : {Scalar(0.15), Scalar(0.50)}) {
                            P_br[v_id] = mg94_base.transition_matrix(v_split * orig_tv * conv);
                            P_br[w_id] = mg94_base.transition_matrix((1.0 - v_split) * orig_tv * conv);
                            for (Scalar mult : {Scalar(0.10), Scalar(0.20), Scalar(0.50), Scalar(1.00)}) {
                                Scalar cand_tu = std::max<Scalar>(1e-4, orig_tu * mult);
                                P_br[u_id] = mg94_base.transition_matrix(cand_tu * conv);
                                Scalar seg_ll = 0.0;
                                for (size_t c = best_s; c <= best_e && c < C; ++c) {
                                    seg_ll += FELAnalyzer::compute_pattern_log_likelihood(
                                        br_tree, uniq_aln.patterns[col_to_pat[c]], l2t_br, mg94_base, P_br, nL_br, nS_br
                                    );
                                }
                                if (seg_ll > best_seg_ll) {
                                    best_seg_ll = seg_ll;
                                    best_tu = cand_tu;
                                    best_tv = v_split * orig_tv;
                                    best_tw = (1.0 - v_split) * orig_tv;
                                }
                            }
                        }
                        br_tree.nodes[u_id].branch_length = best_tu;
                        br_tree.nodes[v_id].branch_length = best_tv;
                        br_tree.nodes[w_id].branch_length = best_tw;
                    }

                    RecombinationBridgeSegment seg;
                    seg.node_u = u_id;
                    seg.node_v = v_id;
                    seg.clade_u_name = (u_id >= 0 && static_cast<size_t>(u_id) < work_tree.nodes.size())
                                     ? work_tree.nodes[u_id].name : ("Node_" + std::to_string(u_id));
                    seg.target_v_name = (v_id >= 0 && static_cast<size_t>(v_id) < work_tree.nodes.size())
                                      ? work_tree.nodes[v_id].name : ("Node_" + std::to_string(v_id));
                    seg.bridge_conductance = prop.score;
                    seg.peak_start_codon = best_s;
                    seg.peak_end_codon = best_e;
                    seg.segment_delta_log_l = best_sum;
                    seg.network_bridges_total = res.joint_align.ohmic_network.bridges.size();
                    seg.proposals_tested_bonferroni_m = proposals.size();
                    seg.permutation_replicates_b = static_cast<size_t>(kNumPerms);
                    seg.permutation_exceedances = static_cast<size_t>(exceed_count);
                    seg.raw_p_value = p_perm;
                    seg.p_value = p_corr;
                    if (settings.enable_segment_routing && seg.p_value <= 0.01 && (2.0 * best_sum > bic_thresh)) {
                        // Check if an overlapping segment with higher delta_log_l already covers >50% of [best_s, best_e]
                        size_t overlap_higher = 0;
                        for (size_t c = best_s; c <= best_e && c < C; ++c) {
                            int prev_r = site_routed_tree_idx[c];
                            if (prev_r >= 0 && routed_spr_trees[prev_r].segment_delta_log_l >= best_sum) {
                                overlap_higher++;
                            }
                        }
                        if (overlap_higher * 2 <= seg_len) {
                            seg.routed_to_spr_tree = true;
                            int r_idx = static_cast<int>(routed_spr_trees.size());
                            routed_spr_trees.push_back({
                                br_tree, l2t_br,
                                "SPR(" + seg.clade_u_name + "->" + seg.target_v_name + ")",
                                best_s, best_e, best_sum
                            });
                            for (size_t c = best_s; c <= best_e && c < C; ++c) {
                                int prev_r = site_routed_tree_idx[c];
                                if (prev_r < 0 || best_sum > routed_spr_trees[prev_r].segment_delta_log_l) {
                                    site_routed_tree_idx[c] = r_idx;
                                }
                            }
                        }
                    }
                    res.recombination_segments.push_back(seg);
                }
            }
        }
        if (!settings.quiet) {
            std::ostringstream ss;
            ss << std::fixed << std::setprecision(2)
               << "      Option 1 Joint lnP = " << res.alignment_objective.joint_log_l
               << "  │  Option 3 LOTO CV = " << res.alignment_objective.loto_cv_log_l
               << "  │  Mean PP = " << std::setprecision(4) << res.alignment_objective.mean_column_posterior
               << "  │  Localized Bridges = " << res.recombination_segments.size()
               << " (" << routed_spr_trees.size() << " SPR-routed)\n";
            std::cout << Console::muted(ss.str()) << std::flush;
        }

        // ---------------------------------------------------------------------
        // Step 2: Compositional Heterogeneity & Directional Drift Audit (dFEL)
        //         (Decision 4: Unified 3-Regime Directional Softmax Kernel)
        // ---------------------------------------------------------------------
        if (!settings.quiet) {
            Panel::print_step(
                2, 4,
                "Stage 2 (Phase II): Compositional Drift & Root Polarity Audit",
                "Phylogenetic Cavity Flux & BIC Gate • Unified 3-Regime Softmax Transition Kernel"
            );
        }
        res.composition_test = DirectionalFELAnalyzer::run_composition_test(aln, 0.05);
        res.directional_drift_active = false;

        std::unique_ptr<DirectionalFELAnalyzer> dfel_analyzer;
        if (res.composition_test.is_heterogeneous) {
            DirectionalFELSettings dfs;
            dfs.p_value_threshold = settings.p_value_threshold;
            dfs.root_strategy = "auto";
            dfs.num_regimes = 0; // Auto: requires phylogenetic directional LRT/BIC + cavity flux on the tree
            AutoRootResult root_res = DirectionalFELAnalyzer::auto_select_root(work_tree, aln, baseline_gtr_params, dfs);
            dfel_analyzer = std::make_unique<DirectionalFELAnalyzer>(
                root_res.best_tree, aln, mg_params, dfs, res.composition_test, root_res
            );
            res.composition_test = dfel_analyzer->comp_test;
            res.directional_drift_active = (dfel_analyzer->regimes.size() == 3);
        }

        if (res.directional_drift_active && dfel_analyzer) {
            res.chosen_root_branch = dfel_analyzer->root_result.chosen_branch_name;
            res.chosen_root_weight = dfel_analyzer->root_result.chosen_weight;
            dfel_analyzer->run();

            // Map dfel_analyzer's BFS-indexed branch_regime_weights and branch_regime_ids back onto work_tree's
            // node IDs via O(B) Zobrist clade-bipartition hashing (with 64-bit SplitMix64 Zobrist hash + exact clade-size verification)
            // so work_tree node IDs (and Stage 2 routed_spr_trees) are preserved without O(B^2 * N) scans!
            std::vector<uint64_t> tax_zobrist(N, 0ULL);
            uint64_t all_tax_xor = 0ULL;
            for (size_t t = 0; t < N; ++t) {
                uint64_t z = static_cast<uint64_t>(t + 1) * 0x9E3779B97F4A7C15ULL;
                z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
                z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
                tax_zobrist[t] = z ^ (z >> 31);
                all_tax_xor ^= tax_zobrist[t];
            }

            auto build_clade_hashes = [&](const Tree& t_in,
                                          std::vector<uint64_t>& out_hash,
                                          std::vector<size_t>& out_sz) {
                auto l2t = LikelihoodEngine::build_leaf_to_taxon_map(t_in, aln);
                out_hash.assign(t_in.num_nodes(), 0ULL);
                out_sz.assign(t_in.num_nodes(), 0);
                for (int32_t nid : t_in.post_order) {
                    if (nid < 0 || static_cast<size_t>(nid) >= t_in.num_nodes()) continue;
                    if (t_in.nodes[nid].is_leaf) {
                        if (nid < static_cast<int32_t>(l2t.size()) && l2t[nid] < N) {
                            out_hash[nid] = tax_zobrist[l2t[nid]];
                            out_sz[nid] = 1;
                        }
                    } else {
                        for (int32_t ch : t_in.nodes[nid].children) {
                            if (ch >= 0 && static_cast<size_t>(ch) < out_hash.size()) {
                                out_hash[nid] ^= out_hash[ch];
                                out_sz[nid] += out_sz[ch];
                            }
                        }
                    }
                }
            };

            std::vector<uint64_t> wt_hash, df_hash;
            std::vector<size_t> wt_sz, df_sz;
            build_clade_hashes(work_tree, wt_hash, wt_sz);
            build_clade_hashes(dfel_analyzer->tree, df_hash, df_sz);

            std::unordered_map<uint64_t, std::vector<size_t>> df_by_hash;
            df_by_hash.reserve(dfel_analyzer->tree.num_nodes() * 2);
            for (size_t did = 0; did < dfel_analyzer->tree.num_nodes(); ++did) {
                if (static_cast<int32_t>(did) == dfel_analyzer->tree.root_id || df_sz[did] == 0) continue;
                df_by_hash[df_hash[did]].push_back(did);
            }

            std::vector<int> mapped_ids(work_tree.num_nodes(), 1);
            std::vector<std::vector<Scalar>> mapped_weights(work_tree.num_nodes(), {0.0, 1.0, 0.0});

            for (size_t bid = 0; bid < work_tree.num_nodes(); ++bid) {
                if (static_cast<int32_t>(bid) == work_tree.root_id || wt_sz[bid] == 0) continue;
                const uint64_t h_dir = wt_hash[bid];
                const uint64_t h_cmp = all_tax_xor ^ h_dir;
                const size_t sz_dir = wt_sz[bid];
                const size_t sz_cmp = (N >= sz_dir) ? (N - sz_dir) : 0;

                std::array<Scalar, 3> w_acc = {0.0, 0.0, 0.0};
                Scalar match_cnt = 0.0;
                auto accum_matches = [&](uint64_t h_key, size_t req_sz) {
                    auto it = df_by_hash.find(h_key);
                    if (it == df_by_hash.end()) return;
                    for (size_t did : it->second) {
                        if (df_sz[did] != req_sz) continue;
                        const auto& dw = dfel_analyzer->branch_regime_weights[did];
                        if (dw.size() == 3) {
                            w_acc[0] += dw[0];
                            w_acc[1] += dw[1];
                            w_acc[2] += dw[2];
                            match_cnt += 1.0;
                        }
                    }
                };
                accum_matches(h_dir, sz_dir);
                if (h_cmp != h_dir || sz_cmp != sz_dir) {
                    accum_matches(h_cmp, sz_cmp);
                }

                if (match_cnt > 0.0) {
                    w_acc[0] /= match_cnt;
                    w_acc[1] /= match_cnt;
                    w_acc[2] /= match_cnt;
                    mapped_weights[bid] = {w_acc[0], w_acc[1], w_acc[2]};
                    int r_id = 1;
                    if (w_acc[2] > w_acc[1] && w_acc[2] > w_acc[0]) r_id = 2;
                    else if (w_acc[0] > w_acc[1] && w_acc[0] > w_acc[2]) r_id = 0;
                    mapped_ids[bid] = r_id;
                }
            }
            dfel_analyzer->branch_regime_ids = std::move(mapped_ids);
            dfel_analyzer->branch_regime_weights = std::move(mapped_weights);
        } else {
            dfel_analyzer.reset();
            res.chosen_root_branch = "Stationary (Unrooted)";
            res.chosen_root_weight = 1.0;
        }
        if (!settings.quiet) {
            std::ostringstream ss;
            ss << std::fixed << std::setprecision(3)
               << "      Phylo Dir LRT = " << res.composition_test.phylo_dir_lrt
               << " (p = " << res.composition_test.phylo_dir_p_value
               << ", CP3 p = " << res.composition_test.p_value_cp3 << ")"
               << "  │  Kernel Mode: " << (res.directional_drift_active ? "3-Regime Directional Softmax (AT/Neutral/GC)" : "1-Regime Stationary")
               << "  │  Root: " << res.chosen_root_branch << "\n";
            std::cout << Console::muted(ss.str()) << std::flush;
        }

        // ---------------------------------------------------------------------
        // Step 3: Shared Spectral Rate Grid + Ensemble Inside-Outside Tensor
        //         + Two-Stage Active-Set Continuous Polish (Decisions 1, 2, 3, 4, 5)
        // ---------------------------------------------------------------------
        if (!settings.quiet) {
            Panel::print_step(
                3, 4,
                "Stage 4 (Phase III): Shared Inside-Outside Tensor & Active-Set Polish",
                "Ensemble K=3 POA Marginalization • BUSTED-E + aBSREL + RELAX + MEME + Contrast-FEL"
            );
        }

        const std::vector<Scalar> omega_grid = {
            0.0, 0.02, 0.05, 0.10, 0.20, 0.35, 0.50, 0.75,
            1.00, 1.35, 1.80, 2.50, 4.00, 7.00, 12.00, 25.00
        };
        const size_t G = omega_grid.size();

        struct SpectralDecomp {
            Vector evals;
            Matrix R; // D^{-1/2} V
            Matrix L; // V^T D^{1/2}
        };

        // Decision 4: Build spectral grids for K=1 (Stationary) or K=3 (AT/Neutral/GC Directional Regimes)
        size_t num_k_regimes = (res.directional_drift_active && dfel_analyzer && dfel_analyzer->regimes.size() == 3) ? 3 : 1;
        std::vector<std::vector<SpectralDecomp>> regime_spectral_grids(num_k_regimes, std::vector<SpectralDecomp>(G));
        std::vector<MG94Matrix> m_syn_reg(num_k_regimes), m_non_reg(num_k_regimes);
        std::vector<Vector> sqrt_pi_reg(num_k_regimes), inv_sqrt_pi_reg(num_k_regimes);

        MG94Parameters p_syn = mg_params; p_syn.alpha = 1.0; p_syn.beta = 0.0;
        MG94Parameters p_non = mg_params; p_non.alpha = 0.0; p_non.beta = 1.0;
        MG94Matrix m_syn_base, m_non_base;
        m_syn_base.update(p_syn, aln.pos_nuc_frequencies, pi_codon, gcode);
        m_non_base.update(p_non, aln.pos_nuc_frequencies, pi_codon, gcode);
        const Matrix& Q_non = m_non_base.Q;

        // Connected components of Q_syn (21 blocks in Universal code, splitting Ser TCN vs AGY)
        auto build_syn_blocks = [&](const Matrix& Q_syn,
                                    std::vector<int>& out_block,
                                    std::vector<std::vector<int>>& out_components) {
            out_block.assign(S, -1);
            out_components.clear();
            std::vector<int> bfs;
            bfs.reserve(16);
            for (int start = 0; start < S; ++start) {
                if (out_block[start] >= 0) continue;
                int blk_id = static_cast<int>(out_components.size());
                std::vector<int> comp;
                bfs.clear();
                out_block[start] = blk_id;
                bfs.push_back(start);
                for (size_t qi = 0; qi < bfs.size(); ++qi) {
                    int u = bfs[qi];
                    comp.push_back(u);
                    for (int v = 0; v < S; ++v) {
                        if (v == u || out_block[v] >= 0) continue;
                        if (Q_syn(u, v) > 0.0 || Q_syn(v, u) > 0.0) {
                            out_block[v] = blk_id;
                            bfs.push_back(v);
                        }
                    }
                }
                std::sort(comp.begin(), comp.end());
                out_components.push_back(std::move(comp));
            }
        };
        auto spectral_decompose_block_diag = [&](const Matrix& sym,
                                                 const Vector& sqrt_pi,
                                                 const Vector& inv_sqrt_pi,
                                                 const std::vector<std::vector<int>>& components) -> SpectralDecomp {
            SpectralDecomp sd;
            sd.evals = Vector::Zero(S);
            sd.R = Matrix::Zero(S, S);
            sd.L = Matrix::Zero(S, S);
            int col = 0;
            for (const auto& comp : components) {
                const int m = static_cast<int>(comp.size());
                if (m == 1) {
                    const int i = comp[0];
                    sd.evals(col) = sym(i, i);
                    sd.R(i, col) = inv_sqrt_pi(i);
                    sd.L(col, i) = sqrt_pi(i);
                    col += 1;
                } else {
                    Matrix sub(m, m);
                    for (int a = 0; a < m; ++a) {
                        for (int b = 0; b < m; ++b) {
                            sub(a, b) = sym(comp[a], comp[b]);
                        }
                    }
                    Eigen::SelfAdjointEigenSolver<Matrix> es(sub);
                    for (int b = 0; b < m; ++b) {
                        sd.evals(col + b) = es.eigenvalues()(b);
                        for (int a = 0; a < m; ++a) {
                            const int ri = comp[a];
                            const Scalar v_ab = es.eigenvectors()(a, b);
                            sd.R(ri, col + b) = inv_sqrt_pi(ri) * v_ab;
                            sd.L(col + b, ri) = v_ab * sqrt_pi(ri);
                        }
                    }
                    col += m;
                }
            }
            return sd;
        };

        std::vector<int> codon_syn_block;
        std::vector<std::vector<int>> base_syn_components;
        build_syn_blocks(m_syn_base.Q, codon_syn_block, base_syn_components);
        std::vector<std::vector<std::vector<int>>> syn_components_reg(num_k_regimes);

        for (size_t k_reg = 0; k_reg < num_k_regimes; ++k_reg) {
            Eigen::Matrix<Scalar, 3, 4> pos_freqs = (num_k_regimes == 3)
                ? dfel_analyzer->regimes[k_reg].pos_nuc_freqs : aln.pos_nuc_frequencies;
            Vector pi_k = (num_k_regimes == 3)
                ? dfel_analyzer->regimes[k_reg].codon_freqs : pi_codon;

            m_syn_reg[k_reg].update(p_syn, pos_freqs, pi_k, gcode);
            m_non_reg[k_reg].update(p_non, pos_freqs, pi_k, gcode);
            std::vector<int> reg_blk_unused;
            build_syn_blocks(m_syn_reg[k_reg].Q, reg_blk_unused, syn_components_reg[k_reg]);

            sqrt_pi_reg[k_reg] = pi_k.array().max(1e-15).sqrt();
            inv_sqrt_pi_reg[k_reg] = 1.0 / sqrt_pi_reg[k_reg].array();

            for (size_t g = 0; g < G; ++g) {
                Matrix Q_g = m_syn_reg[k_reg].Q + omega_grid[g] * m_non_reg[k_reg].Q;
                for (int i = 0; i < S; ++i) {
                    Q_g(i, i) = 0.0;
                    Q_g(i, i) = -Q_g.row(i).sum();
                }
                Matrix sym = sqrt_pi_reg[k_reg].asDiagonal() * Q_g * inv_sqrt_pi_reg[k_reg].asDiagonal();
                sym = 0.5 * (sym + sym.transpose());
                if (omega_grid[g] == 0.0) {
                    regime_spectral_grids[k_reg][g] = spectral_decompose_block_diag(
                        sym, sqrt_pi_reg[k_reg], inv_sqrt_pi_reg[k_reg], syn_components_reg[k_reg]);
                } else {
                    Eigen::SelfAdjointEigenSolver<Matrix> es(sym);
                    regime_spectral_grids[k_reg][g].evals = es.eigenvalues();
                    regime_spectral_grids[k_reg][g].R = inv_sqrt_pi_reg[k_reg].asDiagonal() * es.eigenvectors();
                    regime_spectral_grids[k_reg][g].L = es.eigenvectors().transpose() * sqrt_pi_reg[k_reg].asDiagonal();
                }
            }
        }

        // Extract active branches (all non-root nodes with a parent)
        std::vector<int32_t> active_branches;
        for (const auto& nd : work_tree.nodes) {
            if (nd.id != work_tree.root_id && nd.parent_id != INVALID_INDEX) {
                active_branches.push_back(nd.id);
            }
        }
        size_t B = active_branches.size();
        size_t num_nodes = work_tree.num_nodes();
        size_t max_tree_nodes = num_nodes;
        for (const auto& rt : routed_spr_trees) {
            max_tree_nodes = std::max(max_tree_nodes, rt.spr_tree.num_nodes());
        }
        const Vector& root_pi = (num_k_regimes == 3 && dfel_analyzer && dfel_analyzer->root_frequencies.size() == S)
                              ? dfel_analyzer->root_frequencies : pi_codon;

        // Decision 4: Helper to evaluate branch transition matrix for grid index g (or continuous ω via log-linear spectral interpolation)
        auto branch_grid_transition_matrix = [&](int32_t bid, size_t g_idx, Scalar eff_t) -> Matrix {
            Scalar t_pos = std::max<Scalar>(0.0, eff_t);
            if (num_k_regimes == 1 || !dfel_analyzer || bid < 0 || bid >= static_cast<int32_t>(dfel_analyzer->branch_regime_weights.size())) {
                const size_t fallback_k = (num_k_regimes == 3) ? 1 : 0;
                Vector exp_d = (regime_spectral_grids[fallback_k][g_idx].evals.array() * t_pos).exp();
                Matrix P = regime_spectral_grids[fallback_k][g_idx].R * exp_d.asDiagonal() * regime_spectral_grids[fallback_k][g_idx].L;
                return P.cwiseMax(1e-15);
            }
            const auto& w_vec = dfel_analyzer->branch_regime_weights[bid];
            Matrix P_mix = Matrix::Zero(S, S);
            for (size_t k_reg = 0; k_reg < 3; ++k_reg) {
                Scalar wk = (k_reg < w_vec.size()) ? w_vec[k_reg] : (k_reg == 1 ? 1.0 : 0.0);
                if (wk <= 1e-6) continue;
                Vector exp_d = (regime_spectral_grids[k_reg][g_idx].evals.array() * t_pos).exp();
                P_mix.noalias() += wk * (regime_spectral_grids[k_reg][g_idx].R * exp_d.asDiagonal() * regime_spectral_grids[k_reg][g_idx].L);
            }
            return P_mix.cwiseMax(1e-15);
        };
        auto branch_grid_apply_P_into = [&](int32_t bid, size_t g_idx, Scalar eff_t, const Vector& vec, Vector& out, Vector& exp_d, Vector& tmp_s) {
            Scalar t_pos = std::max<Scalar>(0.0, eff_t);
            if (num_k_regimes == 1 || !dfel_analyzer || bid < 0 || bid >= static_cast<int32_t>(dfel_analyzer->branch_regime_weights.size())) {
                const size_t fallback_k = (num_k_regimes == 3) ? 1 : 0;
                const auto& sd = regime_spectral_grids[fallback_k][g_idx];
                exp_d.array() = (sd.evals.array() * t_pos).exp();
                tmp_s.noalias() = sd.L * vec;
                tmp_s.array() *= exp_d.array();
                out.noalias() = sd.R * tmp_s;
                out = out.cwiseMax(1e-15);
                return;
            }
            const auto& w_vec = dfel_analyzer->branch_regime_weights[bid];
            out.setZero(S);
            for (size_t k_reg = 0; k_reg < 3; ++k_reg) {
                Scalar wk = (k_reg < w_vec.size()) ? w_vec[k_reg] : (k_reg == 1 ? 1.0 : 0.0);
                if (wk <= 1e-6) continue;
                const auto& sd = regime_spectral_grids[k_reg][g_idx];
                exp_d.array() = (sd.evals.array() * t_pos).exp();
                tmp_s.noalias() = sd.L * vec;
                tmp_s.array() *= exp_d.array();
                out.noalias() += wk * (sd.R * tmp_s);
            }
            out = out.cwiseMax(1e-15);
        };
        auto branch_grid_apply_PT_into = [&](int32_t bid, size_t g_idx, Scalar eff_t, const Vector& vec, Vector& out, Vector& exp_d, Vector& tmp_s) {
            Scalar t_pos = std::max<Scalar>(0.0, eff_t);
            if (num_k_regimes == 1 || !dfel_analyzer || bid < 0 || bid >= static_cast<int32_t>(dfel_analyzer->branch_regime_weights.size())) {
                const size_t fallback_k = (num_k_regimes == 3) ? 1 : 0;
                const auto& sd = regime_spectral_grids[fallback_k][g_idx];
                exp_d.array() = (sd.evals.array() * t_pos).exp();
                tmp_s.noalias() = sd.R.transpose() * vec;
                tmp_s.array() *= exp_d.array();
                out.noalias() = sd.L.transpose() * tmp_s;
                out = out.cwiseMax(1e-15);
                return;
            }
            const auto& w_vec = dfel_analyzer->branch_regime_weights[bid];
            out.setZero(S);
            for (size_t k_reg = 0; k_reg < 3; ++k_reg) {
                Scalar wk = (k_reg < w_vec.size()) ? w_vec[k_reg] : (k_reg == 1 ? 1.0 : 0.0);
                if (wk <= 1e-6) continue;
                const auto& sd = regime_spectral_grids[k_reg][g_idx];
                exp_d.array() = (sd.evals.array() * t_pos).exp();
                tmp_s.noalias() = sd.R.transpose() * vec;
                tmp_s.array() *= exp_d.array();
                out.noalias() += wk * (sd.L.transpose() * tmp_s);
            }
            out = out.cwiseMax(1e-15);
        };

        // Compute Inside L_{v, c} and Outside U_{u, c} for every site c in contiguous branch-major S x C matrices,
        // incorporating Decision 2 (K=3 POA path ensemble marginalization for PP_c < 0.99 with Bayes-updated posterior weights)
        // and Decision 3 (Segment-specific SPR tree routing for recombinant segments p <= 0.01)
        std::vector<Matrix> branch_inside(max_tree_nodes, Matrix::Ones(S, C));
        std::vector<Matrix> branch_outside(max_tree_nodes, Matrix::Zero(S, C));
        std::vector<Scalar> site_base_ll(C, 0.0);
        std::vector<Scalar> site_alpha(C, 1.0);
        std::vector<size_t> site_g_near(C, 6);
        std::vector<size_t> site_ensemble_k(C, 1);

        const Alignment& init_aln = res.joint_align.initial_alignment;
        bool has_init_aln = (init_aln.num_taxa == N && init_aln.num_codons == C);

        // Build lookup of local 3-way NNI WheatstoneBridge hubs on work_tree (both explicit 3-child
        // bridges on work_tree.bridges and binary quartet bridges from res.joint_align.ohmic_network.bridges)
        struct LocalWheatstoneHub {
            int32_t hub_u = INVALID_INDEX;
            int32_t bridge_v = INVALID_INDEX;
            std::array<int32_t, 3> children{INVALID_INDEX, INVALID_INDEX, INVALID_INDEX};
            std::array<Scalar, 3> weights{1.0, 0.0, 0.0};
            std::array<Scalar, 3> branch_lengths{0.0, 0.0, 0.0};
        };
        std::vector<LocalWheatstoneHub> wt_wheatstone_hubs(max_tree_nodes);
        auto register_wb = [&](const WheatstoneBridge& wb) {
            int32_t id_A = wb.children[0];
            int32_t id_B = wb.children[1];
            int32_t id_C = wb.children[2];
            if (id_A < 0 || id_B < 0 || id_C < 0 ||
                static_cast<size_t>(id_A) >= work_tree.num_nodes() ||
                static_cast<size_t>(id_B) >= work_tree.num_nodes() ||
                static_cast<size_t>(id_C) >= work_tree.num_nodes()) {
                return;
            }
            int32_t v_id = wb.bridge_node_id;
            int32_t u_id = wb.hub_node_id;
            if (v_id >= 0 && static_cast<size_t>(v_id) < work_tree.num_nodes() &&
                work_tree.nodes[v_id].parent_id != INVALID_INDEX &&
                work_tree.nodes[v_id].children.size() == 2) {
                // Binary work_tree node v_id with parent u_id = parent(v_id)
                u_id = work_tree.nodes[v_id].parent_id;
            }
            if (u_id < 0 || static_cast<size_t>(u_id) >= work_tree.num_nodes()) return;
            if (wt_wheatstone_hubs[u_id].hub_u != INVALID_INDEX) return;

            LocalWheatstoneHub hub;
            hub.hub_u = u_id;
            hub.bridge_v = (v_id >= 0 && static_cast<size_t>(v_id) < work_tree.num_nodes()) ? v_id : u_id;
            hub.children = {id_A, id_B, id_C};
            Scalar w_sum = wb.weights[0] + wb.weights[1] + wb.weights[2];
            if (w_sum > 1e-12) {
                hub.weights = {wb.weights[0] / w_sum, wb.weights[1] / w_sum, wb.weights[2] / w_sum};
            }
            Scalar scale_r = 1.0;
            if (hub.bridge_v != hub.hub_u && wb.branch_lengths[0] > 1e-6 &&
                work_tree.nodes[hub.bridge_v].branch_length > 1e-6) {
                scale_r = work_tree.nodes[hub.bridge_v].branch_length / wb.branch_lengths[0];
            }
            for (int r = 0; r < 3; ++r) {
                hub.branch_lengths[r] = std::max<Scalar>(1e-6, wb.branch_lengths[r] * scale_r);
            }
            wt_wheatstone_hubs[u_id] = hub;
        };
        for (const auto& wb : work_tree.bridges) register_wb(wb);
        for (const auto& wb : res.joint_align.ohmic_network.bridges) register_wb(wb);

        // Map each column c to its Stage 1 indel window and offset (if any) for exact Forward-Backward
        // transducer candidate placements and posterior weights
        std::vector<int> site_to_win(C, -1);
        std::vector<size_t> site_to_win_offset(C, 0);
        for (size_t wi = 0; wi < res.joint_align.windows.size(); ++wi) {
            const auto& win = res.joint_align.windows[wi].window;
            for (size_t c = win.start_codon; c < win.end_codon && c < C; ++c) {
                site_to_win[c] = static_cast<int>(wi);
                site_to_win_offset[c] = c - win.start_codon;
            }
        }

        Scalar total_tree_subs = 0.0;
        for (const auto& nd : work_tree.nodes) {
            if (nd.id != work_tree.root_id && nd.parent_id != INVALID_INDEX) {
                total_tree_subs += nd.branch_length;
            }
        }

        // Empirical Bayes prior distribution over the 16-point ω grid from the gene's own site MLEs
        // (with Laplace Dirichlet smoothing +1 per grid point; purifying/neutral classes g <= 8 have full weight 1.0)
        std::array<Scalar, 16> emp_grid_prior{};
        for (size_t g = 0; g < G; ++g) emp_grid_prior[g] = 1.0;

        auto site_spans_multiple_syn_blocks = [&](size_t c) -> bool {
            int first_blk = -1;
            auto record = [&](int cod) -> bool {
                if (cod < 0 || cod >= S) return false;
                int blk = codon_syn_block[static_cast<size_t>(cod)];
                if (blk < 0) return false;
                if (first_blk < 0) {
                    first_blk = blk;
                    return false;
                }
                return blk != first_blk;
            };
            for (size_t t = 0; t < N; ++t) {
                if (record(aln.sequences[t].codons[c])) return true;
            }
            Scalar pp_c = (c < res.joint_align.site_homology_posteriors.size())
                        ? res.joint_align.site_homology_posteriors[c] : 1.0;
            if (pp_c < 0.99) {
                int wi = site_to_win[c];
                bool has_tc = (
                    wi >= 0 &&
                    static_cast<size_t>(wi) < res.joint_align.window_taxon_results.size() &&
                    res.joint_align.window_taxon_results[wi].size() == N
                );
                if (has_tc) {
                    size_t w_off = site_to_win_offset[c];
                    const auto& win_tr = res.joint_align.window_taxon_results[wi];
                    for (size_t rank = 0; rank < 3; ++rank) {
                        for (size_t t = 0; t < N; ++t) {
                            const auto& cands = win_tr[t].top_candidates;
                            if (!cands.empty()) {
                                size_t idx = std::min(rank, cands.size() - 1);
                                if (w_off < cands[idx].codons.size()) {
                                    if (record(cands[idx].codons[w_off])) return true;
                                }
                            }
                        }
                    }
                } else {
                    for (size_t t = 0; t < N; ++t) {
                        int map_cod = aln.sequences[t].codons[c];
                        if (has_init_aln && init_aln.sequences[t].codons[c] != map_cod) {
                            if (record(init_aln.sequences[t].codons[c])) return true;
                        } else if (map_cod < 0 && c + 1 < C && aln.sequences[t].codons[c + 1] >= 0) {
                            if (record(aln.sequences[t].codons[c + 1])) return true;
                        }
                        if (map_cod < 0 && c > 0 && aln.sequences[t].codons[c - 1] >= 0) {
                            if (record(aln.sequences[t].codons[c - 1])) return true;
                        }
                    }
                }
            }
            return false;
        };

        for (size_t c = 0; c < C; ++c) {
            Scalar raw_alpha_c = (c < res.joint_align.site_results.size())
                               ? std::max<Scalar>(0.0, res.joint_align.site_results[c].marginalized_alpha) : 1.0;
            Scalar beta_c = (c < res.joint_align.site_results.size())
                          ? std::max<Scalar>(0.0, res.joint_align.site_results[c].marginalized_beta) : mg_params.beta;
            if (dfel_analyzer && c < dfel_analyzer->site_results.size() && site_routed_tree_idx[c] < 0) {
                raw_alpha_c = std::max<Scalar>(0.0, dfel_analyzer->site_results[c].alpha);
                beta_c = std::max<Scalar>(0.0, dfel_analyzer->site_results[c].beta);
            }

            size_t non_gap_taxa = 0;
            for (size_t t = 0; t < N; ++t) {
                if (aln.sequences[t].codons[c] >= 0) non_gap_taxa++;
            }
            Scalar occ_frac = (N > 0) ? (static_cast<Scalar>(non_gap_taxa) / static_cast<Scalar>(N)) : 1.0;
            Scalar t_syn_c = (total_tree_subs * occ_frac) / 3.0;

            // Conjugate Gamma(1,1)-Poisson Empirical Bayes posterior mean E[α_c | S_c = α̂_c * T_{syn,c}]
            Scalar eb_alpha_c = (1.0 + std::min<Scalar>(raw_alpha_c, 50.0) * t_syn_c) / (1.0 + t_syn_c);
            site_alpha[c] = std::clamp<Scalar>(eb_alpha_c, 0.05, 20.0);
            Scalar omega_c = beta_c / site_alpha[c];

            size_t g_mle = 0;
            Scalar best_d = 1e9;
            for (size_t g = 0; g < G; ++g) {
                Scalar d = std::abs(omega_grid[g] - omega_c);
                if (d < best_d) { best_d = d; g_mle = g; }
            }
            emp_grid_prior[g_mle] += 1.0;
            // Background tree cavity (U_bar, L_bar) and reference denominator use the purifying/neutral baseline (g <= 8, ω <= 1)
            site_g_near[c] = std::min<size_t>(8, g_mle);
            if (site_spans_multiple_syn_blocks(c)) {
                site_g_near[c] = std::max<size_t>(1, site_g_near[c]);
            }
        }

        Scalar max_emp_grid_count = *std::max_element(emp_grid_prior.begin(), emp_grid_prior.end());
        for (size_t g = 0; g < G; ++g) {
            emp_grid_prior[g] = (g <= 8) ? 1.0 : (emp_grid_prior[g] / std::max<Scalar>(1.0, max_emp_grid_count));
        }

        struct ColumnRealization {
            std::vector<int> codons;
            Scalar prior_weight = 1.0;
            Scalar log_l = -1e30;
            Scalar post_weight = 0.0;
            std::vector<Vector> loc_in;
            std::vector<Vector> loc_out;
        };

        struct SiteCavityScratch {
            std::vector<ColumnRealization> realizations;
            std::vector<int> map_col;
            std::vector<int> alt1_col;
            std::vector<int> alt2_col;
            std::vector<Scalar> cand_log_priors;
            std::vector<Scalar> log_sc;
            std::vector<Vector> node_post;
            std::vector<uint8_t> outside_done;
            std::vector<Vector> child_msgs;
            std::vector<Vector> pref_prod;
            std::vector<Vector> suff_prod;
            std::vector<int32_t> extra_ch;
            Vector exp_d;
            Vector tmp_s;
            Vector msg_buf;
            Vector prod_buf;
            Vector cav_buf;
            Vector post_buf;
            Vector w_abc;
            Vector m_a;
            Vector m_b;
            Vector m_c;
            Vector m_rest;
            Vector u_hub;
            Vector pb0;
            Vector pb1;
            Vector pb2;
            Vector qt0;
            Vector qt1;
            Vector qt2;
            Vector va;
            Vector vb;
            Vector vc;

            void init(size_t n_taxa, size_t max_nodes, int S_dim) {
                if (realizations.size() < 3) realizations.resize(3);
                for (auto& r : realizations) {
                    if (r.codons.size() < n_taxa) r.codons.resize(n_taxa, -1);
                    if (r.loc_in.size() < max_nodes) r.loc_in.resize(max_nodes, Vector::Ones(S_dim));
                    if (r.loc_out.size() < max_nodes) r.loc_out.resize(max_nodes, Vector::Zero(S_dim));
                }
                if (map_col.size() < n_taxa) map_col.resize(n_taxa, -1);
                if (alt1_col.size() < n_taxa) alt1_col.resize(n_taxa, -1);
                if (alt2_col.size() < n_taxa) alt2_col.resize(n_taxa, -1);
                cand_log_priors.reserve(3);
                if (log_sc.size() < max_nodes) log_sc.resize(max_nodes, 0.0);
                if (node_post.size() < max_nodes) node_post.resize(max_nodes, Vector::Zero(S_dim));
                if (outside_done.size() < max_nodes) outside_done.resize(max_nodes, 0);
                extra_ch.reserve(16);
                if (exp_d.size() != S_dim) {
                    exp_d.resize(S_dim);
                    tmp_s.resize(S_dim);
                    msg_buf.resize(S_dim);
                    prod_buf.resize(S_dim);
                    cav_buf.resize(S_dim);
                    post_buf.resize(S_dim);
                    w_abc.resize(S_dim);
                    m_a.resize(S_dim);
                    m_b.resize(S_dim);
                    m_c.resize(S_dim);
                    m_rest.resize(S_dim);
                    u_hub.resize(S_dim);
                    pb0.resize(S_dim);
                    pb1.resize(S_dim);
                    pb2.resize(S_dim);
                    qt0.resize(S_dim);
                    qt1.resize(S_dim);
                    qt2.resize(S_dim);
                    va.resize(S_dim);
                    vb.resize(S_dim);
                    vc.resize(S_dim);
                }
            }
        };

        const Vector flat_uniform = Vector::Ones(S) / static_cast<Scalar>(S);

        // Per-site Inside-Outside cavity builder. When node_mask_gamma != nullptr (Pass 1 recalculation on sites
        // where a branch error-sink tract was detected), any edge `ch` with mask gamma_ch > 0 has its upward
        // message blended toward the flat missing-data vector 1: (1 - gamma_ch)*(P_ch * L_ch) + gamma_ch * 1,
        // severing corrupted subtrees so sibling and ancestor Outside vectors are recomputed cleanly.
        auto compute_site_cavity = [&](size_t c, const std::vector<Scalar>* node_mask_gamma, SiteCavityScratch& sc_ws) {
            Scalar alpha_c = site_alpha[c];
            size_t g_near = site_g_near[c];

            // Decision 3: Choose active tree for site c (Backbone vs Routed Recombinant SPR Tree)
            int r_idx = site_routed_tree_idx[c];
            const Tree& active_tree = (r_idx >= 0) ? routed_spr_trees[r_idx].spr_tree : work_tree;
            const auto& active_l2t = (r_idx >= 0) ? routed_spr_trees[r_idx].leaf_to_taxon : leaf_to_taxon;

            size_t act_nodes = std::max(max_tree_nodes, active_tree.num_nodes());
            sc_ws.init(N, act_nodes, S);

            auto apply_site_P_into = [&](int32_t nid, const Vector& v, Vector& out) {
                branch_grid_apply_P_into(nid, g_near, alpha_c * active_tree.nodes[nid].branch_length * conv, v, out, sc_ws.exp_d, sc_ws.tmp_s);
            };
            auto apply_site_PT_into = [&](int32_t nid, const Vector& u, Vector& out) {
                branch_grid_apply_PT_into(nid, g_near, alpha_c * active_tree.nodes[nid].branch_length * conv, u, out, sc_ws.exp_d, sc_ws.tmp_s);
            };

            auto edge_mask_gamma = [&](int32_t nid) -> Scalar {
                if (!node_mask_gamma || nid < 0 || static_cast<size_t>(nid) >= node_mask_gamma->size()) return 0.0;
                return (*node_mask_gamma)[nid];
            };
            auto masked_upward_msg_into = [&](int32_t nid, const Vector& loc_in_nid, Vector& out) {
                apply_site_P_into(nid, loc_in_nid, out);
                Scalar gm = edge_mask_gamma(nid);
                if (gm > 1e-6) {
                    out = ((Scalar(1.0) - gm) * out.array() + gm).matrix();
                }
            };
            auto masked_upward_sc = [&](int32_t nid, Scalar raw_sc) -> Scalar {
                Scalar gm = edge_mask_gamma(nid);
                return (gm <= 1e-6) ? raw_sc : ((1.0 - gm) * raw_sc);
            };

            // Decision 2: Construct up to K=3 POA path realizations from Stage 1 Forward-Backward transducer
            // candidate placements (`window_taxon_results`) with exact transducer log-posteriors (zero hardcoded weights)
            Scalar pp_c = (c < res.joint_align.site_homology_posteriors.size())
                        ? res.joint_align.site_homology_posteriors[c] : 1.0;
            size_t num_real = 0;
            auto& map_col = sc_ws.map_col;
            for (size_t t = 0; t < N; ++t) map_col[t] = aln.sequences[t].codons[c];

            int wi = site_to_win[c];
            bool has_transducer_cands = (
                pp_c < 0.99 &&
                wi >= 0 &&
                static_cast<size_t>(wi) < res.joint_align.window_taxon_results.size() &&
                res.joint_align.window_taxon_results[wi].size() == N
            );

            if (pp_c >= 0.99) {
                auto& r0 = sc_ws.realizations[0];
                std::copy_n(map_col.data(), N, r0.codons.data());
                r0.prior_weight = 1.0;
                r0.log_l = -1e30;
                r0.post_weight = 1.0;
                num_real = 1;
            } else if (has_transducer_cands) {
                size_t w_off = site_to_win_offset[c];
                const auto& win_tr = res.joint_align.window_taxon_results[wi];
                sc_ws.cand_log_priors.clear();
                for (size_t rank = 0; rank < 3; ++rank) {
                    auto& col_r = sc_ws.alt1_col;
                    Scalar log_prior_r = 0.0;
                    for (size_t t = 0; t < N; ++t) {
                        const auto& cands = win_tr[t].top_candidates;
                        if (!cands.empty()) {
                            size_t idx = std::min(rank, cands.size() - 1);
                            if (w_off < cands[idx].codons.size()) {
                                col_r[t] = cands[idx].codons[w_off];
                            } else {
                                col_r[t] = map_col[t];
                            }
                            log_prior_r += (cands[idx].log_score - win_tr[t].log_partition_Z);
                        } else {
                            col_r[t] = map_col[t];
                        }
                    }
                    bool duplicate = false;
                    for (size_t ex_i = 0; ex_i < num_real; ++ex_i) {
                        if (std::equal(col_r.begin(), col_r.begin() + static_cast<ptrdiff_t>(N), sc_ws.realizations[ex_i].codons.begin())) {
                            duplicate = true;
                            break;
                        }
                    }
                    if (!duplicate) {
                        auto& rm = sc_ws.realizations[num_real];
                        std::copy_n(col_r.data(), N, rm.codons.data());
                        rm.prior_weight = 1.0;
                        rm.log_l = -1e30;
                        rm.post_weight = 0.0;
                        sc_ws.cand_log_priors.push_back(log_prior_r);
                        num_real++;
                    }
                }
                if (!sc_ws.cand_log_priors.empty()) {
                    Scalar max_lp = *std::max_element(sc_ws.cand_log_priors.begin(), sc_ws.cand_log_priors.end());
                    Scalar sum_pw = 0.0;
                    for (size_t m = 0; m < num_real; ++m) {
                        sc_ws.realizations[m].prior_weight = std::exp(std::clamp<Scalar>(sc_ws.cand_log_priors[m] - max_lp, -50.0, 0.0));
                        sum_pw += sc_ws.realizations[m].prior_weight;
                    }
                    if (sum_pw > 0.0) {
                        for (size_t m = 0; m < num_real; ++m) sc_ws.realizations[m].prior_weight /= sum_pw;
                    }
                }
            } else {
                // Fallback when window_taxon_results was compacted: uniform prior (1.0) so posterior weights
                // are governed strictly by the exact phylogenetic column likelihood exp(ell_c^{(m)})
                auto& alt1_col = sc_ws.alt1_col;
                auto& alt2_col = sc_ws.alt2_col;
                std::copy_n(map_col.data(), N, alt1_col.data());
                std::copy_n(map_col.data(), N, alt2_col.data());
                for (size_t t = 0; t < N; ++t) {
                    if (has_init_aln && init_aln.sequences[t].codons[c] != map_col[t]) {
                        alt1_col[t] = init_aln.sequences[t].codons[c];
                    } else if (map_col[t] < 0 && c + 1 < C && aln.sequences[t].codons[c + 1] >= 0) {
                        alt1_col[t] = aln.sequences[t].codons[c + 1];
                    }
                    if (map_col[t] < 0 && c > 0 && aln.sequences[t].codons[c - 1] >= 0) {
                        alt2_col[t] = aln.sequences[t].codons[c - 1];
                    } else if (map_col[t] >= 0 && ((c + 1 < C && aln.sequences[t].codons[c + 1] < 0) || (c > 0 && aln.sequences[t].codons[c - 1] < 0))) {
                        alt2_col[t] = -1;
                    }
                }
                auto add_real = [&](const std::vector<int>& vec) {
                    auto& rm = sc_ws.realizations[num_real++];
                    std::copy_n(vec.data(), N, rm.codons.data());
                    rm.prior_weight = 1.0;
                    rm.log_l = -1e30;
                    rm.post_weight = 0.0;
                };
                add_real(map_col);
                if (!std::equal(alt1_col.begin(), alt1_col.begin() + static_cast<ptrdiff_t>(N), map_col.begin())) {
                    add_real(alt1_col);
                }
                if (!std::equal(alt2_col.begin(), alt2_col.begin() + static_cast<ptrdiff_t>(N), map_col.begin()) &&
                    !std::equal(alt2_col.begin(), alt2_col.begin() + static_cast<ptrdiff_t>(N), alt1_col.begin())) {
                    add_real(alt2_col);
                }
            }
            site_ensemble_k[c] = num_real;

            Scalar max_realiz_ll = -1e30;
            for (size_t m = 0; m < num_real; ++m) {
                auto& realiz = sc_ws.realizations[m];
                for (size_t nid = 0; nid < act_nodes; ++nid) {
                    realiz.loc_in[nid].setOnes();
                    realiz.loc_out[nid].setZero();
                }
                std::fill_n(sc_ws.log_sc.data(), act_nodes, 0.0);

                for (int32_t nid : active_tree.post_order) {
                    const auto& nd = active_tree.nodes[nid];
                    if (nd.is_leaf) {
                        size_t tid = (nid < static_cast<int32_t>(active_l2t.size())) ? active_l2t[nid] : INVALID_INDEX;
                        if (tid < N && realiz.codons[tid] >= 0) {
                            Scalar p_hom = 1.0;
                            if (m == 0 && num_real == 1 &&
                                aln.taxon_site_posteriors.size() == N &&
                                c < aln.taxon_site_posteriors[tid].size()) {
                                Scalar raw_p = aln.taxon_site_posteriors[tid][c];
                                if (std::isfinite(raw_p)) {
                                    p_hom = std::clamp<Scalar>(raw_p, 0.0, 1.0);
                                }
                            }
                            if (p_hom < 0.999999) {
                                realiz.loc_in[nid].setConstant((1.0 - p_hom) * root_pi(realiz.codons[tid]));
                                realiz.loc_in[nid](realiz.codons[tid]) += p_hom;
                            } else {
                                realiz.loc_in[nid].setZero();
                                realiz.loc_in[nid](realiz.codons[tid]) = 1.0;
                            }
                        } else {
                            realiz.loc_in[nid].setOnes();
                        }
                    } else if (r_idx < 0 && nid >= 0 && static_cast<size_t>(nid) < wt_wheatstone_hubs.size() &&
                               wt_wheatstone_hubs[nid].hub_u == nid) {
                        // Local 3-way NNI WheatstoneBridge integration at hub nid
                        const auto& wh = wt_wheatstone_hubs[nid];
                        int32_t id_A = wh.children[0];
                        int32_t id_B = wh.children[1];
                        int32_t id_C = wh.children[2];
                        int32_t v_id = wh.bridge_v;

                        masked_upward_msg_into(id_A, realiz.loc_in[id_A], sc_ws.m_a);
                        masked_upward_msg_into(id_B, realiz.loc_in[id_B], sc_ws.m_b);
                        masked_upward_msg_into(id_C, realiz.loc_in[id_C], sc_ws.m_c);
                        Scalar sc = masked_upward_sc(id_A, sc_ws.log_sc[id_A])
                                  + masked_upward_sc(id_B, sc_ws.log_sc[id_B])
                                  + masked_upward_sc(id_C, sc_ws.log_sc[id_C]);

                        sc_ws.w_abc.setZero();
                        if (wh.weights[0] > 0.0) {
                            Matrix P0 = branch_grid_transition_matrix(v_id, g_near, alpha_c * wh.branch_lengths[0] * conv);
                            sc_ws.w_abc.noalias() += wh.weights[0] * (P0 * sc_ws.m_a.cwiseProduct(sc_ws.m_b)).cwiseProduct(sc_ws.m_c);
                        }
                        if (wh.weights[1] > 0.0) {
                            Matrix P1 = branch_grid_transition_matrix(v_id, g_near, alpha_c * wh.branch_lengths[1] * conv);
                            sc_ws.w_abc.noalias() += wh.weights[1] * (P1 * sc_ws.m_a.cwiseProduct(sc_ws.m_c)).cwiseProduct(sc_ws.m_b);
                        }
                        if (wh.weights[2] > 0.0) {
                            Matrix P2 = branch_grid_transition_matrix(v_id, g_near, alpha_c * wh.branch_lengths[2] * conv);
                            sc_ws.w_abc.noalias() += wh.weights[2] * (P2 * sc_ws.m_b.cwiseProduct(sc_ws.m_c)).cwiseProduct(sc_ws.m_a);
                        }

                        sc_ws.prod_buf = sc_ws.w_abc;
                        for (int32_t ch : nd.children) {
                            if (ch != v_id && ch != id_A && ch != id_B && ch != id_C) {
                                masked_upward_msg_into(ch, realiz.loc_in[ch], sc_ws.msg_buf);
                                sc_ws.prod_buf.array() *= sc_ws.msg_buf.array();
                                sc += masked_upward_sc(ch, sc_ws.log_sc[ch]);
                            }
                        }
                        Scalar mx = sc_ws.prod_buf.maxCoeff();
                        if (mx > 0.0) {
                            sc_ws.prod_buf /= mx;
                            sc += std::log(mx);
                        }
                        realiz.loc_in[nid] = sc_ws.prod_buf;
                        sc_ws.log_sc[nid] = sc;
                    } else {
                        sc_ws.prod_buf.setOnes();
                        Scalar sc = 0.0;
                        for (int32_t ch : nd.children) {
                            masked_upward_msg_into(ch, realiz.loc_in[ch], sc_ws.msg_buf);
                            sc_ws.prod_buf.array() *= sc_ws.msg_buf.array();
                            sc += masked_upward_sc(ch, sc_ws.log_sc[ch]);
                        }
                        Scalar mx = sc_ws.prod_buf.maxCoeff();
                        if (mx > 0.0) {
                            sc_ws.prod_buf /= mx;
                            sc += std::log(mx);
                        }
                        realiz.loc_in[nid] = sc_ws.prod_buf;
                        sc_ws.log_sc[nid] = sc;
                    }
                }
                Scalar root_dot = std::max<Scalar>(1e-300, root_pi.dot(realiz.loc_in[active_tree.root_id]));
                realiz.log_l = sc_ws.log_sc[active_tree.root_id] + std::log(root_dot);
                if (realiz.log_l > max_realiz_ll) max_realiz_ll = realiz.log_l;

                for (size_t nid = 0; nid < act_nodes; ++nid) {
                    sc_ws.node_post[nid].setZero();
                }
                std::fill_n(sc_ws.outside_done.data(), act_nodes, 0);
                sc_ws.node_post[active_tree.root_id] = root_pi;
                for (auto it = active_tree.post_order.rbegin(); it != active_tree.post_order.rend(); ++it) {
                    int32_t uid = *it;
                    const auto& u_nd = active_tree.nodes[uid];
                    if (u_nd.children.empty() || sc_ws.outside_done[uid]) continue;

                    if (r_idx < 0 && uid >= 0 && static_cast<size_t>(uid) < wt_wheatstone_hubs.size() &&
                        wt_wheatstone_hubs[uid].hub_u == uid) {
                        const auto& wh = wt_wheatstone_hubs[uid];
                        int32_t id_A = wh.children[0];
                        int32_t id_B = wh.children[1];
                        int32_t id_C = wh.children[2];
                        int32_t v_id = wh.bridge_v;

                        masked_upward_msg_into(id_A, realiz.loc_in[id_A], sc_ws.m_a);
                        masked_upward_msg_into(id_B, realiz.loc_in[id_B], sc_ws.m_b);
                        masked_upward_msg_into(id_C, realiz.loc_in[id_C], sc_ws.m_c);

                        Matrix P0 = branch_grid_transition_matrix(v_id, g_near, alpha_c * wh.branch_lengths[0] * conv);
                        Matrix P1 = (wh.weights[1] > 0.0)
                                  ? branch_grid_transition_matrix(v_id, g_near, alpha_c * wh.branch_lengths[1] * conv)
                                  : Matrix::Identity(S, S);
                        Matrix P2 = (wh.weights[2] > 0.0)
                                  ? branch_grid_transition_matrix(v_id, g_near, alpha_c * wh.branch_lengths[2] * conv)
                                  : Matrix::Identity(S, S);

                        sc_ws.pb0.noalias() = P0 * sc_ws.m_a.cwiseProduct(sc_ws.m_b);
                        if (wh.weights[1] > 0.0) sc_ws.pb1.noalias() = P1 * sc_ws.m_a.cwiseProduct(sc_ws.m_c);
                        else sc_ws.pb1.setZero();
                        if (wh.weights[2] > 0.0) sc_ws.pb2.noalias() = P2 * sc_ws.m_b.cwiseProduct(sc_ws.m_c);
                        else sc_ws.pb2.setZero();
                        sc_ws.w_abc = wh.weights[0] * sc_ws.pb0.cwiseProduct(sc_ws.m_c)
                                    + wh.weights[1] * sc_ws.pb1.cwiseProduct(sc_ws.m_b)
                                    + wh.weights[2] * sc_ws.pb2.cwiseProduct(sc_ws.m_a);

                        sc_ws.extra_ch.clear();
                        for (int32_t ch : u_nd.children) {
                            if (ch != v_id && ch != id_A && ch != id_B && ch != id_C) {
                                sc_ws.extra_ch.push_back(ch);
                            }
                        }
                        sc_ws.m_rest.setOnes();
                        for (int32_t d : sc_ws.extra_ch) {
                            masked_upward_msg_into(d, realiz.loc_in[d], sc_ws.msg_buf);
                            sc_ws.m_rest.array() *= sc_ws.msg_buf.array();
                        }
                        for (size_t idx = 0; idx < sc_ws.extra_ch.size(); ++idx) {
                            int32_t d = sc_ws.extra_ch[idx];
                            sc_ws.cav_buf = sc_ws.node_post[uid].cwiseProduct(sc_ws.w_abc);
                            for (size_t j = 0; j < sc_ws.extra_ch.size(); ++j) {
                                if (j != idx) {
                                    int32_t dj = sc_ws.extra_ch[j];
                                    masked_upward_msg_into(dj, realiz.loc_in[dj], sc_ws.msg_buf);
                                    sc_ws.cav_buf.array() *= sc_ws.msg_buf.array();
                                }
                            }
                            Scalar s_sum = sc_ws.cav_buf.sum();
                            if (s_sum > 0.0) sc_ws.cav_buf /= s_sum;
                            else sc_ws.cav_buf = root_pi;
                            realiz.loc_out[d] = sc_ws.cav_buf;

                            apply_site_PT_into(d, sc_ws.cav_buf, sc_ws.post_buf);
                            Scalar pd_sum = sc_ws.post_buf.sum();
                            if (pd_sum > 0.0) sc_ws.post_buf /= pd_sum;
                            else sc_ws.post_buf = root_pi;
                            sc_ws.node_post[d] = sc_ws.post_buf;
                        }

                        sc_ws.u_hub = sc_ws.node_post[uid].cwiseProduct(sc_ws.m_rest);

                        if (v_id != uid && v_id >= 0 && static_cast<size_t>(v_id) < act_nodes) {
                            sc_ws.cav_buf = sc_ws.u_hub.cwiseProduct(sc_ws.m_c);
                            Scalar sv = sc_ws.cav_buf.sum();
                            if (sv > 0.0) sc_ws.cav_buf /= sv;
                            else sc_ws.cav_buf = root_pi;
                            realiz.loc_out[v_id] = sc_ws.cav_buf;

                            sc_ws.post_buf.noalias() = P0.transpose() * sc_ws.cav_buf;
                            Scalar pv_s = sc_ws.post_buf.sum();
                            if (pv_s > 0.0) sc_ws.post_buf /= pv_s;
                            else sc_ws.post_buf = root_pi;
                            sc_ws.node_post[v_id] = sc_ws.post_buf;
                            sc_ws.outside_done[v_id] = 1;
                        }

                        sc_ws.qt0.noalias() = P0.transpose() * sc_ws.u_hub.cwiseProduct(sc_ws.m_c);
                        if (wh.weights[1] > 0.0) sc_ws.qt1.noalias() = P1.transpose() * sc_ws.u_hub.cwiseProduct(sc_ws.m_b);
                        else sc_ws.qt1.setZero();
                        if (wh.weights[2] > 0.0) sc_ws.qt2.noalias() = P2.transpose() * sc_ws.u_hub.cwiseProduct(sc_ws.m_a);
                        else sc_ws.qt2.setZero();

                        sc_ws.va = wh.weights[0] * sc_ws.qt0.cwiseProduct(sc_ws.m_b)
                                 + wh.weights[1] * sc_ws.qt1.cwiseProduct(sc_ws.m_c)
                                 + wh.weights[2] * sc_ws.u_hub.cwiseProduct(sc_ws.pb2);
                        sc_ws.vb = wh.weights[0] * sc_ws.qt0.cwiseProduct(sc_ws.m_a)
                                 + wh.weights[1] * sc_ws.u_hub.cwiseProduct(sc_ws.pb1)
                                 + wh.weights[2] * sc_ws.qt2.cwiseProduct(sc_ws.m_c);
                        sc_ws.vc = wh.weights[0] * sc_ws.u_hub.cwiseProduct(sc_ws.pb0)
                                 + wh.weights[1] * sc_ws.qt1.cwiseProduct(sc_ws.m_a)
                                 + wh.weights[2] * sc_ws.qt2.cwiseProduct(sc_ws.m_b);

                        std::array<int32_t, 3> q_ids = {id_A, id_B, id_C};
                        std::array<const Vector*, 3> q_Vs = {&sc_ws.va, &sc_ws.vb, &sc_ws.vc};
                        for (int q = 0; q < 3; ++q) {
                            int32_t qid = q_ids[q];
                            sc_ws.cav_buf = *q_Vs[q];
                            Scalar sq = sc_ws.cav_buf.sum();
                            if (sq > 0.0) sc_ws.cav_buf /= sq;
                            else sc_ws.cav_buf = root_pi;
                            realiz.loc_out[qid] = sc_ws.cav_buf;

                            apply_site_PT_into(qid, sc_ws.cav_buf, sc_ws.post_buf);
                            Scalar pq_s = sc_ws.post_buf.sum();
                            if (pq_s > 0.0) sc_ws.post_buf /= pq_s;
                            else sc_ws.post_buf = root_pi;
                            sc_ws.node_post[qid] = sc_ws.post_buf;
                        }
                        continue;
                    }

                    const size_t n_ch = u_nd.children.size();
                    if (sc_ws.child_msgs.size() < n_ch) sc_ws.child_msgs.resize(n_ch, Vector::Zero(S));
                    for (size_t k = 0; k < n_ch; ++k) {
                        int32_t vid = u_nd.children[k];
                        masked_upward_msg_into(vid, realiz.loc_in[vid], sc_ws.child_msgs[k]);
                    }
                    // Use O(n_ch * S) prefix/suffix products on polytomies to avoid O(n_ch^2 * S) loops
                    if (n_ch > 4) {
                        if (sc_ws.pref_prod.size() < n_ch + 1) sc_ws.pref_prod.resize(n_ch + 1, Vector::Ones(S));
                        if (sc_ws.suff_prod.size() < n_ch + 1) sc_ws.suff_prod.resize(n_ch + 1, Vector::Ones(S));
                        sc_ws.pref_prod[0].setOnes();
                        sc_ws.suff_prod[n_ch].setOnes();
                        for (size_t k = 0; k < n_ch; ++k) {
                            sc_ws.pref_prod[k + 1] = sc_ws.pref_prod[k].cwiseProduct(sc_ws.child_msgs[k]);
                        }
                        for (size_t k = n_ch; k > 0; --k) {
                            sc_ws.suff_prod[k - 1] = sc_ws.suff_prod[k].cwiseProduct(sc_ws.child_msgs[k - 1]);
                        }
                    }
                    for (size_t k = 0; k < n_ch; ++k) {
                        int32_t vid = u_nd.children[k];
                        sc_ws.cav_buf = sc_ws.node_post[uid];
                        if (n_ch > 4) {
                            sc_ws.cav_buf.array() *= sc_ws.pref_prod[k].array() * sc_ws.suff_prod[k + 1].array();
                        } else {
                            for (size_t j = 0; j < n_ch; ++j) {
                                if (j != k) sc_ws.cav_buf.array() *= sc_ws.child_msgs[j].array();
                            }
                        }
                        Scalar s_sum = sc_ws.cav_buf.sum();
                        if (s_sum > 0.0) sc_ws.cav_buf /= s_sum;
                        else sc_ws.cav_buf = root_pi;
                        realiz.loc_out[vid] = sc_ws.cav_buf;

                        apply_site_PT_into(vid, sc_ws.cav_buf, sc_ws.post_buf);
                        Scalar pv_sum = sc_ws.post_buf.sum();
                        if (pv_sum > 0.0) sc_ws.post_buf /= pv_sum;
                        else sc_ws.post_buf = root_pi;
                        sc_ws.node_post[vid] = sc_ws.post_buf;
                    }
                }
            }

            // Bayes-update the realization weights: w_m \propto w_m^{prior} * exp(log_l_m - max_ll)
            Scalar sum_post_w = 0.0;
            for (size_t m = 0; m < num_real; ++m) {
                auto& realiz = sc_ws.realizations[m];
                realiz.post_weight = realiz.prior_weight * std::exp(std::clamp<Scalar>(realiz.log_l - max_realiz_ll, -50.0, 0.0));
                sum_post_w += realiz.post_weight;
            }
            if (sum_post_w > 0.0) {
                for (size_t m = 0; m < num_real; ++m) sc_ws.realizations[m].post_weight /= sum_post_w;
            } else {
                sc_ws.realizations[0].post_weight = 1.0;
            }

            const Eigen::Index ec = static_cast<Eigen::Index>(c);
            for (size_t nid = 0; nid < max_tree_nodes; ++nid) {
                branch_inside[nid].col(ec).setZero();
                branch_outside[nid].col(ec).setZero();
            }
            Scalar acc_ll = 0.0;
            for (size_t m = 0; m < num_real; ++m) {
                const auto& realiz = sc_ws.realizations[m];
                if (realiz.post_weight <= 1e-9) continue;
                acc_ll += realiz.post_weight * realiz.log_l;
                for (size_t nid = 0; nid < max_tree_nodes; ++nid) {
                    if (nid >= active_tree.num_nodes() ||
                        (static_cast<int32_t>(nid) != active_tree.root_id &&
                         active_tree.nodes[nid].parent_id == INVALID_INDEX)) {
                        branch_inside[nid].col(ec).noalias() += realiz.post_weight * flat_uniform;
                        branch_outside[nid].col(ec).noalias() += realiz.post_weight * root_pi;
                    } else {
                        Scalar in_sum = realiz.loc_in[nid].sum();
                        if (in_sum > 0.0) {
                            branch_inside[nid].col(ec).noalias() += (realiz.post_weight / in_sum) * realiz.loc_in[nid];
                        } else {
                            branch_inside[nid].col(ec).noalias() += realiz.post_weight * realiz.loc_in[nid];
                        }
                        branch_outside[nid].col(ec).noalias() += realiz.post_weight * realiz.loc_out[nid];
                    }
                }
            }
            site_base_ll[c] = acc_ll;
        };

#ifdef _OPENMP
        if (!omp_in_parallel() && C >= 4) {
            #pragma omp parallel
            {
                SiteCavityScratch sc_ws;
                #pragma omp for schedule(dynamic, 4)
                for (size_t c = 0; c < C; ++c) {
                    compute_site_cavity(c, nullptr, sc_ws);
                }
            }
        } else
#endif
        {
            SiteCavityScratch sc_ws;
            for (size_t c = 0; c < C; ++c) {
                compute_site_cavity(c, nullptr, sc_ws);
            }
        }

        // Phase 4.4: Erlang-3 Minimum-Duration Baum-Welch Markov Error-Sink HMM with Schwarz BIC Selection
        // and Pass 1 Masked Cavity Recalculation (zero hardcoded grid subsets, transition rates, or sibling hacks)
        std::vector<std::vector<std::array<Scalar, 16>>> W_tensor(
            C, std::vector<std::array<Scalar, 16>>(B)
        );
        std::vector<std::vector<Scalar>> W_sink(C, std::vector<Scalar>(B, 0.0));
        std::vector<std::vector<Scalar>> markov_sink_gamma(C, std::vector<Scalar>(B, 0.0));

        Vector inv_one_minus_pi = Vector::Zero(S);
        for (int i = 0; i < S; ++i) {
            inv_one_minus_pi(i) = 1.0 / std::max<Scalar>(1e-12, 1.0 - pi_codon(i));
        }
        // Off-diagonal random-jump kernel likelihood of site c on branch bid, from its current cavities
        auto site_sink_likelihood = [&](size_t c, int32_t bid) -> Scalar {
            const Eigen::Index ec = static_cast<Eigen::Index>(c);
            const auto U = branch_outside[bid].col(ec);
            const auto L = branch_inside[bid].col(ec);
            Scalar pi_dot_L = pi_codon.dot(L);
            Scalar sink_val = 0.0;
            for (int i = 0; i < S; ++i) {
                Scalar p_sink_L_i = (pi_dot_L - pi_codon(i) * L(i)) * inv_one_minus_pi(i);
                sink_val += U(i) * std::max<Scalar>(0.0, p_sink_L_i);
            }
            return std::max<Scalar>(0.0, sink_val);
        };
        Matrix P_mh_jump = Matrix::Zero(S, S);
        std::vector<std::vector<uint8_t>> codon_dnuc(S, std::vector<uint8_t>(S, 0));
        for (int i = 0; i < S; ++i) {
            Scalar row_mh_sum = 0.0;
            for (int j = 0; j < S; ++j) {
                if (i == j) continue;
                uint8_t d = static_cast<uint8_t>(gcode.diff_matrix[static_cast<size_t>(i)][static_cast<size_t>(j)].num_diffs);
                codon_dnuc[i][j] = d;
                if (d >= 2) {
                    P_mh_jump(i, j) = pi_codon(j);
                    row_mh_sum += pi_codon(j);
                }
            }
            if (row_mh_sum > 1e-12) P_mh_jump.row(i) /= row_mh_sum;
        }

        const Scalar bic_branch_sink_threshold = 2.0 * std::log(static_cast<Scalar>(std::max<size_t>(2, B * C)));
        bool any_branch_sink_detected = false;

        auto build_branch_hadamard_in_place = [&](int32_t bid,
                                                  std::array<Scalar, 3>& br_w,
                                                  Matrix& U_mat,
                                                  Matrix& L_mat,
                                                  Matrix& RT_U,
                                                  Matrix& L_L,
                                                  std::vector<std::vector<Matrix>>& H_reg) {
            U_mat = branch_outside[bid];
            L_mat = branch_inside[bid];
            if (!routed_spr_trees.empty()) {
                for (size_t c = 0; c < C; ++c) {
                    int r_idx = site_routed_tree_idx[c];
                    if (r_idx >= 0) {
                        const Tree& spr_t = routed_spr_trees[r_idx].spr_tree;
                        if (bid < 0 || bid >= static_cast<int32_t>(spr_t.num_nodes()) ||
                            bid == spr_t.root_id || spr_t.nodes[bid].parent_id == INVALID_INDEX) {
                            U_mat.col(static_cast<Eigen::Index>(c)) = root_pi;
                            L_mat.col(static_cast<Eigen::Index>(c)).setOnes();
                        }
                    }
                }
            }
            br_w = {0.0, 1.0, 0.0};
            if (num_k_regimes == 3 && dfel_analyzer && bid >= 0 && bid < static_cast<int32_t>(dfel_analyzer->branch_regime_weights.size())) {
                const auto& wv = dfel_analyzer->branch_regime_weights[bid];
                if (wv.size() == 3) { br_w[0] = wv[0]; br_w[1] = wv[1]; br_w[2] = wv[2]; }
            }
            for (size_t k_reg = 0; k_reg < num_k_regimes; ++k_reg) {
                Scalar wk = (num_k_regimes == 1) ? 1.0 : br_w[k_reg];
                if (wk <= 1e-6) continue;
                for (size_t g = 0; g < G; ++g) {
                    RT_U.noalias() = regime_spectral_grids[k_reg][g].R.transpose() * U_mat;
                    L_L.noalias()  = regime_spectral_grids[k_reg][g].L * L_mat;
                    H_reg[k_reg][g] = RT_U.cwiseProduct(L_L);
                }
            }
        };

        auto eval_hadamard_at = [&](const std::vector<std::vector<Matrix>>& H_reg,
                                    const std::array<Scalar, 3>& br_w,
                                    size_t c, size_t g_idx, Scalar eff_t) -> Scalar {
            Scalar t_pos = std::max<Scalar>(0.0, eff_t);
            Scalar val = 0.0;
            for (size_t k_reg = 0; k_reg < num_k_regimes; ++k_reg) {
                Scalar wk = (num_k_regimes == 1) ? 1.0 : br_w[k_reg];
                if (wk <= 1e-6) continue;
                Vector exp_d = (regime_spectral_grids[k_reg][g_idx].evals.array() * t_pos).exp();
                val += wk * H_reg[k_reg][g_idx].col(static_cast<Eigen::Index>(c)).dot(exp_d);
            }
            return std::max<Scalar>(1e-15, val);
        };

        auto populate_branch_w_tensor = [&](size_t bi,
                                            int32_t bid,
                                            const std::vector<std::vector<Matrix>>& H_reg,
                                            const std::array<Scalar, 3>& br_w,
                                            const std::vector<Scalar>* cached_f_sink) {
            Scalar bl = work_tree.nodes[bid].branch_length * conv;
            for (size_t c = 0; c < C; ++c) {
                Scalar c_bl = bl;
                int r_idx = site_routed_tree_idx[c];
                if (r_idx >= 0) {
                    const Tree& spr_t = routed_spr_trees[r_idx].spr_tree;
                    if (bid < 0 || bid >= static_cast<int32_t>(spr_t.num_nodes()) ||
                        bid == spr_t.root_id || spr_t.nodes[bid].parent_id == INVALID_INDEX) {
                        for (size_t g = 0; g < G; ++g) W_tensor[c][bi][g] = 1.0;
                        W_sink[c][bi] = 1.0;
                        continue;
                    }
                    c_bl = spr_t.nodes[bid].branch_length * conv;
                }
                Scalar eff_site_bl = site_alpha[c] * c_bl;
                for (size_t g = 0; g < G; ++g) {
                    W_tensor[c][bi][g] = eval_hadamard_at(H_reg, br_w, c, g, eff_site_bl);
                }
                Scalar ref = std::max<Scalar>(1e-30, W_tensor[c][bi][site_g_near[c]]);
                for (size_t g = 0; g < G; ++g) {
                    W_tensor[c][bi][g] /= ref;
                }
                Scalar g_mkt = markov_sink_gamma[c][bi];
                if (g_mkt >= 0.50) {
                    for (size_t g = 0; g < G; ++g) {
                        W_tensor[c][bi][g] = (1.0 - g_mkt) * W_tensor[c][bi][g] + g_mkt * 1.0;
                    }
                    W_sink[c][bi] = 1.0;
                } else {
                    Scalar fs = cached_f_sink ? (*cached_f_sink)[c] : site_sink_likelihood(c, bid);
                    W_sink[c][bi] = fs / ref;
                }
            }
        };

        const size_t hadamard_bytes_per_thread =
            std::max<size_t>(1, (num_k_regimes * G + 4) * static_cast<size_t>(S) * std::max<size_t>(1, C) * sizeof(Scalar));
        const int max_hadamard_threads = std::max(1, static_cast<int>((512ULL * 1024ULL * 1024ULL) / hadamard_bytes_per_thread));
        (void)max_hadamard_threads;

        #ifdef _OPENMP
        #pragma omp parallel num_threads(std::min(omp_get_max_threads(), max_hadamard_threads)) reduction(||:any_branch_sink_detected)
        #endif
        {
            Matrix U_mat(S, C), L_mat(S, C), RT_U(S, C), L_L(S, C);
            std::vector<std::vector<Matrix>> H_reg(num_k_regimes, std::vector<Matrix>(G, Matrix::Zero(S, C)));
            std::vector<Scalar> f_sink(C, 0.0);
            std::vector<bool> is_homologous_site(C, true);
            std::vector<Scalar> log_em1(C, -30.0);
            const Scalar NEG_INF = -1e25;
            std::vector<std::array<Scalar, 4>> f(C, {NEG_INF, NEG_INF, NEG_INF, NEG_INF});
            std::vector<std::array<Scalar, 4>> b(C, {NEG_INF, NEG_INF, NEG_INF, NEG_INF});

            #ifdef _OPENMP
            #pragma omp for schedule(dynamic, 8)
            #endif
            for (size_t bi = 0; bi < B; ++bi) {
                int32_t bid = active_branches[bi];
                Scalar raw_bl = work_tree.nodes[bid].branch_length * conv;
                std::array<Scalar, 3> br_w;
                build_branch_hadamard_in_place(bid, br_w, U_mat, L_mat, RT_U, L_L, H_reg);

                size_t n_homologous = 0;
                for (size_t c = 0; c < C; ++c) {
                    f_sink[c] = site_sink_likelihood(c, bid);
                    Scalar f_raw = eval_hadamard_at(H_reg, br_w, c, site_g_near[c], site_alpha[c] * raw_bl);
                    if (f_raw >= f_sink[c]) {
                        is_homologous_site[c] = true;
                        n_homologous++;
                    } else {
                        is_homologous_site[c] = false;
                    }
                }

                Scalar ref_bl = raw_bl;
                if (n_homologous > 0 && n_homologous < C && raw_bl > 1e-4) {
                    auto eval_clean_bl_ll = [&](Scalar cand_bl) -> Scalar {
                        Scalar ll = 0.0;
                        for (size_t c = 0; c < C; ++c) {
                            if (!is_homologous_site[c]) continue;
                            ll += std::log(eval_hadamard_at(H_reg, br_w, c, site_g_near[c], site_alpha[c] * cand_bl));
                        }
                        return ll;
                    };
                    Scalar lo_b = 1e-4, hi_b = raw_bl;
                    for (int it = 0; it < 12; ++it) {
                        Scalar m1 = lo_b + 0.381966 * (hi_b - lo_b);
                        Scalar m2 = lo_b + 0.618034 * (hi_b - lo_b);
                        if (eval_clean_bl_ll(m1) > eval_clean_bl_ll(m2)) hi_b = m2;
                        else lo_b = m1;
                    }
                    ref_bl = 0.5 * (lo_b + hi_b);
                }

                for (size_t c = 0; c < C; ++c) {
                    Scalar site_eff_bl = site_alpha[c] * ref_bl;
                    Scalar ref_val = eval_hadamard_at(H_reg, br_w, c, site_g_near[c], site_eff_bl);
                    for (size_t g = 0; g < G; ++g) {
                        Scalar bio_l = emp_grid_prior[g] * eval_hadamard_at(H_reg, br_w, c, g, site_eff_bl);
                        if (bio_l > ref_val) ref_val = bio_l;
                    }
                    W_sink[c][bi] = std::max<Scalar>(0.0, f_sink[c] / std::max<Scalar>(1e-30, ref_val));
                }

                bool branch_sink_triggered = false;
                if (C >= 3) {
                    auto lse = [](Scalar a, Scalar b_val) -> Scalar {
                        if (a <= -1e20) return b_val;
                        if (b_val <= -1e20) return a;
                        Scalar mx = std::max(a, b_val);
                        return mx + std::log(std::exp(a - mx) + std::exp(b_val - mx));
                    };
                    for (size_t c = 0; c < C; ++c) {
                        log_em1[c] = std::min<Scalar>(8.0, std::log(std::max<Scalar>(1e-15, W_sink[c][bi])));
                    }

                    Scalar eps_b = 1.0 / static_cast<Scalar>(std::max<size_t>(100, C));
                    Scalar rho_b = 0.75;
                    Scalar log_Z = 0.0;

                    for (int em_it = 0; em_it < 8; ++em_it) {
                        Scalar log_1m_eps = std::log(1.0 - eps_b);
                        Scalar log_eps = std::log(eps_b);
                        Scalar log_1m_rho = std::log(1.0 - rho_b);
                        Scalar log_rho = std::log(rho_b);

                        f[0] = {log_1m_eps, log_eps + log_em1[0], NEG_INF, NEG_INF};
                        for (size_t c = 1; c < C; ++c) {
                            f[c][0] = lse(f[c - 1][0] + log_1m_eps, f[c - 1][3] + log_1m_rho);
                            f[c][1] = f[c - 1][0] + log_eps + log_em1[c];
                            f[c][2] = f[c - 1][1] + log_em1[c];
                            f[c][3] = lse(f[c - 1][2], f[c - 1][3] + log_rho) + log_em1[c];
                        }
                        log_Z = lse(f[C - 1][0], f[C - 1][3]);

                        b[C - 1] = {0.0, NEG_INF, NEG_INF, 0.0};
                        for (int c = static_cast<int>(C) - 2; c >= 0; --c) {
                            b[c][0] = lse(log_1m_eps + b[c + 1][0], log_eps + log_em1[c + 1] + b[c + 1][1]);
                            b[c][1] = log_em1[c + 1] + b[c + 1][2];
                            b[c][2] = log_em1[c + 1] + b[c + 1][3];
                            b[c][3] = lse(log_1m_rho + b[c + 1][0], log_rho + log_em1[c + 1] + b[c + 1][3]);
                        }

                        Scalar xi_01 = 0.0, sum_g0 = 0.0, xi_33 = 0.0, sum_g3 = 0.0;
                        for (size_t c = 0; c + 1 < C; ++c) {
                            sum_g0 += std::exp(std::clamp<Scalar>(f[c][0] + b[c][0] - log_Z, -60.0, 0.0));
                            xi_01  += std::exp(std::clamp<Scalar>(f[c][0] + log_eps + log_em1[c + 1] + b[c + 1][1] - log_Z, -60.0, 0.0));
                            sum_g3 += std::exp(std::clamp<Scalar>(f[c][3] + b[c][3] - log_Z, -60.0, 0.0));
                            xi_33  += std::exp(std::clamp<Scalar>(f[c][3] + log_rho + log_em1[c + 1] + b[c + 1][3] - log_Z, -60.0, 0.0));
                        }
                        Scalar min_eps = 1.0 / static_cast<Scalar>(std::max<size_t>(100, B * C));
                        eps_b = std::clamp<Scalar>(xi_01 / std::max<Scalar>(1.0, sum_g0), min_eps, 0.05);
                        if (sum_g3 > 1e-4) {
                            rho_b = std::clamp<Scalar>(xi_33 / sum_g3, 0.25, 1.0 - 1.0 / static_cast<Scalar>(C));
                        }
                    }

                    if (2.0 * log_Z > bic_branch_sink_threshold) {
                        Scalar sum_gamma = 0.0;
                        for (size_t c = 0; c < C; ++c) {
                            Scalar g1 = std::exp(std::clamp<Scalar>(f[c][1] + b[c][1] - log_Z, -60.0, 0.0))
                                      + std::exp(std::clamp<Scalar>(f[c][2] + b[c][2] - log_Z, -60.0, 0.0))
                                      + std::exp(std::clamp<Scalar>(f[c][3] + b[c][3] - log_Z, -60.0, 0.0));
                            markov_sink_gamma[c][bi] = std::clamp<Scalar>(g1, 0.0, 1.0);
                            sum_gamma += markov_sink_gamma[c][bi];
                        }
                        if (sum_gamma >= 0.50) {
                            branch_sink_triggered = true;
                            any_branch_sink_detected = true;
                            auto eval_unmasked_bl_ll = [&](Scalar cand_bl) -> Scalar {
                                Scalar ll = 0.0;
                                for (size_t c = 0; c < C; ++c) {
                                    Scalar w_clean = 1.0 - markov_sink_gamma[c][bi];
                                    if (w_clean <= 1e-4) continue;
                                    ll += w_clean * std::log(eval_hadamard_at(H_reg, br_w, c, site_g_near[c], site_alpha[c] * cand_bl));
                                }
                                return ll;
                            };
                            Scalar lo_b = 1e-4, hi_b = raw_bl;
                            for (int it = 0; it < 12; ++it) {
                                Scalar m1 = lo_b + 0.381966 * (hi_b - lo_b);
                                Scalar m2 = lo_b + 0.618034 * (hi_b - lo_b);
                                if (eval_unmasked_bl_ll(m1) > eval_unmasked_bl_ll(m2)) hi_b = m2;
                                else lo_b = m1;
                            }
                            work_tree.nodes[bid].branch_length = (0.5 * (lo_b + hi_b)) / conv;
                        }
                    }
                }

                // Populate W_tensor directly from H_reg now; only recompute if any branch triggers Pass 1 masking
                if (!branch_sink_triggered) {
                    populate_branch_w_tensor(bi, bid, H_reg, br_w, &f_sink);
                }
            }
        }

        // Pass 1 Cavity Recalculation: Only executed when at least one branch triggered the Schwarz BIC error-sink gate
        if (any_branch_sink_detected) {
#ifdef _OPENMP
            if (!omp_in_parallel() && C >= 4) {
                #pragma omp parallel
                {
                    SiteCavityScratch sc_ws;
                    std::vector<Scalar> node_mask(max_tree_nodes, 0.0);
                    #pragma omp for schedule(dynamic, 4)
                    for (size_t c = 0; c < C; ++c) {
                        bool site_has_mask = false;
                        for (size_t bi = 0; bi < B; ++bi) {
                            if (markov_sink_gamma[c][bi] > 1e-3) {
                                int32_t bid = active_branches[bi];
                                if (bid >= 0 && static_cast<size_t>(bid) < max_tree_nodes) {
                                    node_mask[bid] = markov_sink_gamma[c][bi];
                                    site_has_mask = true;
                                }
                            }
                        }
                        if (site_has_mask) {
                            compute_site_cavity(c, &node_mask, sc_ws);
                            std::fill(node_mask.begin(), node_mask.end(), 0.0);
                        }
                    }
                }
            } else
#endif
            {
                SiteCavityScratch sc_ws;
                std::vector<Scalar> node_mask(max_tree_nodes, 0.0);
                for (size_t c = 0; c < C; ++c) {
                    bool site_has_mask = false;
                    for (size_t bi = 0; bi < B; ++bi) {
                        if (markov_sink_gamma[c][bi] > 1e-3) {
                            int32_t bid = active_branches[bi];
                            if (bid >= 0 && static_cast<size_t>(bid) < max_tree_nodes) {
                                node_mask[bid] = markov_sink_gamma[c][bi];
                                site_has_mask = true;
                            }
                        }
                    }
                    if (site_has_mask) {
                        compute_site_cavity(c, &node_mask, sc_ws);
                        std::fill(node_mask.begin(), node_mask.end(), 0.0);
                    }
                }
            }

            #ifdef _OPENMP
            #pragma omp parallel num_threads(std::min(omp_get_max_threads(), max_hadamard_threads))
            #endif
            {
                Matrix U_mat(S, C), L_mat(S, C), RT_U(S, C), L_L(S, C);
                std::vector<std::vector<Matrix>> H_reg(num_k_regimes, std::vector<Matrix>(G, Matrix::Zero(S, C)));
                #ifdef _OPENMP
                #pragma omp for schedule(dynamic, 8)
                #endif
                for (size_t bi = 0; bi < B; ++bi) {
                    int32_t bid = active_branches[bi];
                    std::array<Scalar, 3> br_w;
                    build_branch_hadamard_in_place(bid, br_w, U_mat, L_mat, RT_U, L_L, H_reg);
                    populate_branch_w_tensor(bi, bid, H_reg, br_w, nullptr);
                }
            }
        }

        // Helper for continuous ω evaluation on site c, branch bi via log-linear interpolation of W_tensor[c][bi]
        auto eval_branch_site_omega = [&](size_t c, size_t bi, Scalar omega_val) -> Scalar {
            Scalar w = std::clamp<Scalar>(omega_val, omega_grid.front(), omega_grid.back());
            if (w <= omega_grid[0]) return W_tensor[c][bi][0];
            if (w >= omega_grid[G - 1]) return W_tensor[c][bi][G - 1];
            size_t hi = 1;
            while (hi < G && omega_grid[hi] < w) ++hi;
            size_t lo = hi - 1;
            Scalar span = std::max<Scalar>(1e-12, omega_grid[hi] - omega_grid[lo]);
            Scalar frac = (w - omega_grid[lo]) / span;
            Scalar v_lo = W_tensor[c][bi][lo];
            Scalar v_hi = W_tensor[c][bi][hi];
            return (1.0 - frac) * v_lo + frac * v_hi;
        };

        // Pre-diagonalize Q_syn and Q_non or use a fast spectral decomposition helper for arbitrary (α, β)
        // Notice: Q(α, β) = α (Q_syn + (β/α) Q_non). For any ratio ω = β/α, we can either diagonalize
        // symmetric(Q(1, ω)) once per Nelder-Mead step (only ONE 61x61 eigendecomposition for all B branches!)
        // instead of computing B separate matrix exponentials per evaluation!
        Vector sqrt_pi_base = pi_codon.array().max(1e-15).sqrt();
        Vector inv_sqrt_pi_base = 1.0 / sqrt_pi_base.array();
        (void)inv_sqrt_pi_base;

        auto spectral_decompose_regime_omega = [&](size_t k_reg, Scalar omega_val) -> SpectralDecomp {
            Matrix Q_w = m_syn_reg[k_reg].Q + omega_val * m_non_reg[k_reg].Q;
            for (int i = 0; i < S; ++i) {
                Q_w(i, i) = 0.0;
                Q_w(i, i) = -Q_w.row(i).sum();
            }
            Matrix sym = sqrt_pi_reg[k_reg].asDiagonal() * Q_w * inv_sqrt_pi_reg[k_reg].asDiagonal();
            sym = 0.5 * (sym + sym.transpose());
            if (omega_val == 0.0) {
                return spectral_decompose_block_diag(
                    sym, sqrt_pi_reg[k_reg], inv_sqrt_pi_reg[k_reg], syn_components_reg[k_reg]);
            }
            Eigen::SelfAdjointEigenSolver<Matrix> es(sym);
            SpectralDecomp sd;
            sd.evals = es.eigenvalues();
            sd.R = inv_sqrt_pi_reg[k_reg].asDiagonal() * es.eigenvectors();
            sd.L = es.eigenvectors().transpose() * sqrt_pi_reg[k_reg].asDiagonal();
            return sd;
        };

        // ---------------------------------------------------------------------
        // 3A. MEME Episodic Site Scan + Decision 1 Active-Set Continuous Polish
        // ---------------------------------------------------------------------
        res.site_atlas.resize(C);
        std::vector<size_t> branch_epi_counts(B, 0);

        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic)
        #endif
        for (size_t c = 0; c < C; ++c) {
            auto& entry = res.site_atlas[c];
            entry.site_index = c;
            entry.column_homology_posterior = (c < res.joint_align.site_homology_posteriors.size())
                                            ? res.joint_align.site_homology_posteriors[c] : 1.0;
            entry.ensemble_paths_evaluated = site_ensemble_k[c];
            if (site_routed_tree_idx[c] >= 0) {
                entry.active_topology_label = routed_spr_trees[site_routed_tree_idx[c]].label;
            }

            if (c < res.joint_align.site_results.size()) {
                const auto& sr = res.joint_align.site_results[c];
                entry.gap_fraction = sr.gap_fraction;
                entry.in_indel_window = sr.in_indel_window;
                entry.alpha = sr.marginalized_alpha;
                entry.beta_pervasive = sr.marginalized_beta;
                entry.fel_lrt = sr.marginalized_lrt;
                entry.fel_p_value = sr.marginalized_p_value;
                entry.rigid_alignment_artifact_eliminated = sr.artifact_eliminated;
            }
            if (dfel_analyzer && c < dfel_analyzer->site_results.size()) {
                entry.dfel_lrt = dfel_analyzer->site_results[c].lrt;
                entry.dfel_p_value = dfel_analyzer->site_results[c].p_value;
                if (site_routed_tree_idx[c] < 0) {
                    entry.alpha = dfel_analyzer->site_results[c].alpha;
                    entry.beta_pervasive = dfel_analyzer->site_results[c].beta;
                }
            } else if (res.directional_drift_active && dfel_analyzer) {
                Scalar df_null_ll = 0.0;
                for (size_t bi = 0; bi < B; ++bi) df_null_ll += std::log(std::max<Scalar>(1e-30, W_tensor[c][bi][8]));
                Scalar df_alt_ll = df_null_ll;
                size_t best_df_g = 8;
                for (size_t g = 0; g < G; ++g) {
                    Scalar ll = 0.0;
                    for (size_t bi = 0; bi < B; ++bi) ll += std::log(std::max<Scalar>(1e-30, W_tensor[c][bi][g]));
                    if (ll > df_alt_ll) { df_alt_ll = ll; best_df_g = g; }
                }
                Scalar w_lo = (best_df_g > 0) ? omega_grid[best_df_g - 1] : omega_grid[0];
                Scalar w_hi = (best_df_g + 1 < G) ? omega_grid[best_df_g + 1] : omega_grid[G - 1];
                Scalar best_df_w = omega_grid[best_df_g];
                for (int it = 0; it < 10; ++it) {
                    Scalar m1 = w_lo + 0.381966 * (w_hi - w_lo);
                    Scalar m2 = w_lo + 0.618034 * (w_hi - w_lo);
                    Scalar l1 = 0.0, l2 = 0.0;
                    for (size_t bi = 0; bi < B; ++bi) {
                        l1 += std::log(std::max<Scalar>(1e-30, eval_branch_site_omega(c, bi, m1)));
                        l2 += std::log(std::max<Scalar>(1e-30, eval_branch_site_omega(c, bi, m2)));
                    }
                    if (l1 > l2) { w_hi = m2; if (l1 > df_alt_ll) { df_alt_ll = l1; best_df_w = m1; } }
                    else { w_lo = m1; if (l2 > df_alt_ll) { df_alt_ll = l2; best_df_w = m2; } }
                }
                entry.dfel_lrt = std::max<Scalar>(0.0, 2.0 * (df_alt_ll - df_null_ll));
                entry.dfel_p_value = std::erfc(std::sqrt(entry.dfel_lrt / 2.0));
                if (site_routed_tree_idx[c] < 0) {
                    entry.beta_pervasive = best_df_w * std::max<Scalar>(0.05, entry.alpha);
                }
            } else {
                entry.dfel_lrt = entry.fel_lrt;
                entry.dfel_p_value = entry.fel_p_value;
            }

            // Count non-gap taxa and distinct amino acids in the MAP column (E6, E11):
            // 1. Columns with < 3 non-gap sequences lack sufficient evolutionary branch support for site testing.
            // 2. Columns with <= 1 distinct amino acid across all non-gap sequences in the MAP alignment have zero
            //    observed amino-acid variation and cannot support positive diversifying selection (beta > alpha or beta+ > alpha).
            size_t non_gap_taxa = 0;
            uint32_t aa_bitmask = 0;
            size_t distinct_map_aa = 0;
            for (size_t t = 0; t < N; ++t) {
                int8_t cod = aln.sequences[t].codons[c];
                if (cod >= 0 && cod < S) {
                    non_gap_taxa++;
                    int a_idx = aa_char_to_index(gcode.sense_codon_aa[cod]);
                    if (a_idx >= 0 && a_idx < 20) {
                        uint32_t bit = (1u << static_cast<uint32_t>(a_idx));
                        if ((aa_bitmask & bit) == 0) {
                            aa_bitmask |= bit;
                            distinct_map_aa++;
                        }
                    }
                }
            }
            if (non_gap_taxa < 3) {
                entry.alpha = 0.0;
                entry.meme_alpha = 0.0;
                entry.beta_pervasive = 0.0;
                entry.fel_lrt = 0.0;
                entry.fel_p_value = 1.0;
                entry.dfel_lrt = 0.0;
                entry.dfel_p_value = 1.0;
                entry.beta_minus = 0.0;
                entry.beta_plus = 0.0;
                entry.weight_plus = 0.0;
                entry.meme_lrt = 0.0;
                entry.meme_p_value = 1.0;
                entry.max_branch_ebf = 0.0;
                entry.num_episodic_branches = 0;
                entry.top_episodic_branches.clear();
                continue;
            }
            if (distinct_map_aa <= 1) {
                const Scalar orig_beta = entry.beta_pervasive;
                const bool active_was_fp = (orig_beta > entry.alpha);
                bool fel_was_fp = active_was_fp;
                if (c < res.joint_align.site_results.size()) {
                    const auto& sr_c = res.joint_align.site_results[c];
                    fel_was_fp = (sr_c.marginalized_beta > sr_c.marginalized_alpha);
                }
                entry.beta_pervasive = 0.0;
                entry.meme_alpha = entry.alpha;
                if (fel_was_fp) {
                    entry.fel_lrt = 0.0;
                    entry.fel_p_value = 1.0;
                }
                if (res.directional_drift_active) {
                    if (active_was_fp) {
                        entry.dfel_lrt = 0.0;
                        entry.dfel_p_value = 1.0;
                    }
                } else {
                    entry.dfel_lrt = entry.fel_lrt;
                    entry.dfel_p_value = entry.fel_p_value;
                }
                entry.beta_minus = 0.0;
                entry.beta_plus = 0.0;
                entry.weight_plus = 0.0;
                entry.meme_lrt = 0.0;
                entry.meme_p_value = 1.0;
                entry.max_branch_ebf = 0.0;
                entry.num_episodic_branches = 0;
                entry.top_episodic_branches.clear();
                continue;
            }

            // Stage 1 coarse grid screen on W_tensor[c]
            Scalar best_null_ll = -1e18;
            size_t best_g_null = 6;
            for (size_t g0 = 0; g0 <= 8; ++g0) {
                Scalar ll = 0.0;
                for (size_t bi = 0; bi < B; ++bi) ll += std::log(W_tensor[c][bi][g0]);
                if (ll > best_null_ll) {
                    best_null_ll = ll;
                    best_g_null = g0;
                }
            }

            Scalar best_alt_ll = best_null_ll;
            size_t best_g_minus = best_g_null;
            size_t best_g_plus = 8;
            Scalar best_w_plus = 0.0;

            const std::array<Scalar, 7> w_grid = {0.02, 0.05, 0.10, 0.20, 0.35, 0.55, 0.80};
            for (size_t gm = 0; gm <= 8; ++gm) {
                for (size_t gp = 9; gp < G; ++gp) {
                    for (Scalar wp : w_grid) {
                        Scalar ll = 0.0;
                        for (size_t bi = 0; bi < B; ++bi) {
                            Scalar mix = (1.0 - wp) * W_tensor[c][bi][gm] + wp * W_tensor[c][bi][gp];
                            ll += std::log(std::max<Scalar>(1e-30, mix));
                        }
                        if (ll > best_alt_ll) {
                            best_alt_ll = ll;
                            best_g_minus = gm;
                            best_g_plus = gp;
                            best_w_plus = wp;
                        }
                    }
                }
            }

            Scalar w_minus_opt = omega_grid[best_g_minus];
            Scalar w_plus_opt = omega_grid[best_g_plus];
            Scalar wp_opt = best_w_plus;

            Scalar screen_lrt = std::max<Scalar>(0.0, 2.0 * (best_alt_ll - best_null_ll));
            Scalar screen_p = (screen_lrt <= 1e-6) ? 1.0
                : (0.30 * stats::chi2_p_value(screen_lrt, 1.0) + 0.37 * stats::chi2_p_value(screen_lrt, 2.0));

            Scalar eff_alpha = entry.alpha;
            entry.meme_alpha = entry.alpha;
            Scalar raw_meme_lrt = screen_lrt;

            // Decision 1 (Upgraded + Spectral-Accelerated): Exact 4D/3D Nelder-Mead Felsenstein Pruning Polish
            // Diagonalizes Q^{(k)}(1, w1) and Q^{(k)}(1, w+) ONCE per Nelder-Mead evaluation and computes all B branch
            // matrices via Softmax-weighted R^{(k)} * exp(alpha * t_b * evals^{(k)}) * L^{(k)}!
            if (screen_p < settings.active_set_screen_p || entry.beta_pervasive > entry.alpha) {
                entry.meme_polished = true;
                int r_idx = site_routed_tree_idx[c];
                const Tree& active_tree = (r_idx >= 0) ? routed_spr_trees[r_idx].spr_tree : work_tree;
                const auto& active_l2t = (r_idx >= 0) ? routed_spr_trees[r_idx].leaf_to_taxon : leaf_to_taxon;

                SitePattern pat;
                pat.states.resize(N);
                std::vector<Scalar> branch_mask_gamma(active_tree.num_nodes(), 0.0);
                std::vector<bool> taxon_masked(N, false);
                for (size_t bi = 0; bi < B; ++bi) {
                    const Scalar gm = markov_sink_gamma[c][bi];
                    if (gm >= 0.50) {
                        int32_t bid = active_branches[bi];
                        if (bid >= 0 && static_cast<size_t>(bid) < branch_mask_gamma.size()) {
                            branch_mask_gamma[static_cast<size_t>(bid)] = gm;
                        }
                        if (bid >= 0 && static_cast<size_t>(bid) < active_tree.num_nodes() &&
                            active_tree.nodes[bid].is_leaf && static_cast<size_t>(bid) < active_l2t.size()) {
                            size_t tid = active_l2t[bid];
                            if (tid < N) taxon_masked[tid] = true;
                        }
                    }
                }
                bool is_invar = true;
                int8_t first_st = -1;
                for (size_t t = 0; t < N; ++t) {
                    int8_t st = aln.sequences[t].codons[c];
                    pat.states[t] = st;
                    if (!taxon_masked[t] && st >= 0) {
                        if (first_st == -1) first_st = st;
                        else if (st != first_st) is_invar = false;
                    }
                }
                pat.weight = 1;

                if (is_invar) {
                    raw_meme_lrt = 0.0;
                    wp_opt = 0.0;
                    entry.meme_alpha = eff_alpha;
                    entry.beta_minus = w_minus_opt * eff_alpha;
                    entry.beta_plus = entry.beta_minus;
                    entry.weight_plus = 0.0;
                } else {
                    std::vector<Scalar> site_leaf_pp;
                    if (aln.has_soft_leaves_at_site(c)) {
                        aln.extract_site_leaf_posteriors(c, site_leaf_pp);
                        for (size_t t = 0; t < N; ++t) {
                            if (taxon_masked[t] || pat.states[t] < 0) site_leaf_pp[t] = 1.0;
                        }
                    }
                    const std::vector<Scalar>* site_leaf_pp_ptr = site_leaf_pp.empty() ? nullptr : &site_leaf_pp;

                    std::vector<Vector> t_node_L(active_tree.num_nodes(), Vector::Zero(S));
                    std::vector<double> t_node_sc(active_tree.num_nodes(), 0.0);
                    std::vector<int8_t> t_exact_st(active_tree.num_nodes(), -1);
                    Vector sp_tmp1(S), sp_tmpp(S), sp_msg(S), sp_e122(2 * S);
                    Matrix sp_P_mix(S, S), sp_P_floor(S, S);
                    std::vector<Matrix> sp_R122_reg(num_k_regimes, Matrix(S, 2 * S));
                    std::vector<Matrix> sp_L122_reg(num_k_regimes, Matrix(2 * S, S));
                    Matrix sp_L122_sc(2 * S, S);
                    std::vector<Matrix> P_br(active_tree.bridges.empty() ? 0 : active_tree.num_nodes());
                    std::vector<SpectralDecomp> sd1_reg(num_k_regimes), sdp_reg(num_k_regimes);
                    Scalar cached_w1 = -1.0, cached_wp = -1.0;
                    bool pair_122_valid = false;
                    const size_t fallback_k = (num_k_regimes == 3) ? 1 : 0;

                    auto eval_exact_meme_ll = [&](Scalar a_val, Scalar w1_val, Scalar p1_val, Scalar b_plus_val) -> Scalar {
                        Scalar a_pos = std::max<Scalar>(1e-5, a_val);
                        Scalar w_plus_val = b_plus_val / a_pos;
                        if (std::abs(w1_val - cached_w1) > 1e-12) {
                            for (size_t k_reg = 0; k_reg < num_k_regimes; ++k_reg) {
                                sd1_reg[k_reg] = spectral_decompose_regime_omega(k_reg, w1_val);
                            }
                            cached_w1 = w1_val;
                            pair_122_valid = false;
                        }
                        if (std::abs(w_plus_val - cached_wp) > 1e-12) {
                            for (size_t k_reg = 0; k_reg < num_k_regimes; ++k_reg) {
                                sdp_reg[k_reg] = spectral_decompose_regime_omega(k_reg, w_plus_val);
                            }
                            cached_wp = w_plus_val;
                            pair_122_valid = false;
                        }
                        const Scalar p_plus_wt = 1.0 - p1_val;
                        const MG94Matrix& root_mg = (num_k_regimes == 3 && dfel_analyzer)
                            ? dfel_analyzer->regimes[1].base_matrix : mg94_base;

                        if (active_tree.bridges.empty()) {
                            const bool single_reg_mode = (num_k_regimes == 1 || !dfel_analyzer);
                            if (!pair_122_valid) {
                                for (size_t k_reg = 0; k_reg < num_k_regimes; ++k_reg) {
                                    sp_R122_reg[k_reg].leftCols(S)  = sd1_reg[k_reg].R;
                                    sp_R122_reg[k_reg].rightCols(S) = sdp_reg[k_reg].R;
                                    sp_L122_reg[k_reg].topRows(S)    = sd1_reg[k_reg].L;
                                    sp_L122_reg[k_reg].bottomRows(S) = sdp_reg[k_reg].L;
                                }
                                pair_122_valid = true;
                            }
                            Scalar cached_int_eff_t = -1.0;
                            const Scalar floor_eff_t = a_pos * 1e-4 * conv;
                            bool floor_cached = false;

                            auto build_single_reg_P = [&](Scalar eff_t, Matrix& dst_P) {
                                sp_e122.head(S) = ((sd1_reg[fallback_k].evals.array() * eff_t).exp() * p1_val).matrix();
                                sp_e122.tail(S) = ((sdp_reg[fallback_k].evals.array() * eff_t).exp() * p_plus_wt).matrix();
                                sp_L122_sc.noalias() = sp_e122.asDiagonal() * sp_L122_reg[fallback_k];
                                dst_P.noalias() = sp_R122_reg[fallback_k] * sp_L122_sc;
                                dst_P = dst_P.cwiseMax(1e-15);
                            };

                            auto apply_br = [&](int32_t cid, const Vector& v, int8_t leaf_st, Vector& out) {
                                const Scalar eff_t = a_pos * active_tree.nodes[cid].branch_length * conv;
                                const Scalar g_mkt = (cid >= 0 && static_cast<size_t>(cid) < branch_mask_gamma.size())
                                                   ? branch_mask_gamma[static_cast<size_t>(cid)] : 0.0;
                                // 1. Leaf branches (v = e_{leaf_st}): extract single column leaf_st in O(S^2) with zero heap allocs
                                if (leaf_st >= 0 && leaf_st < S) {
                                    auto apply_leaf_regime = [&](size_t k_reg, Scalar wt_scale, bool accum_into_out) {
                                        sp_tmp1 = sd1_reg[k_reg].L.col(leaf_st);
                                        sp_tmpp = sdp_reg[k_reg].L.col(leaf_st);
                                        sp_tmp1.array() *= (sd1_reg[k_reg].evals.array() * eff_t).exp();
                                        sp_tmpp.array() *= (sdp_reg[k_reg].evals.array() * eff_t).exp();
                                        if (!accum_into_out) {
                                            out.noalias() = (wt_scale * p1_val) * (sd1_reg[k_reg].R * sp_tmp1);
                                        } else {
                                            out.noalias() += (wt_scale * p1_val) * (sd1_reg[k_reg].R * sp_tmp1);
                                        }
                                        out.noalias() += (wt_scale * p_plus_wt) * (sdp_reg[k_reg].R * sp_tmpp);
                                    };

                                    if (single_reg_mode || cid < 0 ||
                                        cid >= static_cast<int32_t>(dfel_analyzer->branch_regime_weights.size())) {
                                        apply_leaf_regime(fallback_k, 1.0, false);
                                    } else {
                                        const auto& w_vec = dfel_analyzer->branch_regime_weights[cid];
                                        bool initialized = false;
                                        for (size_t k_reg = 0; k_reg < 3; ++k_reg) {
                                            Scalar wk = (k_reg < w_vec.size()) ? w_vec[k_reg] : (k_reg == 1 ? 1.0 : 0.0);
                                            if (wk <= 1e-6) continue;
                                            apply_leaf_regime(k_reg, wk, initialized);
                                            initialized = true;
                                        }
                                        if (!initialized) out.setZero();
                                    }
                                    out = out.cwiseMax(1e-15);
                                    if (g_mkt >= 0.50) {
                                        out = ((Scalar(1.0) - g_mkt) * out.array() + g_mkt).matrix();
                                    }
                                    return;
                                }

                                // 2. Internal branches: single fused 61x122 GEMM + floor-branch cache, exact entrywise 1e-15 floor
                                if (single_reg_mode || cid < 0 ||
                                    cid >= static_cast<int32_t>(dfel_analyzer->branch_regime_weights.size())) {
                                    if (std::abs(eff_t - floor_eff_t) <= 1e-15) {
                                        if (!floor_cached) {
                                            build_single_reg_P(floor_eff_t, sp_P_floor);
                                            floor_cached = true;
                                        }
                                        out.noalias() = sp_P_floor * v;
                                    } else {
                                        if (std::abs(eff_t - cached_int_eff_t) > 1e-15) {
                                            build_single_reg_P(eff_t, sp_P_mix);
                                            cached_int_eff_t = eff_t;
                                        }
                                        out.noalias() = sp_P_mix * v;
                                    }
                                } else {
                                    const auto& w_vec = dfel_analyzer->branch_regime_weights[cid];
                                    sp_P_mix.setZero();
                                    for (size_t k_reg = 0; k_reg < 3; ++k_reg) {
                                        Scalar wk = (k_reg < w_vec.size()) ? w_vec[k_reg] : (k_reg == 1 ? 1.0 : 0.0);
                                        if (wk <= 1e-6) continue;
                                        sp_e122.head(S) = ((sd1_reg[k_reg].evals.array() * eff_t).exp() * (wk * p1_val)).matrix();
                                        sp_e122.tail(S) = ((sdp_reg[k_reg].evals.array() * eff_t).exp() * (wk * p_plus_wt)).matrix();
                                        sp_L122_sc.noalias() = sp_e122.asDiagonal() * sp_L122_reg[k_reg];
                                        sp_P_mix.noalias()  += sp_R122_reg[k_reg] * sp_L122_sc;
                                    }
                                    sp_P_mix = sp_P_mix.cwiseMax(1e-15);
                                    out.noalias() = sp_P_mix * v;
                                }
                                if (g_mkt >= 0.50) {
                                    out = ((Scalar(1.0) - g_mkt) * out.array() + g_mkt).matrix();
                                }
                            };

                            return LikelihoodEngine::compute_pattern_log_likelihood_spectral(
                                active_tree, pat, active_l2t, root_mg.pi, apply_br,
                                t_node_L, t_node_sc, t_exact_st, sp_msg, site_leaf_pp_ptr
                            );
                        }

                        for (const auto& nd : active_tree.nodes) {
                            if (nd.id != active_tree.root_id && nd.parent_id != INVALID_INDEX) {
                                Scalar eff_t = a_pos * nd.branch_length * conv;
                                if (num_k_regimes == 1 || !dfel_analyzer || nd.id < 0 ||
                                    nd.id >= static_cast<int32_t>(dfel_analyzer->branch_regime_weights.size())) {
                                    Vector e1 = (sd1_reg[fallback_k].evals.array() * eff_t).exp();
                                    Vector ep = (sdp_reg[fallback_k].evals.array() * eff_t).exp();
                                    Matrix m1 = sd1_reg[fallback_k].R * e1.asDiagonal() * sd1_reg[fallback_k].L;
                                    Matrix mp = sdp_reg[fallback_k].R * ep.asDiagonal() * sdp_reg[fallback_k].L;
                                    P_br[nd.id] = (p1_val * m1 + p_plus_wt * mp).cwiseMax(1e-15);
                                } else {
                                    const auto& w_vec = dfel_analyzer->branch_regime_weights[nd.id];
                                    Matrix P_mix = Matrix::Zero(S, S);
                                    for (size_t k_reg = 0; k_reg < 3; ++k_reg) {
                                        Scalar wk = (k_reg < w_vec.size()) ? w_vec[k_reg] : (k_reg == 1 ? 1.0 : 0.0);
                                        if (wk <= 1e-6) continue;
                                        Vector e1 = (sd1_reg[k_reg].evals.array() * eff_t).exp();
                                        Vector ep = (sdp_reg[k_reg].evals.array() * eff_t).exp();
                                        Matrix m1 = sd1_reg[k_reg].R * e1.asDiagonal() * sd1_reg[k_reg].L;
                                        Matrix mp = sdp_reg[k_reg].R * ep.asDiagonal() * sdp_reg[k_reg].L;
                                        P_mix.noalias() += wk * (p1_val * m1 + p_plus_wt * mp);
                                    }
                                    P_br[nd.id] = P_mix.cwiseMax(1e-15);
                                }
                                if (nd.id >= 0 && static_cast<size_t>(nd.id) < branch_mask_gamma.size() &&
                                    branch_mask_gamma[static_cast<size_t>(nd.id)] >= 0.50) {
                                    const Scalar g_mkt = branch_mask_gamma[static_cast<size_t>(nd.id)];
                                    P_br[nd.id] = ((Scalar(1.0) - g_mkt) * P_br[nd.id].array() + g_mkt).matrix();
                                }
                            }
                        }
                        return FELAnalyzer::compute_pattern_log_likelihood(
                            active_tree, pat, active_l2t, root_mg, P_br, t_node_L, t_node_sc, nullptr, site_leaf_pp_ptr
                        );
                    };

                    Scalar a_init = std::clamp<Scalar>(entry.alpha, 1e-3, 50.0);
                    Scalar b_init = std::clamp<Scalar>(entry.beta_pervasive, 1e-3, 200.0);
                    Scalar w1_init = std::clamp<Scalar>(b_init / std::max<Scalar>(a_init, 1e-3), 0.0, 1.0);
                    Scalar p1_init = std::clamp<Scalar>(1.0 - wp_opt, 0.05, 0.98);
                    Scalar bp_init = std::max<Scalar>(b_init * 1.5, w_plus_opt * a_init);

                    std::vector<std::array<Scalar, 4>> start_grid = {
                        {a_init, w1_init, p1_init, bp_init},
                        {a_init, w1_init, 0.75, b_init},
                        {a_init, 0.0, 0.85, std::max<Scalar>(b_init * 3.0, a_init * 2.0)},
                        {a_init, 0.25, 0.75, std::max<Scalar>(b_init * 5.0, a_init * 3.0)}
                    };
                    std::array<Scalar, 4> lb_alt = {1e-4, 0.0, 1e-5, 1e-4};
                    std::array<Scalar, 4> ub_alt = {100.0, 1.0, 1.0 - 1e-5, 1000.0};
                    auto obj_alt = [&](const std::array<Scalar, 4>& x) -> Scalar {
                        return -eval_exact_meme_ll(x[0], x[1], x[2], x[3]);
                    };
                    auto opt_alt = opt::NelderMeadND<4>::minimize(obj_alt, start_grid[0], lb_alt, ub_alt, 1e-4, 150, start_grid);

                    eff_alpha = opt_alt.x[0];
                    w_minus_opt = opt_alt.x[1];
                    Scalar p1_opt = opt_alt.x[2];
                    Scalar bp_abs = opt_alt.x[3];
                    wp_opt = 1.0 - p1_opt;
                    w_plus_opt = bp_abs / std::max<Scalar>(1e-4, eff_alpha);
                    Scalar exact_alt_ll = -opt_alt.f;

                    if (bp_abs > eff_alpha && wp_opt > 1e-5) {
                        std::vector<std::array<Scalar, 3>> null_grid = {
                            {eff_alpha, w_minus_opt, p1_opt},
                            {a_init, 1.0, 0.5},
                            {eff_alpha, 1.0, 0.5}
                        };
                        std::array<Scalar, 3> lb_null = {1e-4, 0.0, 1e-5};
                        std::array<Scalar, 3> ub_null = {100.0, 1.0, 1.0 - 1e-5};
                        auto obj_null = [&](const std::array<Scalar, 3>& x) -> Scalar {
                            return -eval_exact_meme_ll(x[0], x[1], x[2], x[0]);
                        };
                        auto opt_null = opt::NelderMeadND<3>::minimize(obj_null, null_grid[0], lb_null, ub_null, 1e-4, 120, null_grid);
                        Scalar exact_null_ll = -opt_null.f;
                        raw_meme_lrt = std::max<Scalar>(0.0, 2.0 * (exact_alt_ll - exact_null_ll));
                    } else {
                        raw_meme_lrt = 0.0;
                    }
                    entry.meme_alpha = eff_alpha;
                    entry.beta_minus = eff_alpha * w_minus_opt;
                    entry.beta_plus = bp_abs;
                    entry.weight_plus = wp_opt;
                }
            } else {
                entry.meme_alpha = entry.alpha;
                entry.beta_minus = w_minus_opt * entry.alpha;
                entry.beta_plus = w_plus_opt * entry.alpha;
                entry.weight_plus = wp_opt;
            }

            if (raw_meme_lrt <= 0.0) {
                raw_meme_lrt = 0.0;
                entry.beta_plus = entry.beta_minus;
                entry.weight_plus = 0.0;
                entry.meme_p_value = 1.0;
            }
            entry.meme_lrt = raw_meme_lrt;
            if (entry.meme_lrt <= 1e-6) {
                entry.meme_p_value = 1.0;
            } else {
                entry.meme_p_value = (2.0 / 3.0) * (
                    0.45 * std::erfc(std::sqrt(entry.meme_lrt / 2.0)) +
                    0.55 * std::exp(-entry.meme_lrt / 2.0)
                );
            }

            if (entry.meme_lrt > 0.0 && entry.weight_plus > 0.0 && entry.beta_plus > entry.meme_alpha) {
                Scalar prior_odds = entry.weight_plus / std::max<Scalar>(1e-6, 1.0 - entry.weight_plus);
                struct BrEBF { std::string name; Scalar ebf; size_t bi; };
                std::vector<BrEBF> ebfs;
                for (size_t bi = 0; bi < B; ++bi) {
                    Scalar w_m = (1.0 - entry.weight_plus) * eval_branch_site_omega(c, bi, w_minus_opt);
                    Scalar w_p = entry.weight_plus * eval_branch_site_omega(c, bi, w_plus_opt);
                    Scalar post_p = w_p / std::max<Scalar>(1e-30, w_m + w_p);
                    Scalar post_odds = post_p / std::max<Scalar>(1e-6, 1.0 - post_p);
                    Scalar ebf = post_odds / prior_odds;
                    if (ebf > entry.max_branch_ebf) entry.max_branch_ebf = ebf;
                    if (ebf >= 10.0) {
                        int32_t bid = active_branches[bi];
                        std::string bname = work_tree.nodes[bid].name.empty()
                                          ? ("Node_" + std::to_string(bid)) : work_tree.nodes[bid].name;
                        ebfs.push_back({bname, ebf, bi});
                    }
                }
                std::sort(ebfs.begin(), ebfs.end(), [](const auto& a, const auto& b) { return a.ebf > b.ebf; });
                entry.num_episodic_branches = ebfs.size();
                for (size_t k = 0; k < std::min<size_t>(3, ebfs.size()); ++k) {
                    entry.top_episodic_branches.push_back(ebfs[k].name);
                }
                if (entry.meme_p_value <= settings.p_value_threshold) {
                    for (const auto& eb : ebfs) {
                        #ifdef _OPENMP
                        #pragma omp atomic
                        #endif
                        branch_epi_counts[eb.bi]++;
                    }
                }
            }
        }

        // Shared column confidence weight w_col[c] used identically by BUSTED-E and clade/group RELAX:
        // When the gene-wide alignment has high indel uncertainty (mean column posterior < 0.985),
        // discount low-posterior indel-flanking columns via pp_c^12; otherwise use pp_c.
        std::vector<Scalar> col_conf_w(C, 1.0);
        {
            Scalar mean_pp_all = 0.0;
            for (size_t c = 0; c < C; ++c) {
                mean_pp_all += std::clamp<Scalar>(res.site_atlas[c].column_homology_posterior, 0.0, 1.0);
            }
            mean_pp_all /= static_cast<Scalar>(std::max<size_t>(1, C));
            for (size_t c = 0; c < C; ++c) {
                Scalar pp = std::clamp<Scalar>(res.site_atlas[c].column_homology_posterior, 0.0, 1.0);
                if (mean_pp_all < 0.985 && pp < 0.99) {
                    Scalar pp2 = pp * pp;
                    Scalar pp4 = pp2 * pp2;
                    col_conf_w[c] = pp4 * pp4 * pp4;
                } else {
                    col_conf_w[c] = pp;
                }
            }
        }

        // ---------------------------------------------------------------------
        // 3B. Gene-Wide BUSTED-E via EM on Shared Tensor + Rank-1 Off-Diagonal Error Sink
        //     (Decision 2: 3 Biological ω Classes + Rank-1 Instantaneous Jump Kernel P_sink)
        //     Unlike a high-ω biological rate class (which absorbs genuine 1-nt positive
        //     selection!), P_sink(i, j) = π_j / (1 - π_i) for i != j and P_sink(i, i) = 0
        //     has zero diagonal and specifically absorbs multi-nucleotide / indel-boundary
        //     mismatches where all biological 1-nt transition probabilities are ~O(t^2..t^3).
        // ---------------------------------------------------------------------
        {
            Scalar total_markov_sink_gamma = 0.0;
            for (size_t c = 0; c < C; ++c) {
                for (size_t bi = 0; bi < B; ++bi) {
                    if (markov_sink_gamma[c][bi] >= 0.50) {
                        total_markov_sink_gamma += markov_sink_gamma[c][bi];
                    }
                }
            }
            // Pack active (col_conf_w[c] > 1e-6) site-branch slices into contiguous plane-major arrays
            // so BUSTED-E EM streams linearly without pointer chasing and parallelizes over grid points.
            std::vector<size_t> active_em_sites;
            active_em_sites.reserve(C);
            for (size_t c = 0; c < C; ++c) {
                if (col_conf_w[c] > 1e-6) active_em_sites.push_back(c);
            }
            const size_t C_em = active_em_sites.size();
            const size_t M_em = C_em * B;
            std::vector<std::vector<Scalar>> W_plane(G, std::vector<Scalar>(M_em, 1.0));
            std::vector<Scalar> W_sink_flat(M_em, 0.0);
            std::vector<Scalar> pp_site_em(C_em, 0.0);
            for (size_t ci = 0; ci < C_em; ++ci) {
                const size_t c = active_em_sites[ci];
                pp_site_em[ci] = col_conf_w[c];
                const size_t base_off = ci * B;
                for (size_t bi = 0; bi < B; ++bi) {
                    W_sink_flat[base_off + bi] = W_sink[c][bi];
                }
                for (size_t g = 0; g < G; ++g) {
                    Scalar* dst = &W_plane[g][base_off];
                    for (size_t bi = 0; bi < B; ++bi) {
                        dst[bi] = W_tensor[c][bi][g];
                    }
                }
            }

            auto fit_busted_em_model = [&](bool use_sink,
                                           size_t& best_g1, size_t& best_g2, size_t& best_g3,
                                           std::array<Scalar, 3>& best_w, Scalar& best_err_w,
                                           size_t& out_null_g1, size_t& out_null_g2, size_t& out_null_g3,
                                           std::array<Scalar, 3>& out_null_w, Scalar& out_null_err_w,
                                           Scalar& out_null_ll, Scalar& out_alt_ll) {
                auto run_em = [&](size_t g1, size_t g2, size_t g3, bool allow_w3, Scalar max_sink_w,
                                  const std::array<Scalar, 3>* warm_null_w,
                                  std::array<Scalar, 3>& out_w, Scalar& out_w_err) -> Scalar {
                    Scalar best_run_ll = -1e18;
                    std::array<Scalar, 3> best_run_w = {0.75, 0.25, 0.0};
                    Scalar best_run_err = 0.0;
                    const bool has_sink = (use_sink && max_sink_w > 1e-6);
                    std::vector<Scalar> init_eps_list = has_sink
                        ? std::vector<Scalar>{std::min<Scalar>(0.0005, max_sink_w), std::min<Scalar>(0.003, max_sink_w), std::min<Scalar>(0.010, max_sink_w)}
                        : std::vector<Scalar>{0.0};
                    const Scalar* p_g1 = W_plane[g1].data();
                    const Scalar* p_g2 = W_plane[g2].data();
                    const Scalar* p_g3 = W_plane[g3].data();
                    const Scalar* p_sk = W_sink_flat.data();

                    for (Scalar init_eps : init_eps_list) {
                        std::vector<std::array<Scalar, 4>> w_starts;
                        if (allow_w3) {
                            w_starts.push_back({0.72, 0.24 - 0.5 * init_eps, 0.04 - 0.5 * init_eps, init_eps});
                            if (warm_null_w != nullptr) {
                                Scalar w0_n = std::max<Scalar>(0.02, (*warm_null_w)[0] * (1.0 - 0.02 - init_eps));
                                Scalar w1_n = std::max<Scalar>(0.02, (*warm_null_w)[1] * (1.0 - 0.02 - init_eps));
                                Scalar w2_n = std::max<Scalar>(0.005, 1.0 - w0_n - w1_n - init_eps);
                                w_starts.push_back({w0_n, w1_n, w2_n, init_eps});
                            }
                        } else {
                            w_starts.push_back({0.75 - 0.5 * init_eps, 0.25 - 0.5 * init_eps, 0.00, init_eps});
                        }
                        for (auto w : w_starts) {
                            Scalar total_ll = -1e18;
                            for (int iter = 0; iter < 35; ++iter) {
                                std::array<Scalar, 4> accum = {1e-6, 1e-6, allow_w3 ? 1e-6 : 0.0, has_sink ? 1e-9 : 0.0};
                                total_ll = 0.0;
                                const Scalar w0 = w[0], w1 = w[1], w2 = w[2], w3 = w[3];
                                for (size_t ci = 0; ci < C_em; ++ci) {
                                    const Scalar pp = pp_site_em[ci];
                                    const size_t off = ci * B;
                                    Scalar site_ll = 0.0, a0 = 0.0, a1 = 0.0, a2 = 0.0, a3 = 0.0;
                                    for (size_t bi = 0; bi < B; ++bi) {
                                        const size_t idx = off + bi;
                                        const Scalar l0 = w0 * p_g1[idx];
                                        const Scalar l1 = w1 * p_g2[idx];
                                        const Scalar l2 = allow_w3 ? (w2 * p_g3[idx]) : 0.0;
                                        const Scalar l_err = has_sink ? (w3 * p_sk[idx]) : 0.0;
                                        const Scalar s = std::max<Scalar>(1e-30, l0 + l1 + l2 + l_err);
                                        const Scalar inv_s = 1.0 / s;
                                        site_ll += std::log(s);
                                        a0 += l0 * inv_s;
                                        a1 += l1 * inv_s;
                                        if (allow_w3) a2 += l2 * inv_s;
                                        if (has_sink) a3 += l_err * inv_s;
                                    }
                                    total_ll += pp * site_ll;
                                    accum[0] += pp * a0;
                                    accum[1] += pp * a1;
                                    if (allow_w3) accum[2] += pp * a2;
                                    if (has_sink) accum[3] += pp * a3;
                                }
                                Scalar sum_a = accum[0] + accum[1] + accum[2] + accum[3];
                                for (int k = 0; k < 4; ++k) w[k] = accum[k] / sum_a;
                                if (use_sink && w[3] > max_sink_w) {
                                    Scalar excess = w[3] - max_sink_w;
                                    w[3] = max_sink_w;
                                    w[0] += 0.5 * excess;
                                    w[1] += 0.5 * excess;
                                }
                            }
                            // Re-evaluate total_ll at the final projected weights w
                            total_ll = 0.0;
                            const Scalar wf0 = w[0], wf1 = w[1], wf2 = w[2], wf3 = w[3];
                            for (size_t ci = 0; ci < C_em; ++ci) {
                                const Scalar pp = pp_site_em[ci];
                                const size_t off = ci * B;
                                Scalar site_ll = 0.0;
                                for (size_t bi = 0; bi < B; ++bi) {
                                    const size_t idx = off + bi;
                                    const Scalar l0 = wf0 * p_g1[idx];
                                    const Scalar l1 = wf1 * p_g2[idx];
                                    const Scalar l2 = allow_w3 ? (wf2 * p_g3[idx]) : 0.0;
                                    const Scalar l_err = has_sink ? (wf3 * p_sk[idx]) : 0.0;
                                    const Scalar s = std::max<Scalar>(1e-30, l0 + l1 + l2 + l_err);
                                    site_ll += std::log(s);
                                }
                                total_ll += pp * site_ll;
                            }
                            if (total_ll > best_run_ll) {
                                best_run_ll = total_ll;
                                Scalar bio_sum = std::max<Scalar>(1e-12, w[0] + w[1] + w[2]);
                                best_run_w = {w[0] / bio_sum, w[1] / bio_sum, w[2] / bio_sum};
                                best_run_err = has_sink ? w[3] : 0.0;
                            }
                        }
                    }
                    out_w = best_run_w;
                    out_w_err = best_run_err;
                    return best_run_ll;
                };

                struct EMGridRes {
                    size_t g1 = 1, g2 = 8, g3 = 8;
                    Scalar ll = -1e18;
                    std::array<Scalar, 3> w = {0.75, 0.25, 0.0};
                    Scalar w_err = 0.0;
                };

                // Nested 3-class Null (0 <= g1 < g2 <= g3 == 8, omega <= 1, allow_w3 = true)
                std::vector<std::pair<size_t, size_t>> null_pairs;
                for (size_t g1 = 0; g1 < 8; ++g1) {
                    for (size_t g2 = g1 + 1; g2 <= 8; ++g2) {
                        null_pairs.push_back({g1, g2});
                    }
                }
                std::vector<EMGridRes> null_res(null_pairs.size());
#ifdef _OPENMP
                {
                    int n_threads = omp_in_parallel() ? 1 : LikelihoodEngine::optimal_omp_threads(null_pairs.size(), 1);
                    (void)n_threads;
                    #pragma omp parallel for schedule(dynamic, 1) num_threads(n_threads) if(n_threads > 1)
                    for (size_t qi = 0; qi < null_pairs.size(); ++qi) {
                        auto [g1, g2] = null_pairs[qi];
                        null_res[qi].g1 = g1;
                        null_res[qi].g2 = g2;
                        null_res[qi].g3 = 8;
                        null_res[qi].ll = run_em(g1, g2, 8, true, 0.015, nullptr, null_res[qi].w, null_res[qi].w_err);
                    }
                }
#else
                for (size_t qi = 0; qi < null_pairs.size(); ++qi) {
                    auto [g1, g2] = null_pairs[qi];
                    null_res[qi].g1 = g1;
                    null_res[qi].g2 = g2;
                    null_res[qi].g3 = 8;
                    null_res[qi].ll = run_em(g1, g2, 8, true, 0.015, nullptr, null_res[qi].w, null_res[qi].w_err);
                }
#endif

                out_null_ll = -1e18;
                out_null_w = {0.72, 0.24, 0.04};
                out_null_err_w = 0.0;
                best_g1 = 1; best_g2 = 6; best_g3 = 8;
                for (const auto& nr : null_res) {
                    if (nr.ll > out_null_ll) {
                        out_null_ll = nr.ll;
                        best_g1 = nr.g1;
                        best_g2 = nr.g2;
                        best_g3 = nr.g3;
                        out_null_w = nr.w;
                        out_null_err_w = nr.w_err;
                    }
                }
                out_null_g1 = best_g1;
                out_null_g2 = best_g2;
                out_null_g3 = best_g3;

                std::vector<size_t> cand_g1 = {best_g1 > 0 ? best_g1 - 1 : best_g1, best_g1, std::min<size_t>(8, best_g1 + 1)};
                cand_g1.erase(std::unique(cand_g1.begin(), cand_g1.end()), cand_g1.end());
                std::vector<size_t> cand_g2 = {best_g2 > 0 ? best_g2 - 1 : best_g2, best_g2, std::min<size_t>(8, best_g2 + 1)};
                cand_g2.erase(std::unique(cand_g2.begin(), cand_g2.end()), cand_g2.end());
                std::vector<std::array<size_t, 3>> alt_triples;
                for (size_t g1 : cand_g1) {
                    for (size_t g2 : cand_g2) {
                        if (g2 < g1) continue;
                        for (size_t g3 = 8; g3 < G; ++g3) {
                            alt_triples.push_back({g1, g2, g3});
                        }
                    }
                }
                std::vector<EMGridRes> alt_res(alt_triples.size());
#ifdef _OPENMP
                {
                    int n_threads = omp_in_parallel() ? 1 : LikelihoodEngine::optimal_omp_threads(alt_triples.size(), 1);
                    (void)n_threads;
                    #pragma omp parallel for schedule(dynamic, 1) num_threads(n_threads) if(n_threads > 1)
                    for (size_t qi = 0; qi < alt_triples.size(); ++qi) {
                        auto [g1, g2, g3] = alt_triples[qi];
                        alt_res[qi].g1 = g1;
                        alt_res[qi].g2 = g2;
                        alt_res[qi].g3 = g3;
                        alt_res[qi].ll = run_em(g1, g2, g3, true, 0.015, &out_null_w, alt_res[qi].w, alt_res[qi].w_err);
                    }
                }
#else
                for (size_t qi = 0; qi < alt_triples.size(); ++qi) {
                    auto [g1, g2, g3] = alt_triples[qi];
                    alt_res[qi].g1 = g1;
                    alt_res[qi].g2 = g2;
                    alt_res[qi].g3 = g3;
                    alt_res[qi].ll = run_em(g1, g2, g3, true, 0.015, &out_null_w, alt_res[qi].w, alt_res[qi].w_err);
                }
#endif

                for (const auto& ar : alt_res) {
                    if (ar.g3 <= 8 && ar.ll > out_null_ll) {
                        out_null_ll = ar.ll;
                        out_null_g1 = ar.g1;
                        out_null_g2 = ar.g2;
                        out_null_g3 = ar.g3;
                        out_null_w = ar.w;
                        out_null_err_w = ar.w_err;
                    }
                }
                out_alt_ll = out_null_ll;
                best_g1 = out_null_g1;
                best_g2 = out_null_g2;
                best_g3 = out_null_g3;
                best_w = out_null_w;
                best_err_w = out_null_err_w;
                for (const auto& ar : alt_res) {
                    if (ar.ll > out_alt_ll) {
                        out_alt_ll = ar.ll;
                        best_g1 = ar.g1;
                        best_g2 = ar.g2;
                        best_g3 = ar.g3;
                        best_w = ar.w;
                        best_err_w = ar.w_err;
                    }
                }
            };

            // Fit standard 3-class BUSTED (no sink) and rank-1 P_sink BUSTED-E.
            // Gate the error-sink component on the Schwarz BIC improvement in EITHER the Null OR the
            // Alternative model (2 * delta_lnL > ln(B*C)). Crucially, only activate the error sink via
            // the Null improvement (null_sk - null_std) when the standard model's inferred ω₃ <= 2.0 or
            // err_sk >= 0.002 on a multi-hit background where alt_sk - alt_std > 0.5, so that on genuine
            // 1-nt positive selection (PAML_M8 / PAML_M2a, where alt_sk ≈ alt_std because 1-nt selection
            // is already captured by ω₃ > 1 in alt_std), the Null cannot use the error sink to absorb
            // genuine positive selection!
            size_t g1_std = 1, g2_std = 6, g3_std = 8, ng1_std = 1, ng2_std = 6, ng3_std = 8;
            std::array<Scalar, 3> w_std = {0.72, 0.24, 0.04}, nw_std = {0.72, 0.24, 0.04};
            Scalar err_std = 0.0, nerr_std = 0.0, null_std = -1e18, alt_std = -1e18;
            fit_busted_em_model(false, g1_std, g2_std, g3_std, w_std, err_std, ng1_std, ng2_std, ng3_std, nw_std, nerr_std, null_std, alt_std);

            size_t g1_sk = 1, g2_sk = 6, g3_sk = 8, ng1_sk = 1, ng2_sk = 6, ng3_sk = 8;
            std::array<Scalar, 3> w_sk = {0.72, 0.24, 0.04}, nw_sk = {0.72, 0.24, 0.04};
            Scalar err_sk = 0.0, nerr_sk = 0.0, null_sk = -1e18, alt_sk = -1e18;
            fit_busted_em_model(true, g1_sk, g2_sk, g3_sk, w_sk, err_sk, ng1_sk, ng2_sk, ng3_sk, nw_sk, nerr_sk, null_sk, alt_sk);

            Scalar sink_bic_threshold = 0.5 * std::log(static_cast<Scalar>(std::max<size_t>(2, B * C)));
            bool mh_null_jump = (((null_sk - null_std) > 1.0) && ((alt_std - null_std) < (null_sk - null_std) + 2.5))
                             || (((null_sk - null_std) > sink_bic_threshold) && (w_std[2] < 0.0025 || (alt_sk - alt_std) > 0.75 * sink_bic_threshold));
            bool sink_supported = ((((alt_sk - alt_std) > sink_bic_threshold) || mh_null_jump) && (err_sk >= 1e-5 || nerr_sk >= 1e-5))
                               || (total_markov_sink_gamma >= 1.5);

            size_t best_g1 = sink_supported ? g1_sk : g1_std;
            size_t best_g2 = sink_supported ? g2_sk : g2_std;
            size_t best_g3 = sink_supported ? g3_sk : g3_std;
            std::array<Scalar, 3> weights = sink_supported ? w_sk : w_std;
            Scalar best_err_w = sink_supported ? err_sk : 0.0;
            Scalar best_null = sink_supported ? null_sk : null_std;
            Scalar best_alt = sink_supported ? alt_sk : alt_std;

            // Minimal sub-codon boundary check: require at least 0.50 effective codons on ω₃ > 1
            if (best_alt > best_null && (weights[2] * static_cast<Scalar>(C) < 0.50 || weights[2] < 0.0015)) {
                best_g1 = sink_supported ? ng1_sk : ng1_std;
                best_g2 = sink_supported ? ng2_sk : ng2_std;
                best_g3 = sink_supported ? ng3_sk : ng3_std;
                weights = sink_supported ? nw_sk : nw_std;
                best_err_w = sink_supported ? nerr_sk : 0.0;
                best_alt = best_null;
            }

            Scalar base_sum = 0.0;
            for (size_t c : active_em_sites) base_sum += col_conf_w[c] * site_base_ll[c];
            res.gene_wide.omega_classes = {omega_grid[best_g1], omega_grid[best_g2], omega_grid[best_g3]};
            res.gene_wide.omega_weights = weights;
            res.gene_wide.error_sink_omega = 100.0;
            res.gene_wide.error_sink_weight = best_err_w;
            res.gene_wide.null_log_l = base_sum + best_null;
            res.gene_wide.sink_null_log_l_gain = null_sk - null_std;
            res.gene_wide.unconstrained_log_l = base_sum + best_alt;
            res.gene_wide.busted_lrt = std::max<Scalar>(0.0, 2.0 * (best_alt - best_null));
            res.gene_wide.busted_p_value = (res.gene_wide.busted_lrt <= 1e-6)
                ? 1.0 : 0.5 * (0.5 * stats::chi2_p_value(res.gene_wide.busted_lrt, 1.0) +
                               0.5 * stats::chi2_p_value(res.gene_wide.busted_lrt, 2.0));
            res.gene_wide.has_gene_wide_positive_selection =
                (res.gene_wide.busted_p_value <= settings.p_value_threshold);
        }

        // ---------------------------------------------------------------------
        // 3C. Branch-Level aBSREL & Autonomous RELAX K_b Scan + Active-Set Polish
        // ---------------------------------------------------------------------
        struct OmegaInterpBracket {
            size_t lo = 0;
            size_t hi = 0;
            Scalar w_lo = 1.0;
            Scalar w_hi = 0.0;
        };
        auto make_omega_bracket = [&](Scalar omega_val) -> OmegaInterpBracket {
            Scalar w = std::clamp<Scalar>(omega_val, omega_grid.front(), omega_grid.back());
            if (w <= omega_grid[0]) return {0, 0, 1.0, 0.0};
            if (w >= omega_grid[G - 1]) return {G - 1, G - 1, 1.0, 0.0};
            size_t hi = 1;
            while (hi < G && omega_grid[hi] < w) ++hi;
            size_t lo = hi - 1;
            Scalar span = std::max<Scalar>(1e-12, omega_grid[hi] - omega_grid[lo]);
            Scalar frac = (w - omega_grid[lo]) / span;
            return {lo, hi, 1.0 - frac, frac};
        };
        auto eval_bracket_at = [&](size_t c, size_t bi, const OmegaInterpBracket& brk) -> Scalar {
            return brk.w_lo * W_tensor[c][bi][brk.lo] + brk.w_hi * W_tensor[c][bi][brk.hi];
        };

        res.branch_profiles.resize(B);
        for (size_t bi = 0; bi < B; ++bi) {
            int32_t bid = active_branches[bi];
            if (work_tree.nodes[bid].name.empty()) {
                work_tree.nodes[bid].name = "Node_" + std::to_string(bid);
            }
        }
        res.joint_align.optimized_tree = work_tree;
        std::vector<Scalar> absrel_raw_p(B, 1.0);
        std::vector<Scalar> relax_raw_p(B, 1.0);

        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic, 16)
        #endif
        for (size_t bi = 0; bi < B; ++bi) {
            int32_t bid = active_branches[bi];
            const auto& nd = work_tree.nodes[bid];
            auto& bp = res.branch_profiles[bi];
            bp.node_id = bid;
            bp.branch_name = nd.name;
            bp.model_tag = nd.model_tag;
            bp.is_leaf = nd.is_leaf;
            bp.branch_length_subs = nd.branch_length;
            bp.episodic_site_count = branch_epi_counts[bi];

            if (dfel_analyzer && bid < static_cast<int32_t>(dfel_analyzer->branch_regime_ids.size())) {
                int rid = dfel_analyzer->branch_regime_ids[bid];
                bp.compositional_regime = (rid == 0) ? "AT-Drift" : (rid == 2 ? "GC-Drift" : "Neutral");
                if (bid < static_cast<int32_t>(dfel_analyzer->branch_regime_weights.size()) &&
                    dfel_analyzer->branch_regime_weights[bid].size() == 3) {
                    bp.directional_weights = {
                        dfel_analyzer->branch_regime_weights[bid][0],
                        dfel_analyzer->branch_regime_weights[bid][1],
                        dfel_analyzer->branch_regime_weights[bid][2]
                    };
                }
            }

            if (nd.is_leaf) {
                size_t tid = (bid < static_cast<int32_t>(leaf_to_taxon.size())) ? leaf_to_taxon[bid] : INVALID_INDEX;
                if (tid < res.composition_test.taxa.size()) {
                    bp.gc_cp3 = res.composition_test.taxa[tid].gc_cp3;
                }
            }

            const Scalar br_err_w = res.gene_wide.error_sink_weight;
            Scalar null_br_ll = -1e18;
            size_t best_gb1 = 1;
            size_t best_gb2 = 8;
            Scalar best_wb2 = 0.0;
            for (size_t g1 = 0; g1 <= 4; ++g1) {
                for (size_t g2 = 5; g2 <= 8; ++g2) {
                    for (Scalar w2 : {0.0, 0.02, 0.05, 0.10, 0.20, 0.35, 0.50, 0.75, 1.0}) {
                        Scalar ll = 0.0;
                        for (size_t c = 0; c < C; ++c) {
                            Scalar bio_null = (1.0 - w2) * W_tensor[c][bi][g1] + w2 * W_tensor[c][bi][g2];
                            Scalar m = (1.0 - br_err_w) * bio_null + br_err_w * W_sink[c][bi];
                            ll += res.site_atlas[c].column_homology_posterior * std::log(std::max<Scalar>(1e-30, m));
                        }
                        if (ll > null_br_ll) {
                            null_br_ll = ll;
                            best_gb1 = g1;
                            best_gb2 = g2;
                            best_wb2 = w2;
                        }
                    }
                }
            }
            Scalar alt_br_ll = null_br_ll;
            size_t best_gb_plus = 8;
            Scalar best_wb_plus = 0.0;
            Scalar best_wb2_alt = best_wb2;
            const std::array<Scalar, 5> w2_alt_cands = {
                0.0, 0.25 * best_wb2, 0.50 * best_wb2, 0.75 * best_wb2, best_wb2
            };
            for (size_t gp = 9; gp < G; ++gp) {
                for (Scalar wp : {0.02, 0.05, 0.10, 0.20, 0.35, 0.50}) {
                    for (Scalar w2_cand : w2_alt_cands) {
                        Scalar w2_a = std::min<Scalar>(w2_cand, std::max<Scalar>(0.0, 1.0 - wp));
                        Scalar w1_a = std::max<Scalar>(0.0, 1.0 - w2_a - wp);
                        Scalar ll = 0.0;
                        for (size_t c = 0; c < C; ++c) {
                            Scalar bio_alt = w1_a * W_tensor[c][bi][best_gb1]
                                           + w2_a * W_tensor[c][bi][best_gb2]
                                           + wp   * W_tensor[c][bi][gp];
                            Scalar m = (1.0 - br_err_w) * bio_alt + br_err_w * W_sink[c][bi];
                            ll += res.site_atlas[c].column_homology_posterior * std::log(std::max<Scalar>(1e-30, m));
                        }
                        if (ll > alt_br_ll) {
                            alt_br_ll = ll;
                            best_gb_plus = gp;
                            best_wb_plus = wp;
                            best_wb2_alt = w2_a;
                        }
                    }
                }
            }

            Scalar w1_alt_opt = std::max<Scalar>(0.0, 1.0 - best_wb2_alt - best_wb_plus);
            Scalar bg_denom = std::max<Scalar>(1e-12, w1_alt_opt + best_wb2_alt);
            Scalar w_bg_opt = (w1_alt_opt * omega_grid[best_gb1] + best_wb2_alt * omega_grid[best_gb2]) / bg_denom;
            Scalar w_pl_opt = omega_grid[best_gb_plus];
            Scalar wb_opt = best_wb_plus;

            Scalar scr_lrt = std::max<Scalar>(0.0, 2.0 * (alt_br_ll - null_br_ll));
            Scalar scr_p = (scr_lrt <= 1e-6) ? 1.0
                : stats::mixture_chi2_p_value(scr_lrt, 0.20, 0.30);

            if (scr_p < settings.active_set_screen_p) {
                Scalar lo_p = std::max<Scalar>(1.0, 0.6 * w_pl_opt);
                Scalar hi_p = std::min<Scalar>(25.0, 1.6 * w_pl_opt + 1.0);
                for (int it = 0; it < 12; ++it) {
                    Scalar m1 = lo_p + 0.381966 * (hi_p - lo_p);
                    Scalar m2 = lo_p + 0.618034 * (hi_p - lo_p);
                    const auto brk1 = make_omega_bracket(m1);
                    const auto brk2 = make_omega_bracket(m2);
                    Scalar l1 = 0.0, l2 = 0.0;
                    for (size_t c = 0; c < C; ++c) {
                        Scalar pp = res.site_atlas[c].column_homology_posterior;
                        Scalar b0 = w1_alt_opt * W_tensor[c][bi][best_gb1] + best_wb2_alt * W_tensor[c][bi][best_gb2];
                        Scalar a1 = b0 + wb_opt * eval_bracket_at(c, bi, brk1);
                        Scalar a2 = b0 + wb_opt * eval_bracket_at(c, bi, brk2);
                        l1 += pp * std::log(std::max<Scalar>(1e-30, (1.0 - br_err_w) * a1 + br_err_w * W_sink[c][bi]));
                        l2 += pp * std::log(std::max<Scalar>(1e-30, (1.0 - br_err_w) * a2 + br_err_w * W_sink[c][bi]));
                    }
                    if (l1 > l2) { hi_p = m2; if (l1 > alt_br_ll) { alt_br_ll = l1; w_pl_opt = m1; } }
                    else { lo_p = m1; if (l2 > alt_br_ll) { alt_br_ll = l2; w_pl_opt = m2; } }
                }
            }

            bp.omega_bg = w_bg_opt;
            bp.omega_plus = w_pl_opt;
            bp.weight_plus = wb_opt;
            bp.absrel_lrt = std::max<Scalar>(0.0, 2.0 * (alt_br_ll - null_br_ll));
            {
                Scalar syn_codon_rate = 0.0;
                Scalar nonsyn_codon_rate = 0.0;
                if (num_k_regimes == 3) {
                    for (size_t k_reg = 0; k_reg < 3; ++k_reg) {
                        syn_codon_rate += bp.directional_weights[k_reg] * m_syn_reg[k_reg].scale_factor;
                        nonsyn_codon_rate += bp.directional_weights[k_reg] * m_non_reg[k_reg].scale_factor;
                    }
                } else {
                    syn_codon_rate = m_syn_reg[0].scale_factor;
                    nonsyn_codon_rate = m_non_reg[0].scale_factor;
                }
                const Scalar null_branch_omega =
                    (1.0 - best_wb2) * omega_grid[best_gb1] + best_wb2 * omega_grid[best_gb2];
                const Scalar alt_branch_omega =
                    (1.0 - bp.weight_plus) * bp.omega_bg + bp.weight_plus * bp.omega_plus;
                const size_t n_aicc = std::max<size_t>(4, N * C);
                const Scalar aicc_penalty = 4.0 + 12.0 / static_cast<Scalar>(n_aicc - 3);
                const Scalar eff_branch_omega = (bp.absrel_lrt > aicc_penalty) ? alt_branch_omega : null_branch_omega;
                const Scalar syn_flux = std::max<Scalar>(0.0, syn_codon_rate);
                const Scalar nonsyn_flux = std::max<Scalar>(0.0, eff_branch_omega * nonsyn_codon_rate);
                const Scalar total_flux = syn_flux + nonsyn_flux;
                const Scalar total_bl = std::max<Scalar>(0.0, bp.branch_length_subs);
                if (total_flux > 1e-15) {
                    bp.synonymous_subs_per_site = total_bl * (syn_flux / total_flux);
                    bp.nonsynonymous_subs_per_site = total_bl * (nonsyn_flux / total_flux);
                } else {
                    bp.synonymous_subs_per_site = 0.0;
                    bp.nonsynonymous_subs_per_site = 0.0;
                }
            }
            bp.absrel_p_value = (bp.absrel_lrt <= 1e-6)
                ? 1.0 : stats::mixture_chi2_p_value(bp.absrel_lrt, 0.20, 0.30);
            absrel_raw_p[bi] = bp.absrel_p_value;

            // 2. Autonomous RELAX K_b scan with continuous golden-section polish
            auto eval_relax_k = [&](Scalar K_val) -> Scalar {
                Scalar ll = 0.0;
                OmegaInterpBracket brk[3];
                for (int cl = 0; cl < 3; ++cl) {
                    Scalar w_base = std::max<Scalar>(0.01, res.gene_wide.omega_classes[cl]);
                    brk[cl] = make_omega_bracket(std::pow(w_base, K_val));
                }
                for (size_t c = 0; c < C; ++c) {
                    Scalar m = res.gene_wide.omega_weights[0] * eval_bracket_at(c, bi, brk[0])
                             + res.gene_wide.omega_weights[1] * eval_bracket_at(c, bi, brk[1])
                             + res.gene_wide.omega_weights[2] * eval_bracket_at(c, bi, brk[2]);
                    ll += res.site_atlas[c].column_homology_posterior * std::log(std::max<Scalar>(1e-30, m));
                }
                return ll;
            };
            Scalar ll_k1 = eval_relax_k(1.0);
            Scalar best_k_ll = ll_k1;
            Scalar best_k = 1.0;
            for (Scalar cand_k : {0.10, 0.25, 0.45, 0.65, 0.85, 1.00, 1.25, 1.60, 2.20, 3.20, 5.00}) {
                Scalar ll = eval_relax_k(cand_k);
                if (ll > best_k_ll) {
                    best_k_ll = ll;
                    best_k = cand_k;
                }
            }
            if (2.0 * (best_k_ll - ll_k1) > 1.3) {
                Scalar lo_k = std::max<Scalar>(0.05, 0.6 * best_k);
                Scalar hi_k = std::min<Scalar>(8.0, 1.5 * best_k + 0.2);
                for (int it = 0; it < 10; ++it) {
                    Scalar m1 = lo_k + 0.381966 * (hi_k - lo_k);
                    Scalar m2 = lo_k + 0.618034 * (hi_k - lo_k);
                    Scalar l1 = eval_relax_k(m1), l2 = eval_relax_k(m2);
                    if (l1 > l2) { hi_k = m2; if (l1 > best_k_ll) { best_k_ll = l1; best_k = m1; } }
                    else { lo_k = m1; if (l2 > best_k_ll) { best_k_ll = l2; best_k = m2; } }
                }
            }
            bp.relax_k = best_k;
            bp.relax_lrt = std::max<Scalar>(0.0, 2.0 * (best_k_ll - ll_k1));
            bp.relax_p_value = stats::chi2_p_value(bp.relax_lrt, 1.0);
            relax_raw_p[bi] = bp.relax_p_value;
            if (bp.relax_p_value <= 0.05) {
                bp.relax_call = (bp.relax_k > 1.0) ? "Intensified" : "Relaxed";
            } else {
                bp.relax_call = "Baseline";
            }
        }

        // Holm-Bonferroni & BH FDR across branches
        auto absrel_q = compute_bh_q_values(absrel_raw_p);
        auto relax_q = compute_bh_q_values(relax_raw_p);
        for (size_t bi = 0; bi < B; ++bi) {
            res.branch_profiles[bi].absrel_bh_q = absrel_q[bi];
            res.branch_profiles[bi].relax_bh_q = relax_q[bi];
        }

        std::vector<size_t> br_order(B);
        std::iota(br_order.begin(), br_order.end(), 0);
        std::sort(br_order.begin(), br_order.end(), [&](size_t a, size_t b) {
            return res.branch_profiles[a].absrel_p_value < res.branch_profiles[b].absrel_p_value;
        });
        Scalar max_holm = 0.0;
        for (size_t rank = 0; rank < B; ++rank) {
            size_t bi = br_order[rank];
            Scalar adj = std::min<Scalar>(1.0, res.branch_profiles[bi].absrel_p_value * static_cast<Scalar>(B - rank));
            max_holm = std::max(max_holm, adj);
            res.branch_profiles[bi].absrel_holm_p = max_holm;
        }

        // ---------------------------------------------------------------------
        // 3D. Tier 2 (Triggered-Only): BIC-Gated Dual-Level or Multi-Group Macro-Regime Partition
        //   Supports:
        //     - Multi-group named partitions via `--labels <csv|tsv>` or multi-tag Newick / `-b Tag1,Tag2,...`
        //     - Single focal tag/tip-list partitions via `-b` / `{Foreground}` tags
        //     - Autonomous BIC-gated internal clade discovery (ΔBIC >= 10.0) when unlabeled
        // ---------------------------------------------------------------------
        {
            auto to_low = [](std::string s) {
                size_t a = s.find_first_not_of(" \t\r\n");
                if (a == std::string::npos) return std::string{};
                size_t b = s.find_last_not_of(" \t\r\n");
                s = s.substr(a, b - a + 1);
                if (s.size() >= 2 && s.front() == '{' && s.back() == '}') s = s.substr(1, s.size() - 2);
                for (char& ch : s) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
                return s;
            };
            auto trim_tag = [](std::string s) {
                size_t a = s.find_first_not_of(" \t\r\n");
                if (a == std::string::npos) return std::string{};
                size_t b = s.find_last_not_of(" \t\r\n");
                s = s.substr(a, b - a + 1);
                if (s.size() >= 2 && s.front() == '{' && s.back() == '}') s = s.substr(1, s.size() - 2);
                return s;
            };
            auto is_fg_syn = [](const std::string& sl) {
                return sl == "fg" || sl == "test" || sl == "foreground" || sl == "t";
            };
            auto is_ref_syn = [](const std::string& sl) {
                return sl == "r" || sl == "ref" || sl == "reference" || sl == "background" || sl == "bg";
            };
            std::vector<size_t> site_non_gap_taxa(C, 0);
            for (size_t c = 0; c < C; ++c) {
                size_t ng = 0;
                for (size_t t = 0; t < N; ++t) {
                    int8_t cod = aln.sequences[t].codons[c];
                    if (cod >= 0 && cod < S) ng++;
                }
                site_non_gap_taxa[c] = ng;
            }

            // Collect present distinct non-empty model_tag groups across active_branches (preserving CSV order first)
            std::vector<std::string> present_group_names;
            std::unordered_map<std::string, size_t> group_low_to_idx;
            std::vector<int> active_tag_idx(B, -1);

            auto register_tag_if_present = [&](const std::string& cand_name) -> void {
                std::string cl = to_low(cand_name);
                if (cl.empty() || group_low_to_idx.count(cl) > 0) return;
                bool exists = false;
                for (size_t bi = 0; bi < B; ++bi) {
                    if (to_low(work_tree.nodes[active_branches[bi]].model_tag) == cl) {
                        exists = true;
                        break;
                    }
                }
                if (exists) {
                    size_t idx = present_group_names.size();
                    group_low_to_idx[cl] = idx;
                    present_group_names.push_back(trim_tag(cand_name));
                }
            };
            for (const auto& cname : csv_group_order) {
                register_tag_if_present(cname);
            }
            for (size_t bi = 0; bi < B; ++bi) {
                std::string mt = trim_tag(work_tree.nodes[active_branches[bi]].model_tag);
                if (!mt.empty()) register_tag_if_present(mt);
            }
            for (size_t bi = 0; bi < B; ++bi) {
                std::string mt_low = to_low(work_tree.nodes[active_branches[bi]].model_tag);
                auto it = group_low_to_idx.find(mt_low);
                if (it != group_low_to_idx.end()) active_tag_idx[bi] = static_cast<int>(it->second);
            }

            std::vector<std::string> fg_tokens;
            if (!resolved_fg_spec.empty()) {
                std::stringstream ss(resolved_fg_spec);
                std::string item;
                while (std::getline(ss, item, ',')) {
                    std::string clean = trim_tag(item);
                    if (!clean.empty()) fg_tokens.push_back(clean);
                }
            }

            bool use_multi_group = false;
            std::vector<std::string> mg_names;
            if (fg_tokens.size() >= 2) {
                std::unordered_set<std::string> seen_low;
                for (const auto& tok : fg_tokens) {
                    std::string tl = to_low(tok);
                    auto it = group_low_to_idx.find(tl);
                    if (it != group_low_to_idx.end() && seen_low.insert(tl).second) {
                        mg_names.push_back(present_group_names[it->second]);
                    }
                }
                if (mg_names.size() >= 2) {
                    use_multi_group = true;
                } else {
                    mg_names.clear();
                }
            } else if (resolved_fg_spec.empty() && present_group_names.size() >= 2) {
                use_multi_group = true;
                mg_names = present_group_names;
            }

            if (use_multi_group) {
                // Place any reference-named group last so it serves as baseline index ref_r = K - 1
                size_t K = mg_names.size();
                size_t found_ref_pos = K;
                for (size_t r = 0; r < K; ++r) {
                    if (is_ref_syn(to_low(mg_names[r]))) {
                        found_ref_pos = r;
                        break;
                    }
                }
                if (found_ref_pos < K && found_ref_pos + 1 != K) {
                    std::string ref_nm = std::move(mg_names[found_ref_pos]);
                    mg_names.erase(mg_names.begin() + static_cast<std::ptrdiff_t>(found_ref_pos));
                    mg_names.push_back(std::move(ref_nm));
                }
                const size_t ref_r = K - 1;

                std::unordered_map<std::string, int> mg_low_to_id;
                for (size_t r = 0; r < K; ++r) {
                    mg_low_to_id[to_low(mg_names[r])] = static_cast<int>(r);
                }
                std::vector<int> branch_group(B, -1);
                std::vector<size_t> grp_counts(K, 0);
                for (size_t bi = 0; bi < B; ++bi) {
                    std::string mt_low = to_low(work_tree.nodes[active_branches[bi]].model_tag);
                    auto it = mg_low_to_id.find(mt_low);
                    if (it != mg_low_to_id.end()) {
                        branch_group[bi] = it->second;
                        grp_counts[static_cast<size_t>(it->second)]++;
                    }
                }

                std::vector<std::vector<size_t>> grp_members(K);
                for (size_t bi = 0; bi < B; ++bi) {
                    int gid = branch_group[bi];
                    if (gid >= 0 && static_cast<size_t>(gid) < K) {
                        grp_members[static_cast<size_t>(gid)].push_back(bi);
                    }
                }

                std::vector<Scalar> site_ll_buf(C, 0.0);
                auto eval_group_relax = [&](size_t r, Scalar K_val) -> Scalar {
                    const auto& members = grp_members[r];
                    if (members.empty()) return 0.0;
                    OmegaInterpBracket brk[3];
                    for (int cl = 0; cl < 3; ++cl) {
                        const Scalar wc = res.gene_wide.omega_classes[cl];
                        const Scalar wk = (wc <= 0.0) ? 0.0 : std::pow(wc, K_val);
                        brk[cl] = make_omega_bracket(wk);
                    }
                    auto eval_relax_col = [&](size_t c) {
                        Scalar pp = col_conf_w[c];
                        Scalar c_ll = 0.0;
                        for (size_t bi : members) {
                            Scalar m = res.gene_wide.omega_weights[0] * eval_bracket_at(c, bi, brk[0])
                                     + res.gene_wide.omega_weights[1] * eval_bracket_at(c, bi, brk[1])
                                     + res.gene_wide.omega_weights[2] * eval_bracket_at(c, bi, brk[2]);
                            c_ll += std::log(std::max<Scalar>(1e-30, m));
                        }
                        site_ll_buf[c] = pp * c_ll;
                    };
#ifdef _OPENMP
                    int n_threads = omp_in_parallel() ? 1 : LikelihoodEngine::optimal_omp_threads(C, 64);
                    (void)n_threads;
                    #pragma omp parallel for schedule(static) num_threads(n_threads) if(n_threads > 1)
                    for (size_t c = 0; c < C; ++c) {
                        eval_relax_col(c);
                    }
#else
                    for (size_t c = 0; c < C; ++c) {
                        eval_relax_col(c);
                    }
#endif
                    Scalar ll = 0.0;
                    for (size_t c = 0; c < C; ++c) ll += site_ll_buf[c];
                    return ll;
                };

                res.clade_macro_regime.triggered = true;
                res.clade_macro_regime.partition_source =
                    !settings.label_map_file.empty() ? "User --labels Group Map" : "User Multi-Group {Tags}";
                res.clade_macro_regime.regime_groups.resize(K);

                // Shared H0: K == 1.0 across all tested & reference groups; anchor reference group at K_ref == 1.0
                Scalar joint_relax_null_ll = 0.0;
                Scalar joint_relax_alt_ll = 0.0;
                size_t total_test_br = 0;
                size_t best_nonref_r = 0;
                Scalar best_nonref_lrt = -1.0;
                Scalar best_nonref_dev = -1.0;
                std::string joined_test_labels;

                for (size_t r = 0; r < K; ++r) {
                    Scalar ll1 = eval_group_relax(r, 1.0);
                    joint_relax_null_ll += ll1;
                    if (r == ref_r) {
                        joint_relax_alt_ll += ll1;
                        res.clade_macro_regime.regime_groups[r] = {
                            mg_names[r], grp_counts[r], 1.0, 0.0, 1.0, "Baseline"
                        };
                        continue;
                    }
                    Scalar best_ll = ll1;
                    Scalar best_k = 1.0;
                    for (Scalar ck : {0.15, 0.30, 0.50, 0.70, 0.85, 1.00, 1.20, 1.50, 2.00, 3.00, 4.50}) {
                        Scalar ll = eval_group_relax(r, ck);
                        if (ll > best_ll) {
                            best_ll = ll;
                            best_k = ck;
                        }
                    }
                    joint_relax_alt_ll += best_ll;
                    Scalar lrt_r = std::max<Scalar>(0.0, 2.0 * (best_ll - ll1));
                    Scalar p_r = stats::chi2_p_value(lrt_r, 1.0);
                    std::string call_r = (p_r <= 0.05) ? ((best_k > 1.0) ? "Intensified" : "Relaxed") : "Baseline";

                    res.clade_macro_regime.regime_groups[r] = {
                        mg_names[r], grp_counts[r], best_k, lrt_r, p_r, call_r
                    };

                    if (!joined_test_labels.empty()) joined_test_labels += ",";
                    joined_test_labels += mg_names[r];
                    total_test_br += grp_counts[r];
                    Scalar dev_r = std::abs(std::log(std::max<Scalar>(0.01, best_k)));
                    if (lrt_r > best_nonref_lrt || (lrt_r == best_nonref_lrt && dev_r > best_nonref_dev)) {
                        best_nonref_lrt = lrt_r;
                        best_nonref_dev = dev_r;
                        best_nonref_r = r;
                    }
                }
                Scalar joint_relax_lrt = std::max<Scalar>(0.0, 2.0 * (joint_relax_alt_ll - joint_relax_null_ll));

                Scalar df_relax = static_cast<Scalar>(K - 1);
                Scalar bic_pen = df_relax * std::log(static_cast<Scalar>(std::max<size_t>(2, B * C)));
                res.clade_macro_regime.test_regime_label = joined_test_labels;
                res.clade_macro_regime.reference_regime_label = mg_names[ref_r];
                res.clade_macro_regime.num_test_branches = total_test_br;
                res.clade_macro_regime.num_reference_branches = grp_counts[ref_r];
                res.clade_macro_regime.clade_relax_k = res.clade_macro_regime.regime_groups[best_nonref_r].relax_k;
                res.clade_macro_regime.clade_relax_lrt = joint_relax_lrt;
                res.clade_macro_regime.clade_relax_delta_bic = joint_relax_lrt - bic_pen;
                res.clade_macro_regime.clade_relax_p_value = stats::chi2_p_value(joint_relax_lrt, df_relax);
                if (res.clade_macro_regime.clade_relax_p_value <= 0.05) {
                    res.clade_macro_regime.clade_relax_call =
                        (res.clade_macro_regime.clade_relax_k > 1.0) ? "Intensified" : "Relaxed";
                } else {
                    res.clade_macro_regime.clade_relax_call = "Baseline";
                }

                for (size_t bi = 0; bi < B; ++bi) {
                    int gid = branch_group[bi];
                    res.branch_profiles[bi].macro_regime =
                        (gid >= 0 && static_cast<size_t>(gid) < K) ? mg_names[static_cast<size_t>(gid)] : "Unlabeled";
                }

                size_t diff_sites_acc = 0;
                #ifdef _OPENMP
                #pragma omp parallel reduction(+:diff_sites_acc)
                #endif
                {
                    std::vector<std::vector<Scalar>> grp_ll(K, std::vector<Scalar>(G, 0.0));
                    std::vector<Scalar> best_grp_ll(K, -1e18);
                    std::vector<size_t> best_g(K, 6);

                    #ifdef _OPENMP
                    #pragma omp for schedule(static)
                    #endif
                    for (size_t c = 0; c < C; ++c) {
                        auto& entry = res.site_atlas[c];
                        if (site_non_gap_taxa[c] < 3) {
                            entry.beta_reference = 0.0;
                            entry.beta_test = 0.0;
                            entry.contrast_fel_lrt = 0.0;
                            entry.contrast_fel_p_value = 1.0;
                            entry.regime_betas.clear();
                            entry.top_contrast.clear();
                            continue;
                        }
                        for (size_t r = 0; r < K; ++r) {
                            std::fill(grp_ll[r].begin(), grp_ll[r].end(), 0.0);
                            best_grp_ll[r] = -1e18;
                            best_g[r] = 6;
                            for (size_t bi : grp_members[r]) {
                                const auto& w_arr = W_tensor[c][bi];
                                for (size_t g = 0; g < G; ++g) {
                                    grp_ll[r][g] += std::log(w_arr[g]);
                                }
                            }
                        }
                        Scalar best_shared_ll = -1e18;
                        for (size_t g = 0; g < G; ++g) {
                            Scalar shared = 0.0;
                            for (size_t r = 0; r < K; ++r) {
                                shared += grp_ll[r][g];
                                if (grp_ll[r][g] > best_grp_ll[r]) {
                                    best_grp_ll[r] = grp_ll[r][g];
                                    best_g[r] = g;
                                }
                            }
                            if (shared > best_shared_ll) best_shared_ll = shared;
                        }
                        Scalar sum_best_ll = 0.0;
                        for (size_t r = 0; r < K; ++r) sum_best_ll += best_grp_ll[r];

                        Scalar eff_alpha = site_alpha[c];
                        entry.regime_betas.clear();
                        for (size_t r = 0; r < K; ++r) {
                            entry.regime_betas[mg_names[r]] = omega_grid[best_g[r]] * eff_alpha;
                        }
                        entry.beta_reference = entry.regime_betas[mg_names[ref_r]];
                        Scalar w_ref = std::max<Scalar>(1e-4, omega_grid[best_g[ref_r]]);
                        Scalar max_dev = -1.0;
                        Scalar chosen_beta_test = entry.beta_reference;
                        for (size_t r = 0; r < K; ++r) {
                            if (r == ref_r) continue;
                            Scalar dev = std::abs(std::log(std::max<Scalar>(1e-4, omega_grid[best_g[r]]) / w_ref));
                            if (dev > max_dev) {
                                max_dev = dev;
                                chosen_beta_test = entry.regime_betas[mg_names[r]];
                            }
                        }
                        entry.beta_test = chosen_beta_test;

                        entry.contrast_fel_lrt = std::max<Scalar>(0.0, 2.0 * (sum_best_ll - best_shared_ll))
                                               * entry.column_homology_posterior;
                        entry.contrast_fel_p_value = stats::chi2_p_value(entry.contrast_fel_lrt, df_relax);
                        if (!entry.rigid_alignment_artifact_eliminated &&
                            std::isfinite(entry.contrast_fel_p_value) &&
                            entry.contrast_fel_p_value <= 0.05) {
                            diff_sites_acc++;
                            Scalar max_pair_lrt = -1.0;
                            size_t p_a = 0, p_b = 1;
                            for (size_t a = 0; a < K; ++a) {
                                for (size_t b = a + 1; b < K; ++b) {
                                    Scalar joint_ab = -1e18;
                                    for (size_t g = 0; g < G; ++g) {
                                        joint_ab = std::max(joint_ab, grp_ll[a][g] + grp_ll[b][g]);
                                    }
                                    Scalar lrt_ab = std::max<Scalar>(0.0, 2.0 * ((best_grp_ll[a] + best_grp_ll[b]) - joint_ab));
                                    if (lrt_ab > max_pair_lrt) {
                                        max_pair_lrt = lrt_ab;
                                        p_a = a;
                                        p_b = b;
                                    }
                                }
                            }
                            Scalar ba = entry.regime_betas[mg_names[p_a]];
                            Scalar bb = entry.regime_betas[mg_names[p_b]];
                            if (ba > bb + 1e-9) entry.top_contrast = mg_names[p_a] + " > " + mg_names[p_b];
                            else if (bb > ba + 1e-9) entry.top_contrast = mg_names[p_a] + " < " + mg_names[p_b];
                            else entry.top_contrast = mg_names[p_a] + " != " + mg_names[p_b];
                        }
                    }
                }
                res.clade_macro_regime.contrast_fel_differing_sites += diff_sites_acc;
            } else {
                std::vector<bool> is_test_branch(B, false);
                bool found_user_tags = false;
                std::string cand_regime_label = "None (Homogeneous Tree-Wide Regime)";

                if (!resolved_fg_spec.empty()) {
                    std::vector<std::string> fg_tokens_low;
                    for (const auto& tok : fg_tokens) {
                        std::string tl = to_low(tok);
                        if (!tl.empty()) fg_tokens_low.push_back(std::move(tl));
                    }
                    std::string matched_tag_display;
                    bool uniform_tag = true;
                    for (size_t bi = 0; bi < B; ++bi) {
                        int32_t bid = active_branches[bi];
                        const std::string& nm = res.branch_profiles[bi].branch_name;
                        const std::string nm_low = to_low(nm);
                        const std::string& mt = work_tree.nodes[bid].model_tag;
                        const std::string mt_low = to_low(mt);
                        bool hit = false;
                        for (const auto& tok_low : fg_tokens_low) {
                            if ((!mt_low.empty() && (mt_low == tok_low || (is_fg_syn(tok_low) && is_fg_syn(mt_low)))) ||
                                (nm_low == tok_low)) {
                                hit = true;
                                break;
                            }
                        }
                        if (hit) {
                            is_test_branch[bi] = true;
                            found_user_tags = true;
                            std::string clean_mt = trim_tag(mt);
                            if (clean_mt.empty()) {
                                uniform_tag = false;
                            } else if (matched_tag_display.empty()) {
                                matched_tag_display = clean_mt;
                            } else if (to_low(matched_tag_display) != to_low(clean_mt)) {
                                uniform_tag = false;
                            }
                        }
                    }
                    if (found_user_tags) {
                        res.clade_macro_regime.partition_source = "User {Foreground} Tags";
                        cand_regime_label = (uniform_tag && !matched_tag_display.empty() && !is_fg_syn(to_low(matched_tag_display)))
                            ? matched_tag_display : "Labeled Foreground";
                    }
                } else if (present_group_names.size() == 1 &&
                           (!settings.label_map_file.empty() ||
                            is_fg_syn(to_low(present_group_names[0])) ||
                            !is_ref_syn(to_low(present_group_names[0])))) {
                    for (size_t bi = 0; bi < B; ++bi) {
                        if (active_tag_idx[bi] == 0) {
                            is_test_branch[bi] = true;
                            found_user_tags = true;
                        }
                    }
                    if (found_user_tags) {
                        res.clade_macro_regime.partition_source =
                            !settings.label_map_file.empty() ? "User --labels Group Map" : "User {Foreground} Tags";
                        cand_regime_label = is_fg_syn(to_low(present_group_names[0]))
                            ? "Labeled Foreground" : present_group_names[0];
                    }
                }

                size_t n_clades_scanned = 0;
                if (!found_user_tags) {
                    if (!settings.foreground_tag.empty() || !settings.label_map_file.empty()) {
                        throw std::runtime_error(
                            "Explicit branch partition (" +
                            (!settings.foreground_tag.empty()
                                ? ("--branches \"" + settings.foreground_tag + "\"")
                                : ("--labels \"" + settings.label_map_file + "\"")) +
                            ") matched 0 branches on the tree. Refusing silent fallback to autonomous clade scan.");
                    }
                    res.clade_macro_regime.partition_source = "Autonomous BIC-Gated Clade Scan";
                    int32_t best_clade_root = -1;
                    Scalar best_z = -1.0;
                    std::vector<bool> best_mask(B, false);

                    // O(B) bottom-up post-order subtree accumulation across active_branches
                    const size_t n_nodes_cl = work_tree.num_nodes();
                    std::vector<int32_t> nid_to_bi(n_nodes_cl, -1);
                    Scalar total_lk = 0.0;
                    for (size_t bi = 0; bi < B; ++bi) {
                        int32_t bid = active_branches[bi];
                        if (bid >= 0 && static_cast<size_t>(bid) < n_nodes_cl) {
                            nid_to_bi[static_cast<size_t>(bid)] = static_cast<int32_t>(bi);
                        }
                        total_lk += std::log(std::max<Scalar>(0.05, res.branch_profiles[bi].relax_k));
                    }
                    std::vector<size_t> sub_n(n_nodes_cl, 0);
                    std::vector<Scalar> sub_lk(n_nodes_cl, 0.0);
                    for (int32_t nid : work_tree.post_order) {
                        size_t n_here = 0;
                        Scalar lk_here = 0.0;
                        if (nid_to_bi[static_cast<size_t>(nid)] >= 0) {
                            n_here = 1;
                            lk_here = std::log(std::max<Scalar>(
                                0.05, res.branch_profiles[static_cast<size_t>(nid_to_bi[static_cast<size_t>(nid)])].relax_k));
                        }
                        for (int32_t ch : work_tree.nodes[nid].children) {
                            n_here += sub_n[static_cast<size_t>(ch)];
                            lk_here += sub_lk[static_cast<size_t>(ch)];
                        }
                        sub_n[static_cast<size_t>(nid)] = n_here;
                        sub_lk[static_cast<size_t>(nid)] = lk_here;

                        const auto& nd = work_tree.nodes[nid];
                        if (nd.id == work_tree.root_id || nd.is_leaf) continue;
                        if (n_here >= 2 && n_here + 2 <= B) {
                            n_clades_scanned++;
                            size_t n2 = B - n_here;
                            Scalar s2 = total_lk - lk_here;
                            Scalar z = std::abs(lk_here / static_cast<Scalar>(n_here) - s2 / static_cast<Scalar>(n2)) *
                                       std::sqrt(static_cast<Scalar>(n_here * n2) / static_cast<Scalar>(B));
                            if (z > best_z) {
                                best_z = z;
                                best_clade_root = nd.id;
                            }
                        }
                    }
                    if (best_clade_root >= 0) {
                        std::vector<int32_t> stk = {best_clade_root};
                        while (!stk.empty()) {
                            int32_t cur = stk.back();
                            stk.pop_back();
                            int32_t bi = nid_to_bi[static_cast<size_t>(cur)];
                            if (bi >= 0) best_mask[static_cast<size_t>(bi)] = true;
                            for (int32_t ch : work_tree.nodes[cur].children) stk.push_back(ch);
                        }
                        is_test_branch = std::move(best_mask);
                        cand_regime_label = work_tree.nodes[best_clade_root].name.empty()
                            ? ("Clade_Node_" + std::to_string(best_clade_root)) : work_tree.nodes[best_clade_root].name;
                    }
                }

                size_t n_test = 0, n_ref = 0;
                for (size_t bi = 0; bi < B; ++bi) {
                    if (is_test_branch[bi]) n_test++;
                    else n_ref++;
                }
                if (found_user_tags && n_test == B) {
                    throw std::runtime_error(
                        "Explicit branch partition selected all " + std::to_string(B) +
                        " branches (0 reference branches remaining). Specify a proper subset.");
                }

                if (n_test > 0 && n_ref > 0) {
                    auto eval_clade_relax = [&](Scalar K_val) -> Scalar {
                        Scalar ll = 0.0;
                        Scalar wk[3];
                        for (int cl = 0; cl < 3; ++cl) {
                            const Scalar wc = res.gene_wide.omega_classes[cl];
                            wk[cl] = (wc <= 0.0) ? 0.0 : std::pow(wc, K_val);
                        }
                        for (size_t c = 0; c < C; ++c) {
                            Scalar pp = col_conf_w[c];
                            for (size_t bi = 0; bi < B; ++bi) {
                                if (!is_test_branch[bi]) continue;
                                Scalar m = res.gene_wide.omega_weights[0] * eval_branch_site_omega(c, bi, wk[0])
                                         + res.gene_wide.omega_weights[1] * eval_branch_site_omega(c, bi, wk[1])
                                         + res.gene_wide.omega_weights[2] * eval_branch_site_omega(c, bi, wk[2]);
                                ll += pp * std::log(std::max<Scalar>(1e-30, m));
                            }
                        }
                        return ll;
                    };
                    Scalar ll_c1 = eval_clade_relax(1.0);
                    Scalar best_cl_ll = ll_c1;
                    Scalar best_cl_k = 1.0;
                    for (Scalar ck : {0.15, 0.30, 0.50, 0.70, 0.85, 1.00, 1.20, 1.50, 2.00, 3.00, 4.50}) {
                        Scalar ll = eval_clade_relax(ck);
                        if (ll > best_cl_ll) { best_cl_ll = ll; best_cl_k = ck; }
                    }
                    Scalar raw_cl_lrt = std::max<Scalar>(0.0, 2.0 * (best_cl_ll - ll_c1));
                    Scalar bic_penalty = std::log(static_cast<Scalar>(std::max<size_t>(2, B * C)));
                    Scalar delta_bic = raw_cl_lrt - bic_penalty;

                    Scalar cl_p = stats::chi2_p_value(raw_cl_lrt, 1.0);
                    if (!found_user_tags && n_clades_scanned > 1) {
                        const Scalar m_sc = static_cast<Scalar>(n_clades_scanned);
                        if (cl_p < 1e-12) cl_p = std::min<Scalar>(1.0, m_sc * cl_p);
                        else cl_p = std::clamp<Scalar>(-std::expm1(m_sc * std::log1p(-cl_p)), 0.0, 1.0);
                    }

                    res.clade_macro_regime.clade_relax_k = best_cl_k;
                    res.clade_macro_regime.clade_relax_lrt = raw_cl_lrt;
                    res.clade_macro_regime.clade_relax_delta_bic = delta_bic;
                    res.clade_macro_regime.clade_relax_p_value = cl_p;

                    // Trigger condition: either explicit user {Foreground} tags OR autonomous ΔBIC >= 10.0
                    bool trigger_regime = found_user_tags || (delta_bic >= 10.0);
                    res.clade_macro_regime.triggered = trigger_regime;

                    if (trigger_regime) {
                        res.clade_macro_regime.test_regime_label = cand_regime_label;
                        res.clade_macro_regime.num_test_branches = n_test;
                        res.clade_macro_regime.num_reference_branches = n_ref;
                        if (res.clade_macro_regime.clade_relax_p_value <= 0.05) {
                            res.clade_macro_regime.clade_relax_call = (best_cl_k > 1.0) ? "Intensified" : "Relaxed";
                        } else {
                            res.clade_macro_regime.clade_relax_call = "Baseline";
                        }
                        res.clade_macro_regime.regime_groups = {
                            {cand_regime_label, n_test, best_cl_k, raw_cl_lrt,
                             res.clade_macro_regime.clade_relax_p_value, res.clade_macro_regime.clade_relax_call},
                            {res.clade_macro_regime.reference_regime_label, n_ref, 1.0, 0.0, 1.0, "Baseline"}
                        };
                        for (size_t bi = 0; bi < B; ++bi) {
                            res.branch_profiles[bi].macro_regime = is_test_branch[bi]
                                ? ("Test (" + cand_regime_label + ")") : "Reference";
                        }

                        // Run Site-level Contrast-FEL ONLY when macro-regime split is triggered
                        for (size_t c = 0; c < C; ++c) {
                            auto& entry = res.site_atlas[c];
                            if (site_non_gap_taxa[c] < 3) {
                                entry.beta_reference = 0.0;
                                entry.beta_test = 0.0;
                                entry.contrast_fel_lrt = 0.0;
                                entry.contrast_fel_p_value = 1.0;
                                entry.regime_betas.clear();
                                entry.top_contrast.clear();
                                continue;
                            }
                            Scalar best_shared_ll = -1e18;
                            Scalar best_ref_ll = -1e18, best_test_ll = -1e18;
                            size_t g_ref = 6, g_test = 6;
                            for (size_t g = 0; g < G; ++g) {
                                Scalar l_ref = 0.0, l_test = 0.0;
                                for (size_t bi = 0; bi < B; ++bi) {
                                    if (is_test_branch[bi]) l_test += std::log(W_tensor[c][bi][g]);
                                    else l_ref += std::log(W_tensor[c][bi][g]);
                                }
                                if (l_ref + l_test > best_shared_ll) best_shared_ll = l_ref + l_test;
                                if (l_ref > best_ref_ll) { best_ref_ll = l_ref; g_ref = g; }
                                if (l_test > best_test_ll) { best_test_ll = l_test; g_test = g; }
                            }
                            Scalar eff_alpha = site_alpha[c];
                            entry.beta_reference = omega_grid[g_ref] * eff_alpha;
                            entry.beta_test = omega_grid[g_test] * eff_alpha;
                            entry.regime_betas[cand_regime_label] = entry.beta_test;
                            entry.regime_betas[res.clade_macro_regime.reference_regime_label] = entry.beta_reference;
                            entry.contrast_fel_lrt = std::max<Scalar>(0.0, 2.0 * ((best_ref_ll + best_test_ll) - best_shared_ll))
                                                   * entry.column_homology_posterior;
                            entry.contrast_fel_p_value = stats::chi2_p_value(entry.contrast_fel_lrt, 1.0);
                            if (!entry.rigid_alignment_artifact_eliminated &&
                                std::isfinite(entry.contrast_fel_p_value) &&
                                entry.contrast_fel_p_value <= 0.05) {
                                res.clade_macro_regime.contrast_fel_differing_sites++;
                                if (entry.beta_test > entry.beta_reference + 1e-9) {
                                    entry.top_contrast = cand_regime_label + " > " + res.clade_macro_regime.reference_regime_label;
                                } else if (entry.beta_reference > entry.beta_test + 1e-9) {
                                    entry.top_contrast = cand_regime_label + " < " + res.clade_macro_regime.reference_regime_label;
                                } else {
                                    entry.top_contrast = cand_regime_label + " != " + res.clade_macro_regime.reference_regime_label;
                                }
                            }
                        }
                    } else {
                        res.clade_macro_regime.test_regime_label = "None (Homogeneous Tree-Wide Regime)";
                        res.clade_macro_regime.num_test_branches = 0;
                        res.clade_macro_regime.num_reference_branches = B;
                        res.clade_macro_regime.clade_relax_k = 1.0;
                        res.clade_macro_regime.clade_relax_lrt = 0.0;
                        res.clade_macro_regime.clade_relax_p_value = 1.0;
                        res.clade_macro_regime.clade_relax_call = "Homogeneous";
                        for (size_t bi = 0; bi < B; ++bi) {
                            res.branch_profiles[bi].macro_regime = "Homogeneous";
                        }
                    }
                } else {
                    res.clade_macro_regime.triggered = false;
                    res.clade_macro_regime.test_regime_label = "None (Homogeneous Tree-Wide Regime)";
                    res.clade_macro_regime.num_test_branches = 0;
                    res.clade_macro_regime.num_reference_branches = B;
                    res.clade_macro_regime.clade_relax_k = 1.0;
                    res.clade_macro_regime.clade_relax_lrt = 0.0;
                    res.clade_macro_regime.clade_relax_p_value = 1.0;
                    res.clade_macro_regime.clade_relax_call = "Homogeneous";
                    for (size_t bi = 0; bi < B; ++bi) {
                        res.branch_profiles[bi].macro_regime = "Homogeneous";
                    }
                }
            }
        }

        if (!settings.quiet) {
            std::ostringstream ss;
            ss << std::fixed << std::setprecision(2)
               << "      BUSTED-E LRT = " << res.gene_wide.busted_lrt
               << " (p = " << std::setprecision(4) << res.gene_wide.busted_p_value << ")"
               << "  │  Clade Regime: " << (res.clade_macro_regime.triggered ? res.clade_macro_regime.test_regime_label : "Homogeneous")
               << " (ΔBIC = " << std::setprecision(1) << res.clade_macro_regime.clade_relax_delta_bic << ")\n";
            std::cout << Console::muted(ss.str()) << std::flush;
        }

        // ---------------------------------------------------------------------
        // Step 4: Evolutionary Forensics & Mechanistic Synthesis
        //   4A. Model-Free Amino-Acid Exchangeability, Toggle & Convergence (Tier 1)
        //   4B. Lineage-Specific Loss-of-Constraint / Pseudogenization Detector (Tier 1)
        //   4C. 1D Spatial Segmentation & Synonymous Constraint Islands (Tier 1)
        //   4D. Triggered CpG/APOBEC Mutational Context & Opt-In Coevolution (Tier 2/3)
        // ---------------------------------------------------------------------
        if (!settings.quiet) {
            Panel::print_step(
                4, 4,
                "Stage 4-5 (Phase IV): Exchangeability, Spatial Architecture & Forensics",
                "AA Toggle/Convergence • Lineage Loss-of-Constraint • 1D Domains & Synonymous Islands"
            );
        }

        // Store branch-by-site expected nonsynonymous substitutions u_{c, bi} for LoF & Coevolution
        std::vector<std::vector<Scalar>> site_branch_nonsyn(C, std::vector<Scalar>(B, 0.0));
        std::vector<std::vector<Scalar>> site_branch_aa_diff(C, std::vector<Scalar>(B, 0.0));
        res.node_ancestral_codons.assign(work_tree.num_nodes() * C, -1);
        const char aa_letters[20] = {
            'A','C','D','E','F','G','H','I','K','L','M','N','P','Q','R','S','T','V','W','Y'
        };

        // 4A. Model-Free Amino-Acid Exchangeability, Toggle & Convergence Classifier
        {
            const size_t num_tree_nodes = max_tree_nodes;
            const size_t anc_tree_nodes = work_tree.num_nodes();
            std::vector<int> codon_to_aa(S, -1);
            std::array<Scalar, 20> locus_pi_aa{};
            locus_pi_aa.fill(0.0);
            for (int s = 0; s < S; ++s) {
                codon_to_aa[s] = aa_char_to_index(gcode.sense_codon_aa[s]);
                if (codon_to_aa[s] >= 0 && codon_to_aa[s] < 20) {
                    locus_pi_aa[codon_to_aa[s]] += pi_codon(s);
                }
            }
            struct NonsynEdge {
                int i;
                int j;
                int aa_i;
                int aa_j;
                Scalar q_ij;
            };
            std::vector<NonsynEdge> nonsyn_edges;
            Eigen::Matrix<Scalar, 20, 20> baseline_aa_rate = Eigen::Matrix<Scalar, 20, 20>::Zero();
            for (int i = 0; i < S; ++i) {
                int aa_i = codon_to_aa[i];
                if (aa_i < 0 || aa_i >= 20) continue;
                Scalar cond_pi_i = pi_codon(i) / std::max<Scalar>(1e-12, locus_pi_aa[aa_i]);
                for (int j = 0; j < S; ++j) {
                    if (i == j || Q_non(i, j) <= 0.0) continue;
                    int aa_j = codon_to_aa[j];
                    if (aa_j < 0 || aa_j >= 20 || aa_i == aa_j) continue;
                    Scalar q_ij = Q_non(i, j);
                    nonsyn_edges.push_back({i, j, aa_i, aa_j, q_ij});
                    baseline_aa_rate(aa_i, aa_j) += cond_pi_i * q_ij;
                }
            }
            std::array<Scalar, 20> baseline_target_flux{};
            baseline_target_flux.fill(0.0);
            Scalar total_aa_flux = 0.0;
            for (int u = 0; u < 20; ++u) {
                for (int v = 0; v < 20; ++v) {
                    if (u == v) continue;
                    Scalar f = locus_pi_aa[u] * baseline_aa_rate(u, v);
                    baseline_target_flux[v] += f;
                    total_aa_flux += f;
                }
            }
            if (total_aa_flux > 1e-12) {
                for (int v = 0; v < 20; ++v) baseline_target_flux[v] /= total_aa_flux;
            }
            auto binom_upper_tail = [](size_t m_obs, size_t n_tot, Scalar p0) -> Scalar {
                if (m_obs == 0) return 1.0;
                if (m_obs > n_tot || n_tot == 0) return 0.0;
                Scalar pc = std::clamp<Scalar>(p0, 1e-9, 1.0 - 1e-9);
                Scalar log_p = std::log(pc);
                Scalar log_q = std::log(1.0 - pc);
                Scalar log_n_fac = std::lgamma(static_cast<Scalar>(n_tot + 1));
                Scalar prob = 0.0;
                for (size_t k = m_obs; k <= n_tot; ++k) {
                    Scalar lp = log_n_fac - std::lgamma(static_cast<Scalar>(k + 1)) -
                                std::lgamma(static_cast<Scalar>(n_tot - k + 1)) +
                                static_cast<Scalar>(k) * log_p +
                                static_cast<Scalar>(n_tot - k) * log_q;
                    prob += std::exp(lp);
                }
                return std::clamp<Scalar>(prob, 0.0, 1.0);
            };
            auto sidak_correct = [](Scalar p_raw, Scalar m_tests) -> Scalar {
                Scalar p = std::clamp<Scalar>(p_raw, 0.0, 1.0);
                if (p >= 1.0) return 1.0;
                if (p <= 0.0) return 0.0;
                if (m_tests <= 1.0) return p;
                if (p < 1e-12) return std::min<Scalar>(1.0, m_tests * p);
                return std::clamp<Scalar>(-std::expm1(m_tests * std::log1p(-p)), 0.0, 1.0);
            };

            #ifdef _OPENMP
            #pragma omp parallel
            #endif
            {
                std::vector<Vector> node_post_codon(num_tree_nodes, Vector::Zero(S));
                std::vector<std::array<Scalar, 20>> node_aa_prob(num_tree_nodes);
                std::vector<int> node_map_aa(num_tree_nodes, -1);
                std::vector<Scalar> node_max_aa_prob(num_tree_nodes, 0.0);
                std::vector<Scalar> cached_Z_b(B, 1.0);

                #ifdef _OPENMP
                #pragma omp for schedule(dynamic, 4)
                #endif
                for (size_t c = 0; c < C; ++c) {
                    auto& entry = res.site_atlas[c];
                    const Eigen::Index ec = static_cast<Eigen::Index>(c);

                    std::array<Scalar, 20> aa_counts{};
                    aa_counts.fill(0.0);
                    for (size_t t = 0; t < N; ++t) {
                        int8_t cod = aln.sequences[t].codons[c];
                        if (cod >= 0 && cod < S) {
                            int a_idx = codon_to_aa[cod];
                            if (a_idx >= 0 && a_idx < 20) {
                                aa_counts[a_idx] += 1.0;
                            }
                        }
                    }

                    size_t g_near = 6;
                    Scalar omega_c = entry.beta_pervasive / std::max<Scalar>(0.05, entry.alpha);
                    Scalar best_d = 1e9;
                    for (size_t g = 0; g < G; ++g) {
                        Scalar d = std::abs(omega_grid[g] - omega_c);
                        if (d < best_d) { best_d = d; g_near = g; }
                    }
                    if (site_spans_multiple_syn_blocks(c)) {
                        g_near = std::max<size_t>(1, g_near);
                    }

                    for (size_t nid = 0; nid < num_tree_nodes; ++nid) {
                        node_post_codon[nid].setZero();
                        node_aa_prob[nid].fill(0.0);
                        node_map_aa[nid] = -1;
                        node_max_aa_prob[nid] = 0.0;
                    }

                    const int r_idx = (c < site_routed_tree_idx.size()) ? site_routed_tree_idx[c] : -1;
                    const Tree& site_tree = (r_idx >= 0 && static_cast<size_t>(r_idx) < routed_spr_trees.size())
                        ? routed_spr_trees[r_idx].spr_tree : work_tree;
                    const auto& site_l2t = (r_idx >= 0 && static_cast<size_t>(r_idx) < routed_spr_trees.size())
                        ? routed_spr_trees[r_idx].leaf_to_taxon : leaf_to_taxon;
                    const size_t site_num_nodes = std::min(num_tree_nodes, site_tree.num_nodes());

                    if (site_tree.root_id >= 0 && static_cast<size_t>(site_tree.root_id) < site_num_nodes) {
                        int32_t rid = site_tree.root_id;
                        Vector r_post = pi_codon.array() * branch_inside[rid].col(ec).array();
                        Scalar r_sum = r_post.sum();
                        if (r_sum > 1e-30) {
                            node_post_codon[rid] = r_post / r_sum;
                        }
                    }

                    Vector U_b(S), L_b(S), Pb_L(S), PTb_U(S), asr_exp_d(S), asr_tmp_s(S);
                    for (size_t bi = 0; bi < B; ++bi) {
                        int32_t bid = active_branches[bi];
                        if (bid < 0 || static_cast<size_t>(bid) >= site_num_nodes ||
                            bid == site_tree.root_id || site_tree.nodes[bid].parent_id == INVALID_INDEX) {
                            cached_Z_b[bi] = 1.0;
                            continue;
                        }
                        Scalar eff_t = std::max<Scalar>(1e-4, entry.alpha * site_tree.nodes[bid].branch_length * conv);
                        U_b = branch_outside[bid].col(ec);
                        L_b = branch_inside[bid].col(ec);
                        branch_grid_apply_P_into(bid, g_near, eff_t, L_b, Pb_L, asr_exp_d, asr_tmp_s);
                        branch_grid_apply_PT_into(bid, g_near, eff_t, U_b, PTb_U, asr_exp_d, asr_tmp_s);
                        Scalar Z_b = std::max<Scalar>(1e-30, U_b.dot(Pb_L));
                        cached_Z_b[bi] = Z_b;
                        node_post_codon[bid] = (PTb_U.array() * L_b.array()) / Z_b;
                        int32_t pid = site_tree.nodes[bid].parent_id;
                        if (pid == site_tree.root_id && pid >= 0 && static_cast<size_t>(pid) < site_num_nodes) {
                            node_post_codon[pid] = (U_b.array() * Pb_L.array()) / Z_b;
                        }
                    }

                    for (size_t nid = 0; nid < site_num_nodes; ++nid) {
                        if (site_tree.nodes[nid].is_leaf) {
                            size_t tid = (nid < site_l2t.size()) ? site_l2t[nid] : N;
                            int8_t sc = (tid < N && c < aln.sequences[tid].codons.size()) ? aln.sequences[tid].codons[c] : -1;
                            Scalar leaf_p_hom = 1.0;
                            if (tid < N && aln.taxon_site_posteriors.size() == N && c < aln.taxon_site_posteriors[tid].size()) {
                                Scalar raw_p = aln.taxon_site_posteriors[tid][c];
                                if (std::isfinite(raw_p)) leaf_p_hom = std::clamp<Scalar>(raw_p, 0.0, 1.0);
                            }
                            if (sc >= 0 && sc < S && leaf_p_hom >= 0.999999) {
                                int ai = codon_to_aa[sc];
                                node_post_codon[nid].setZero();
                                node_post_codon[nid](sc) = 1.0;
                                if (ai >= 0 && ai < 20) {
                                    node_aa_prob[nid][ai] = 1.0;
                                    node_map_aa[nid] = ai;
                                    node_max_aa_prob[nid] = 1.0;
                                }
                                if (nid < anc_tree_nodes) {
                                    res.node_ancestral_codons[nid * C + c] = sc;
                                }
                                continue;
                            }
                        }
                        Scalar p_sum = node_post_codon[nid].sum();
                        if (p_sum <= 1e-30) continue;
                        node_post_codon[nid] /= p_sum;
                        for (int s = 0; s < S; ++s) {
                            int ai = codon_to_aa[s];
                            if (ai >= 0 && ai < 20) {
                                node_aa_prob[nid][ai] += node_post_codon[nid](s);
                            }
                        }
                        int best_a = -1;
                        Scalar best_ap = -1.0;
                        for (int a = 0; a < 20; ++a) {
                            if (node_aa_prob[nid][a] > best_ap) {
                                best_ap = node_aa_prob[nid][a];
                                best_a = a;
                            }
                        }
                        node_map_aa[nid] = best_a;
                        node_max_aa_prob[nid] = std::max<Scalar>(0.0, best_ap);
                    }

                    for (int32_t idx = static_cast<int32_t>(site_tree.post_order.size()) - 1; idx >= 0; --idx) {
                        int32_t nid = site_tree.post_order[idx];
                        if (nid < 0 || static_cast<size_t>(nid) >= site_num_nodes || static_cast<size_t>(nid) >= anc_tree_nodes) continue;
                        if (res.node_ancestral_codons[nid * C + c] >= 0) continue;
                        int target_aa = node_map_aa[nid];
                        if (target_aa < 0) continue;
                        int32_t pid = site_tree.nodes[nid].parent_id;
                        int p_cod = (pid >= 0 && static_cast<size_t>(pid) < site_num_nodes && static_cast<size_t>(pid) < anc_tree_nodes)
                                    ? res.node_ancestral_codons[pid * C + c] : -1;
                        int best_cod = -1;
                        Scalar best_sc = -1.0;
                        for (int s = 0; s < S; ++s) {
                            if (codon_to_aa[s] != target_aa) continue;
                            Scalar sc = node_post_codon[nid](s) + ((s == p_cod) ? 1e-3 : 0.0);
                            if (sc > best_sc) {
                                best_sc = sc;
                                best_cod = s;
                            }
                        }
                        res.node_ancestral_codons[nid * C + c] = best_cod;
                    }

                    Eigen::Matrix<Scalar, 20, 20> aa_trans = Eigen::Matrix<Scalar, 20, 20>::Zero();
                    std::array<size_t, 20> conv_branch_arrivals{};
                    conv_branch_arrivals.fill(0);
                    Scalar total_nonsyn_c = 0.0;

                    for (size_t bi = 0; bi < B; ++bi) {
                        int32_t bid = active_branches[bi];
                        if (bid < 0 || static_cast<size_t>(bid) >= site_num_nodes ||
                            bid == site_tree.root_id || site_tree.nodes[bid].parent_id == INVALID_INDEX) {
                            site_branch_aa_diff[c][bi] = 0.0;
                            continue;
                        }
                        int32_t pid = site_tree.nodes[bid].parent_id;
                        const auto U = branch_outside[bid].col(ec);
                        const auto L = branch_inside[bid].col(ec);
                        const Scalar Z_b = cached_Z_b[bi];

                        int map_parent_aa = (pid >= 0 && static_cast<size_t>(pid) < site_num_nodes) ? node_map_aa[pid] : -1;
                        int map_child_aa = (bid >= 0 && static_cast<size_t>(bid) < site_num_nodes) ? node_map_aa[bid] : -1;
                        Scalar max_p_prob = (pid >= 0 && static_cast<size_t>(pid) < site_num_nodes) ? node_max_aa_prob[pid] : 0.0;
                        Scalar max_c_prob = (bid >= 0 && static_cast<size_t>(bid) < site_num_nodes) ? node_max_aa_prob[bid] : 0.0;

                        if (map_parent_aa >= 0 && map_child_aa >= 0 && map_parent_aa != map_child_aa) {
                            Scalar p_diff_aa = std::clamp<Scalar>(std::sqrt(max_p_prob * max_c_prob), 0.55, 1.0);
                            site_branch_aa_diff[c][bi] = p_diff_aa * entry.column_homology_posterior;
                        } else {
                            site_branch_aa_diff[c][bi] = 0.0;
                        }

                        Scalar br_nonsyn = 0.0;
                        std::array<Scalar, 20> br_target_inflow{};
                        br_target_inflow.fill(0.0);

                        if (entry.beta_pervasive > 1e-4 && map_parent_aa != map_child_aa) {
                            Scalar raw_br_nonsyn = 0.0;
                            std::array<std::array<Scalar, 20>, 20> raw_aa_t{};
                            for (auto& r : raw_aa_t) r.fill(0.0);

                            const Scalar bl_b = std::min<Scalar>(2.0, site_tree.nodes[bid].branch_length * conv);
                            const Scalar beta_scale = (bl_b * std::min<Scalar>(10.0, entry.beta_pervasive)) / Z_b;

                            for (const auto& ne : nonsyn_edges) {
                                const Scalar ui = U(ne.i);
                                const Scalar lj = L(ne.j);
                                if (ui < 1e-6 || lj < 1e-6) continue;
                                Scalar obs_ij = ui * lj * ne.q_ij * beta_scale;
                                if (std::isfinite(obs_ij) && obs_ij > 0.0) {
                                    raw_aa_t[ne.aa_i][ne.aa_j] += obs_ij;
                                    raw_br_nonsyn += obs_ij;
                                }
                            }
                            Scalar scale_br = (raw_br_nonsyn > 2.0) ? (2.0 / raw_br_nonsyn) : 1.0;
                            for (int a1 = 0; a1 < 20; ++a1) {
                                for (int a2 = 0; a2 < 20; ++a2) {
                                    if (raw_aa_t[a1][a2] > 0.0) {
                                        Scalar v = raw_aa_t[a1][a2] * scale_br;
                                        aa_trans(a1, a2) += v;
                                        br_nonsyn += v;
                                        br_target_inflow[a2] += v;
                                    }
                                }
                            }
                        }

                    // Ensure MAP parent->child amino-acid changes on branches are captured
                    if (map_parent_aa >= 0 && map_child_aa >= 0 && map_parent_aa != map_child_aa &&
                        max_p_prob >= 0.40 && max_c_prob >= 0.40) {
                        Scalar map_w = std::clamp<Scalar>(std::sqrt(max_p_prob * max_c_prob), 0.55, 1.0);
                        if (br_nonsyn < map_w) {
                            Scalar add_w = map_w - br_nonsyn;
                            aa_trans(map_parent_aa, map_child_aa) += add_w;
                            br_nonsyn = map_w;
                            br_target_inflow[map_child_aa] += add_w;
                        }
                        conv_branch_arrivals[map_child_aa]++;
                    }

                    site_branch_nonsyn[c][bi] = br_nonsyn * entry.column_homology_posterior;
                    total_nonsyn_c += site_branch_nonsyn[c][bi];
                }

                entry.expected_nonsyn_subs = total_nonsyn_c;

                // Effective amino-acid alphabet N_eff = exp(H(p_aa)) combining tip usage and transition flow
                std::array<Scalar, 20> p_aa{};
                Scalar sum_aa = 0.0;
                for (int a = 0; a < 20; ++a) {
                    Scalar flow_a = aa_trans.row(a).sum() + aa_trans.col(a).sum();
                    p_aa[a] = aa_counts[a] + 0.5 * flow_a;
                    sum_aa += p_aa[a];
                }
                Scalar H_aa = 0.0;
                if (sum_aa > 1e-12) {
                    for (int a = 0; a < 20; ++a) {
                        Scalar pa = p_aa[a] / sum_aa;
                        if (pa > 1e-12) H_aa -= pa * std::log(pa);
                    }
                }
                entry.effective_aa_alphabet = std::max<Scalar>(1.0, std::exp(H_aa));
                // Neutral Jukes-Cantor-like coupon-collector expectation for N_eff given M_s substitutions
                entry.expected_neutral_n_eff = 1.0 + 18.0 * (1.0 - std::exp(-total_nonsyn_c / 12.0));

                // Top unordered amino-acid pair concentration (Toggle A <-> B)
                Scalar best_pair_flow = 0.0;
                int best_a1 = 0, best_a2 = 1;
                Scalar sum_flow = aa_trans.sum();
                for (int a1 = 0; a1 < 20; ++a1) {
                    for (int a2 = a1 + 1; a2 < 20; ++a2) {
                        Scalar pf = aa_trans(a1, a2) + aa_trans(a2, a1);
                        if (pf > best_pair_flow) {
                            best_pair_flow = pf;
                            best_a1 = a1;
                            best_a2 = a2;
                        }
                    }
                }
                entry.pair_concentration = (sum_flow > 1e-6) ? std::min<Scalar>(1.0, best_pair_flow / sum_flow) : 0.0;

                // Maximum independent convergent transitions into a single target amino acid (-> A)
                size_t max_conv = 0;
                int best_target_a = -1;
                for (int a = 0; a < 20; ++a) {
                    if (conv_branch_arrivals[a] > max_conv) {
                        max_conv = conv_branch_arrivals[a];
                        best_target_a = a;
                    }
                }
                entry.max_convergent_transitions = max_conv;
                if (best_target_a >= 0 && max_conv > 0) {
                    entry.dominant_target_aa = aa_letters[best_target_a];
                }

                // Diagnostic uncalibrated 1-df G-test preserved in exchangeability_raw_p_value;
                // calibrated exchangeability_p_value uses exact Binomial tails + codon-graph baseline
                // + Šidák multiplicity adjustment across M_conv=20 targets and M_pair=190 pairs.
                Scalar ex_stat = 0.0;
                if (total_nonsyn_c >= 1.5) {
                    Scalar p0_pair_legacy = 0.22;
                    if (entry.pair_concentration > p0_pair_legacy) {
                        Scalar obs_pair = entry.pair_concentration * total_nonsyn_c;
                        Scalar exp_pair = p0_pair_legacy * total_nonsyn_c;
                        ex_stat = std::max(ex_stat,
                            2.0 * (obs_pair * std::log(obs_pair / exp_pair)
                                 + (total_nonsyn_c - obs_pair) * std::log(std::max<Scalar>(1e-9, (total_nonsyn_c - obs_pair) / (total_nonsyn_c - exp_pair)))));
                    }
                    if (max_conv >= 2) {
                        Scalar k_conv = static_cast<Scalar>(max_conv);
                        Scalar m_eff = std::max<Scalar>(k_conv, total_nonsyn_c);
                        Scalar p0_conv_legacy = 0.15;
                        if (k_conv > p0_conv_legacy * m_eff) {
                            Scalar g_conv = 2.0 * (k_conv * std::log(k_conv / (p0_conv_legacy * m_eff))
                                + std::max<Scalar>(0.0, m_eff - k_conv) * std::log(std::max<Scalar>(1e-9, (m_eff - k_conv) / ((1.0 - p0_conv_legacy) * m_eff))));
                            ex_stat = std::max(ex_stat, g_conv);
                        }
                    }
                }
                entry.exchangeability_stat = ex_stat;
                entry.exchangeability_raw_p_value = (ex_stat <= 1e-6) ? 1.0 : stats::chi2_p_value(ex_stat, 1.0);

                Scalar p_conv_cal = 1.0;
                Scalar p_pair_cal = 1.0;
                const size_t k_trials = static_cast<size_t>(std::max<long long>(
                    static_cast<long long>(max_conv),
                    static_cast<long long>(std::llround(total_nonsyn_c))));
                if (k_trials >= 3 && best_target_a >= 0 && max_conv >= 3 && k_trials >= max_conv) {
                    Scalar p0_conv = std::clamp<Scalar>(
                        std::max<Scalar>(2.0 * locus_pi_aa[best_target_a],
                                         1.5 * baseline_target_flux[best_target_a]),
                        0.15, 0.65);
                    Scalar p_conv_raw = binom_upper_tail(max_conv, k_trials, p0_conv);
                    p_conv_cal = sidak_correct(p_conv_raw, 20.0);
                }
                if (k_trials >= 4 && best_a1 >= 0 && best_a2 >= 0 && best_a1 != best_a2) {
                    const size_t m_pair = std::min<size_t>(
                        k_trials,
                        static_cast<size_t>(std::max<long long>(0LL, std::llround(entry.pair_concentration * static_cast<Scalar>(k_trials)))));
                    if (m_pair >= 4) {
                        std::array<Scalar, 20> w_occ{};
                        for (int a = 0; a < 20; ++a) w_occ[a] = aa_counts[a] + 1e-3;
                        Scalar pair_num = w_occ[best_a1] * baseline_aa_rate(best_a1, best_a2)
                                        + w_occ[best_a2] * baseline_aa_rate(best_a2, best_a1);
                        Scalar pair_den = 0.0;
                        for (int u = 0; u < 20; ++u) pair_den += w_occ[u] * baseline_aa_rate.row(u).sum();
                        Scalar p0_pair = (pair_den > 1e-12)
                            ? std::clamp<Scalar>(pair_num / pair_den, 0.25, 0.85)
                            : Scalar(0.25);
                        Scalar p_pair_raw = binom_upper_tail(m_pair, k_trials, p0_pair);
                        p_pair_cal = sidak_correct(p_pair_raw, 190.0);
                    }
                }
                Scalar p_min_cal = std::min(p_conv_cal, p_pair_cal);
                entry.exchangeability_p_value = sidak_correct(p_min_cal, 2.0);

                // Assign descriptive model-free exchangeability mode
                const bool is_pur_or_neutral_rate = (entry.beta_pervasive <= entry.alpha) &&
                    !(entry.meme_p_value <= settings.p_value_threshold && entry.beta_plus > entry.alpha);
                if (total_nonsyn_c < 0.25) {
                    entry.exchangeability_mode = (entry.effective_aa_alphabet <= 1.05) ? "Strictly Conserved" : "Near-Invariant";
                } else if (total_nonsyn_c >= 1.8 && entry.pair_concentration >= 0.70 && entry.effective_aa_alphabet <= 2.45) {
                    std::string pair_str = std::string(1, aa_letters[best_a1]) + "<->" + std::string(1, aa_letters[best_a2]);
                    const bool is_cons_pair = JointAlignEngine::aa_phys_dist(aa_letters[best_a1], aa_letters[best_a2]) <= 0.25;
                    if (is_pur_or_neutral_rate && is_cons_pair) {
                        entry.exchangeability_mode = "Constrained Toggle (" + pair_str + ")";
                    } else {
                        entry.exchangeability_mode = "Toggle (" + pair_str + ")";
                        if (entry.exchangeability_p_value <= settings.p_value_threshold) {
                            std::ostringstream ds;
                            ds << "Toggle " << pair_str << " (" << std::fixed << std::setprecision(0)
                               << (entry.pair_concentration * 100.0) << "% of " << std::setprecision(1)
                               << total_nonsyn_c << " subs, N_eff=" << std::setprecision(2) << entry.effective_aa_alphabet << ")";
                            entry.key_property_driver = ds.str();
                        }
                    }
                } else if (max_conv >= 3 && entry.dominant_target_aa != '-') {
                    std::string dom_s(1, entry.dominant_target_aa);
                    entry.exchangeability_mode = "Convergent (->" + dom_s + ")";
                    if (entry.exchangeability_p_value <= settings.p_value_threshold) {
                        std::ostringstream ds;
                        ds << "Convergent ->" << dom_s << " (" << max_conv
                           << " indep. lineages, M=" << std::fixed << std::setprecision(1) << total_nonsyn_c << ")";
                        entry.key_property_driver = ds.str();
                    }
                } else if (total_nonsyn_c >= 2.0 && entry.effective_aa_alphabet < 0.68 * entry.expected_neutral_n_eff) {
                    std::string pair_str = std::string(1, aa_letters[best_a1]) + "/" + std::string(1, aa_letters[best_a2]);
                    entry.exchangeability_mode = "Restricted Alphabet (" + pair_str + ")";
                    if (entry.exchangeability_p_value <= settings.p_value_threshold) {
                        std::ostringstream ds;
                        ds << "Restricted AA Set (N_eff=" << std::fixed << std::setprecision(2)
                           << entry.effective_aa_alphabet << " vs " << entry.expected_neutral_n_eff << " neutral)";
                        entry.key_property_driver = ds.str();
                    }
                } else if (total_nonsyn_c >= 2.0 && entry.effective_aa_alphabet >= 0.85 * entry.expected_neutral_n_eff) {
                    entry.exchangeability_mode = "Broadly Diversifying";
                } else {
                    entry.exchangeability_mode = "Permissive Drift";
                }
                }
            }
        }

        // 4A.2 Closed-Alphabet Super-Toggling Balancing Selection (TOGGLE-BS, Always-On Tier 1)
        {
            ToggleSettings ts;
            ts.max_alleles = 2;
            ts.srv = true;
            ts.multihit_in = false;
            ts.p_value_threshold = std::min<Scalar>(0.05, settings.p_value_threshold);
            ts.fdr_threshold = settings.fdr_threshold;

            ToggleAnalyzer tog_eng(work_tree, aln, mg_params, ts);
            auto tog_adj = ToggleAnalyzer::build_aa_1step_adjacency(gcode);

            std::vector<ToggleSiteResult> warm_mg94(C);
            std::vector<size_t> only_sites;
            only_sites.reserve(C);

            for (size_t c = 0; c < C; ++c) {
                auto& entry = res.site_atlas[c];
                const auto& pat = aln.patterns[aln.site_to_pattern[c]];
                auto diag = tog_eng.compute_site_diagnostics(pat, leaf_to_taxon, tog_adj);

                entry.toggle_active_set = diag.active_set;
                entry.toggle_n_aa = diag.n_aa;
                entry.toggle_is_1step = diag.is_1step_connected;
                entry.toggle_parsimony_in = diag.parsimony_in;
                entry.toggle_frac_depth_shared = diag.frac_tree_depth_shared;
                entry.toggle_regime = diag.invariable ? "invariable" : "neutral_constrained";

                auto& w = warm_mg94[c];
                w.site_index = c;
                w.invariable = diag.invariable;
                w.alpha_mg94 = std::max<Scalar>(1e-4, entry.alpha);
                w.beta_mg94 = std::max<Scalar>(1e-4, entry.beta_pervasive);
                w.alpha_null_mg94 = w.alpha_mg94;
                w.fel_lrt = entry.fel_lrt;
                w.fel_p_value = entry.fel_p_value;
                w.log_l_mg94 = 0.0;

                if (!diag.invariable && entry.column_homology_posterior >= 0.40 &&
                    (N <= 250 || diag.parsimony_in >= 2)) {
                    only_sites.push_back(c);
                } else if (entry.exchangeability_mode.rfind("Toggle (", 0) == 0) {
                    entry.exchangeability_mode = "Constrained " + entry.exchangeability_mode;
                    entry.key_property_driver.clear();
                }
            }

            if (!only_sites.empty()) {
                tog_eng.run(false, &warm_mg94, &only_sites);
                for (size_t c : only_sites) {
                    const auto& tr = tog_eng.site_results[c];
                    auto& entry = res.site_atlas[c];
                    entry.toggle_active_set = tr.active_set;
                    entry.toggle_n_aa = tr.n_aa;
                    entry.toggle_is_1step = tr.is_1step_connected;
                    entry.toggle_omega_in = tr.omega_in;
                    entry.toggle_omega_out = tr.omega_out;
                    entry.toggle_lrt_super = tr.lrt_super;
                    entry.toggle_p_super = tr.p_super;
                    entry.toggle_lrt_closed = tr.lrt_closed;
                    entry.toggle_p_closed = tr.p_closed;
                    entry.toggle_p_joint = tr.p_joint;
                    entry.toggle_bh_q = tr.bh_q_value;
                    entry.toggle_parsimony_in = tr.parsimony_in;
                    entry.toggle_frac_depth_shared = tr.frac_tree_depth_shared;
                    entry.toggle_regime = tr.classification;

                    if (entry.toggle_regime == "oligo_balancing" && entry.column_homology_posterior >= 0.50) {
                        entry.exchangeability_mode = "Oligo-Balancing (" + entry.toggle_active_set + ")";
                        std::ostringstream ds;
                        ds << "Oligo-Balancing " << entry.toggle_active_set
                           << " (w_in=" << std::fixed << std::setprecision(2) << entry.toggle_omega_in
                           << ", w_out=" << std::setprecision(3) << entry.toggle_omega_out
                           << ", " << entry.toggle_parsimony_in << " sw)";
                        entry.key_property_driver = ds.str();
                    } else if (entry.exchangeability_mode.rfind("Toggle (", 0) == 0 &&
                               (entry.toggle_p_super > ts.p_value_threshold || entry.toggle_omega_in <= 1.0)) {
                        entry.exchangeability_mode = "Constrained " + entry.exchangeability_mode;
                        entry.key_property_driver.clear();
                    }
                }
            }
        }

        // 4B. Lineage-Specific Loss-of-Constraint / Pseudogenization (Core-Invasion) Detector (Tier 1)
        {
            // Identify strongly conserved purifying core sites (FEL/dFEL purifying or 90%-trimmed invariant core)
            std::vector<size_t> core_sites;
            const size_t k_trim_site = std::max<size_t>(1, B / 10);
            for (size_t c = 0; c < C; ++c) {
                const auto& s = res.site_atlas[c];
                if (s.gap_fraction > 0.25) continue;
                Scalar perv_p = res.directional_drift_active ? s.dfel_p_value : s.fel_p_value;
                Scalar w_c = s.beta_pervasive / std::max<Scalar>(0.05, s.alpha);
                bool is_core = ((perv_p <= 0.10 && w_c <= 0.10) || (s.alpha >= 0.8 && w_c <= 0.05));
                if (!is_core && B >= 10 && s.effective_aa_alphabet <= 2.2 && w_c <= 0.35 && s.alpha >= 0.25) {
                    std::vector<Scalar> br_u = site_branch_nonsyn[c];
                    std::sort(br_u.begin(), br_u.end());
                    Scalar bg_nonsyn = 0.0;
                    for (size_t bi = 0; bi + k_trim_site < br_u.size(); ++bi) bg_nonsyn += br_u[bi];
                    if (bg_nonsyn <= 0.25) is_core = true;
                }
                if (is_core) {
                    core_sites.push_back(c);
                }
            }
            // Fallback if tree is very shallow: bottom 25% of low-gap sites with positive α
            if (core_sites.size() < std::min<size_t>(8, C / 5)) {
                std::vector<size_t> cand_sites;
                for (size_t c = 0; c < C; ++c) {
                    if (res.site_atlas[c].gap_fraction <= 0.25 && res.site_atlas[c].alpha > 0.10) {
                        cand_sites.push_back(c);
                    }
                }
                std::sort(cand_sites.begin(), cand_sites.end(), [&](size_t a, size_t b) {
                    Scalar wa = res.site_atlas[a].beta_pervasive / std::max<Scalar>(0.05, res.site_atlas[a].alpha);
                    Scalar wb = res.site_atlas[b].beta_pervasive / std::max<Scalar>(0.05, res.site_atlas[b].alpha);
                    return wa < wb;
                });
                core_sites.assign(cand_sites.begin(), cand_sites.begin() + std::min<size_t>(cand_sites.size(), std::max<size_t>(5, C / 4)));
            }

            // Precompute per-branch observed core nonsynonymous counts and invaded site lists
            std::vector<Scalar> branch_obs_core(B, 0.0);
            std::vector<Scalar> branch_eff_len(B, 1e-5);
            std::vector<std::vector<std::pair<Scalar, size_t>>> branch_invaded(B);
            for (size_t bi = 0; bi < B; ++bi) {
                Scalar obs_core = 0.0;
                for (size_t c : core_sites) {
                    Scalar u_cb = site_branch_nonsyn[c][bi];
                    obs_core += u_cb;
                    if (u_cb >= 0.60) {
                        branch_invaded[bi].push_back({u_cb, c + 1});
                    }
                }
                std::sort(branch_invaded[bi].begin(), branch_invaded[bi].end(),
                          [](const auto& a, const auto& b) { return a.first > b.first; });
                branch_obs_core[bi] = obs_core;
                Scalar raw_len = std::max<Scalar>(1e-5, res.branch_profiles[bi].branch_length_subs);
                Scalar core_len_inflation = (C > 0) ? (std::max<Scalar>(0.0, obs_core - 1.0) / static_cast<Scalar>(C)) : 0.0;
                branch_eff_len[bi] = std::max<Scalar>(1e-5, raw_len - core_len_inflation);
            }

            // Rank branches by core substitution density so top outlier pseudogenized lineages
            // do not self-contaminate the background purifying expectation
            std::vector<size_t> br_order(B);
            std::iota(br_order.begin(), br_order.end(), 0);
            std::sort(br_order.begin(), br_order.end(), [&](size_t a, size_t b) {
                return (branch_obs_core[a] / branch_eff_len[a]) < (branch_obs_core[b] / branch_eff_len[b]);
            });
            const size_t bg_keep = std::max<size_t>(1, (B * 85) / 100);
            std::vector<bool> in_trimmed_bg(B, false);
            for (size_t k = 0; k < bg_keep; ++k) in_trimmed_bg[br_order[k]] = true;

            // Map Stage 0 frame-shift / internal-stop repairs (plus optional SQUINT frameshifts_repaired)
            // onto leaf BranchEvolutionaryProfiles and propagate clade-wide disruption post-order.
            struct AdmDisruption {
                size_t repaired_fs = 0;
                size_t masked_stops = 0;
                size_t stops_frame0 = 0;
            };
            std::unordered_map<std::string, AdmDisruption> adm_by_name;
            for (const auto& ent : res.joint_align.admission_report.entries) {
                auto& d = adm_by_name[ent.name];
                d.repaired_fs += ent.repaired_frameshifts;
                d.masked_stops += ent.masked_internal_stops;
                d.stops_frame0 += ent.internal_stops_frame0;
            }
            if (aln.hierarchical_meta != nullptr) {
                std::unordered_map<std::string, size_t> hier_fs;
                for (const auto& fs : aln.hierarchical_meta->frameshifts_repaired) {
                    hier_fs[fs.seq_name]++;
                }
                for (const auto& [nm, cnt] : hier_fs) {
                    auto& d = adm_by_name[nm];
                    d.repaired_fs = std::max(d.repaired_fs, cnt);
                }
            }

            std::vector<uint8_t> node_verified_pseudo(work_tree.num_nodes(), 0);
            std::vector<Scalar> br_exp_core_pur(B, 0.25);

            for (size_t bi = 0; bi < B; ++bi) {
                auto& bp = res.branch_profiles[bi];
                const auto& invaded = branch_invaded[bi];
                for (size_t k = 0; k < std::min<size_t>(12, invaded.size()); ++k) {
                    bp.core_invaded_sites.push_back(invaded[k].second);
                }

                // Leave-one-out background purifying core density across non-outlier branches
                Scalar bg_core_nonsyn = 0.0;
                Scalar bg_tree_subs = 0.0;
                for (size_t bj = 0; bj < B; ++bj) {
                    if (bj == bi || !in_trimmed_bg[bj]) continue;
                    bg_core_nonsyn += branch_obs_core[bj];
                    bg_tree_subs += branch_eff_len[bj];
                }
                Scalar obs_core = branch_obs_core[bi];
                Scalar bg_density = (bg_tree_subs > 1e-5) ? (bg_core_nonsyn / bg_tree_subs) : 0.0;

                // Expected core nonsynonymous substitutions under tree-wide purifying constraint
                // Floor at 0.25 to account for baseline branch rate heterogeneity and avoid small-expectation inflation
                Scalar exp_core_pur = std::max<Scalar>(0.25, bg_density * branch_eff_len[bi]);
                br_exp_core_pur[bi] = exp_core_pur;
                Scalar exp_core_neu = std::max<Scalar>(exp_core_pur * 3.0, bp.branch_length_subs * static_cast<Scalar>(core_sites.size()) * 0.75);

                bp.core_nonsyn_Observed = obs_core;
                bp.core_nonsyn_Expected = exp_core_pur;

                if (obs_core > exp_core_pur * 2.0 && invaded.size() >= 2 && obs_core >= 2.5) {
                    Scalar alt_rate = std::clamp<Scalar>(obs_core, exp_core_pur * 2.0, exp_core_neu);
                    Scalar log_bf = obs_core * std::log(alt_rate / exp_core_pur) - (alt_rate - exp_core_pur);
                    bp.lof_bayes_factor = std::exp(std::clamp<Scalar>(log_bf, -20.0, 20.0));
                    Scalar lrt_lof = std::max<Scalar>(0.0, 2.0 * (obs_core * std::log(obs_core / exp_core_pur) - (obs_core - exp_core_pur)));
                    bp.lof_p_value = stats::chi2_p_value(lrt_lof, 1.0);
                } else {
                    bp.lof_bayes_factor = 0.0;
                    bp.lof_p_value = 1.0;
                }

                if (bp.is_leaf && bp.node_id >= 0 && static_cast<size_t>(bp.node_id) < work_tree.num_nodes()) {
                    auto it_a = adm_by_name.find(bp.branch_name);
                    if (it_a == adm_by_name.end()) {
                        size_t tid = (static_cast<size_t>(bp.node_id) < leaf_to_taxon.size()) ? leaf_to_taxon[bp.node_id] : N;
                        if (tid < aln.sequences.size()) {
                            it_a = adm_by_name.find(aln.sequences[tid].name);
                        }
                    }
                    if (it_a != adm_by_name.end()) {
                        const auto& d = it_a->second;
                        bp.repaired_frameshifts = d.repaired_fs;
                        bp.masked_internal_stops = d.masked_stops;
                        bp.has_frame_or_stop_disruption = (d.repaired_fs > 0 || d.masked_stops > 0 || d.stops_frame0 > 0);
                        // 1-bp homopolymer safeguard: a single repaired 1-codon/1-bp frameshift on a
                        // stop-free ultra-conserved branch (obs_core == 0 / below 2*exp and relax_k >= 0.75)
                        // is tolerated without labeling the lineage a pseudogene.
                        const bool single_fs_conserved =
                            (d.repaired_fs == 1 && d.masked_stops == 0 && d.stops_frame0 == 0 &&
                             obs_core < std::max<Scalar>(1.5, 2.0 * exp_core_pur) &&
                             bp.relax_k >= 0.75);
                        if (bp.has_frame_or_stop_disruption && !single_fs_conserved) {
                            node_verified_pseudo[bp.node_id] = 1;
                            bp.all_descendants_frame_disrupted = true;
                        }
                    }
                }
            }

            // Post-order propagation of clade-wide frame/stop disruption onto internal stem branches
            for (int32_t nid : work_tree.post_order) {
                if (nid < 0 || static_cast<size_t>(nid) >= work_tree.num_nodes()) continue;
                const auto& nd = work_tree.nodes[nid];
                if (nd.is_leaf || nd.children.empty()) continue;
                bool all_ch = true;
                for (int32_t ch : nd.children) {
                    if (ch < 0 || static_cast<size_t>(ch) >= node_verified_pseudo.size() || !node_verified_pseudo[ch]) {
                        all_ch = false;
                        break;
                    }
                }
                node_verified_pseudo[nid] = all_ch ? 1 : 0;
            }

            const size_t term_band = std::max<size_t>(10, (C * 15 + 99) / 100);
            for (size_t bi = 0; bi < B; ++bi) {
                auto& bp = res.branch_profiles[bi];
                const auto& invaded = branch_invaded[bi];
                if (!bp.is_leaf && bp.node_id >= 0 && static_cast<size_t>(bp.node_id) < node_verified_pseudo.size()) {
                    bp.all_descendants_frame_disrupted = (node_verified_pseudo[bp.node_id] != 0);
                    if (bp.all_descendants_frame_disrupted) {
                        bp.has_frame_or_stop_disruption = true;
                    }
                }

                const bool is_frame_pseudo =
                    (bp.is_leaf && bp.node_id >= 0 &&
                     static_cast<size_t>(bp.node_id) < node_verified_pseudo.size() &&
                     node_verified_pseudo[bp.node_id] != 0) ||
                    (!bp.is_leaf && bp.all_descendants_frame_disrupted);

                if (is_frame_pseudo) {
                    bp.constraint_anomaly_tier = "Verified_Pseudogene";
                    bp.lof_flagged = true;
                    res.branches_verified_pseudogene++;
                } else if (bp.lof_bayes_factor >= 25.0 &&
                           bp.lof_p_value * static_cast<Scalar>(std::max<size_t>(1, B)) <= 0.05 &&
                           invaded.size() >= 3) {
                    std::vector<size_t> inv_coords;
                    inv_coords.reserve(invaded.size());
                    for (const auto& iv : invaded) inv_coords.push_back(iv.second);
                    std::sort(inv_coords.begin(), inv_coords.end());

                    size_t max_in_30 = 0;
                    size_t left = 0;
                    for (size_t right = 0; right < inv_coords.size(); ++right) {
                        while (inv_coords[right] - inv_coords[left] > 30) {
                            left++;
                        }
                        max_in_30 = std::max(max_in_30, right - left + 1);
                    }
                    size_t term_cnt = 0;
                    for (size_t pos1 : inv_coords) {
                        if (pos1 <= term_band || (C >= term_band && pos1 >= C - term_band + 1)) {
                            term_cnt++;
                        }
                    }
                    const double span_frac = static_cast<double>(inv_coords.back() - inv_coords.front() + 1) /
                                             static_cast<double>(std::max<size_t>(1, C));
                    const double frac_30 = static_cast<double>(max_in_30) / static_cast<double>(inv_coords.size());
                    const double frac_term = static_cast<double>(term_cnt) / static_cast<double>(inv_coords.size());

                    if (frac_30 >= 0.70 || frac_term >= 0.70 || span_frac < 0.20) {
                        bp.constraint_anomaly_tier = "Localized_Core_Cluster_Suspect";
                        bp.lof_flagged = false;
                        res.branches_localized_assembly_alert++;
                    } else if (bp.relax_k < 0.85 ||
                               bp.core_nonsyn_Observed >= 3.0 * std::max<Scalar>(0.25, br_exp_core_pur[bi])) {
                        bp.constraint_anomaly_tier = "Dispersed_Core_Relaxation";
                        bp.lof_flagged = true;
                        res.branches_dispersed_core_relaxation++;
                    } else {
                        bp.constraint_anomaly_tier = "None";
                        bp.lof_flagged = false;
                    }
                } else {
                    bp.constraint_anomaly_tier = "None";
                    bp.lof_flagged = false;
                }
            }
            res.branches_loss_of_constraint = res.branches_verified_pseudogene + res.branches_dispersed_core_relaxation;
        }

        // 4C. 1D Spatial Segmentation & Synonymous Constraint Islands (Tier 1)
        {
            // 1. Penalized BIC 1D Change-Point Segmentation on 5-codon smoothed site-wise log(ω_c + 0.08) + gap fraction
            size_t L_min = std::min<size_t>(15, std::max<size_t>(1, C / 4));
            std::vector<Scalar> y_raw(C, 0.0), y_vec(C, 0.0);
            for (size_t c = 0; c < C; ++c) {
                Scalar eff_a = std::max<Scalar>(0.15, std::min<Scalar>(10.0, res.site_atlas[c].alpha));
                Scalar eff_b = std::min<Scalar>(10.0, res.site_atlas[c].beta_pervasive);
                Scalar w_c = eff_b / eff_a;
                y_raw[c] = std::log(std::clamp<Scalar>(w_c, 0.0, 5.0) + 0.08) + 1.5 * res.site_atlas[c].gap_fraction;
            }
            for (size_t c = 0; c < C; ++c) {
                if (C < 20) {
                    y_vec[c] = y_raw[c];
                } else {
                    size_t w_lo = (c >= 2) ? (c - 2) : 0;
                    size_t w_hi = std::min<size_t>(C - 1, c + 2);
                    Scalar s_val = 0.0;
                    for (size_t k = w_lo; k <= w_hi; ++k) s_val += y_raw[k];
                    y_vec[c] = s_val / static_cast<Scalar>(w_hi - w_lo + 1);
                }
            }

            // Prefix sums for O(1) segment variance evaluation
            std::vector<Scalar> pref_y(C + 1, 0.0), pref_y2(C + 1, 0.0);
            for (size_t c = 0; c < C; ++c) {
                pref_y[c + 1] = pref_y[c] + y_vec[c];
                pref_y2[c + 1] = pref_y2[c] + y_vec[c] * y_vec[c];
            }
            Scalar total_mean = pref_y[C] / std::max<Scalar>(1.0, static_cast<Scalar>(C));
            Scalar total_var = std::max<Scalar>(0.05, (pref_y2[C] / std::max<Scalar>(1.0, static_cast<Scalar>(C))) - total_mean * total_mean);
            Scalar bic_pen = 4.0 * total_var * std::log(static_cast<Scalar>(std::max<size_t>(2, C)));

            auto seg_rss = [&](size_t s, size_t e) -> Scalar {
                Scalar len = static_cast<Scalar>(e - s);
                Scalar sum1 = pref_y[e] - pref_y[s];
                Scalar sum2 = pref_y2[e] - pref_y2[s];
                return std::max<Scalar>(0.0, sum2 - (sum1 * sum1) / len);
            };

            std::vector<Scalar> dp(C + 1, 1e18);
            std::vector<size_t> prev_cut(C + 1, 0);
            dp[0] = -bic_pen; // First segment has no change-point penalty
            for (size_t e = L_min; e <= C; ++e) {
                for (size_t s = 0; s + L_min <= e; ++s) {
                    if (s > 0 && s < L_min) continue;
                    Scalar cost = dp[s] + seg_rss(s, e) + bic_pen;
                    if (cost < dp[e]) {
                        dp[e] = cost;
                        prev_cut[e] = s;
                    }
                }
            }

            std::vector<std::pair<size_t, size_t>> seg_bounds;
            size_t cur_e = C;
            while (cur_e > 0) {
                size_t s = prev_cut[cur_e];
                seg_bounds.push_back({s, cur_e - 1});
                if (s == 0) break;
                cur_e = s;
            }
            std::reverse(seg_bounds.begin(), seg_bounds.end());
            if (seg_bounds.empty() && C > 0) seg_bounds.push_back({0, C - 1});

            for (const auto& bnd : seg_bounds) {
                SpatialDomainSegment dom;
                dom.start_codon = bnd.first;
                dom.end_codon = bnd.second;
                Scalar len = static_cast<Scalar>(bnd.second - bnd.first + 1);
                Scalar sum_w = 0.0, sum_a = 0.0, sum_b = 0.0, sum_g = 0.0, sum_neff = 0.0;
                for (size_t c = bnd.first; c <= bnd.second; ++c) {
                    Scalar eff_a = std::max<Scalar>(0.15, std::min<Scalar>(10.0, res.site_atlas[c].alpha));
                    Scalar eff_b = std::min<Scalar>(10.0, res.site_atlas[c].beta_pervasive);
                    Scalar w_c = eff_b / eff_a;
                    sum_w += std::min<Scalar>(3.0, w_c);
                    sum_a += eff_a;
                    sum_b += eff_b;
                    sum_g += res.site_atlas[c].gap_fraction;
                    sum_neff += res.site_atlas[c].effective_aa_alphabet;
                }
                dom.mean_omega = sum_w / len;
                dom.mean_alpha = sum_a / len;
                dom.mean_beta = sum_b / len;
                dom.mean_gap_fraction = sum_g / len;
                dom.mean_n_eff = sum_neff / len;
                if (dom.mean_gap_fraction >= 0.25 || dom.mean_omega >= 0.90) {
                    dom.domain_type = "Hypervariable / IDR";
                } else if (dom.mean_omega <= 0.28) {
                    dom.domain_type = "Purifying Core";
                } else {
                    dom.domain_type = "Permissive / Surface";
                }
                for (size_t c = bnd.first; c <= bnd.second; ++c) {
                    res.site_atlas[c].spatial_domain = dom.domain_type;
                }
                res.spatial_domains.push_back(std::move(dom));
            }

            // 2. Synonymous Constraint Island Scan (dual-coding / RNA structure / splice enhancer detection)
            //    Combines Winsorized α_c (<= 5.0) depletion Z-score with exact Binomial silent-codon run test
            if (C >= 25) {
                std::vector<Scalar> win_alpha(C, 0.0);
                Scalar sum_a = 0.0, sum_a2 = 0.0;
                size_t total_silent = 0;
                for (size_t c = 0; c < C; ++c) {
                    win_alpha[c] = std::min<Scalar>(5.0, res.site_atlas[c].alpha);
                    sum_a += win_alpha[c];
                    sum_a2 += win_alpha[c] * win_alpha[c];
                    if (win_alpha[c] <= 0.15 && res.site_atlas[c].gap_fraction <= 0.25) total_silent++;
                }
                Scalar gene_mean_a = std::max<Scalar>(0.15, sum_a / static_cast<Scalar>(C));
                Scalar gene_sd_a = std::sqrt(std::max<Scalar>(0.04, (sum_a2 / static_cast<Scalar>(C)) - gene_mean_a * gene_mean_a));
                Scalar p_silent = std::clamp<Scalar>(static_cast<Scalar>(total_silent) / static_cast<Scalar>(C), 0.05, 0.90);

                auto binom_upper_tail = [](size_t k_obs, size_t n_tot, Scalar p0) -> Scalar {
                    if (k_obs == 0) return 1.0;
                    Scalar log_p = std::log(p0), log_q = std::log(1.0 - p0);
                    Scalar prob = 0.0;
                    for (size_t k = k_obs; k <= n_tot; ++k) {
                        Scalar lchoose = std::lgamma(static_cast<Scalar>(n_tot + 1)) -
                                         std::lgamma(static_cast<Scalar>(k + 1)) -
                                         std::lgamma(static_cast<Scalar>(n_tot - k + 1));
                        prob += std::exp(lchoose + static_cast<Scalar>(k) * log_p + static_cast<Scalar>(n_tot - k) * log_q);
                    }
                    return std::clamp<Scalar>(prob, 0.0, 1.0);
                };

                size_t win_len = std::min<size_t>(11, C / 3);
                std::vector<bool> used_in_island(C, false);
                for (size_t s = 0; s + win_len <= C; ++s) {
                    if (used_in_island[s]) continue;
                    // Find best contiguous extension [s, e] up to length 24 that minimizes p_isl
                    size_t best_e = s + win_len - 1;
                    Scalar best_p = 1.0, best_z = 0.0, best_mean_a = gene_mean_a;
                    for (size_t e = s + win_len - 1; e < std::min<size_t>(C, s + 24); ++e) {
                        size_t span = e - s + 1;
                        Scalar w_sum = 0.0, g_sum = 0.0;
                        size_t k_silent = 0;
                        for (size_t c = s; c <= e; ++c) {
                            w_sum += win_alpha[c];
                            g_sum += res.site_atlas[c].gap_fraction;
                            if (win_alpha[c] <= 0.15) k_silent++;
                        }
                        Scalar w_mean = w_sum / static_cast<Scalar>(span);
                        Scalar g_mean = g_sum / static_cast<Scalar>(span);
                        if (g_mean > 0.20 || w_mean > 0.35 * gene_mean_a) continue;

                        Scalar z_dep = (gene_mean_a - w_mean) / (gene_sd_a / std::sqrt(static_cast<Scalar>(span)));
                        Scalar p_norm = 0.5 * std::erfc(z_dep / std::sqrt(2.0));
                        Scalar p_bin = binom_upper_tail(k_silent, span, p_silent);
                        Scalar p_cand = std::min(p_norm, p_bin);
                        if (p_cand < best_p) {
                            best_p = p_cand;
                            best_e = e;
                            best_mean_a = w_mean;
                            best_z = std::max(z_dep, std::sqrt(std::max<Scalar>(0.0, -2.0 * std::log(std::max<Scalar>(1e-16, p_cand)))));
                        }
                    }
                    Scalar adj_p = std::min<Scalar>(1.0, best_p * static_cast<Scalar>(std::max<size_t>(1, C / 12)));
                    if (best_p <= 0.010 && adj_p <= 0.12) {
                        SynonymousConstraintIsland isl;
                        isl.start_codon = s;
                        isl.end_codon = best_e;
                        isl.mean_alpha = best_mean_a;
                        isl.gene_mean_alpha = gene_mean_a;
                        isl.suppression_ratio = best_mean_a / gene_mean_a;
                        isl.z_score = best_z;
                        isl.p_value = adj_p;
                        res.synonymous_islands.push_back(isl);
                        for (size_t k = s; k <= best_e; ++k) {
                            used_in_island[k] = true;
                            res.site_atlas[k].in_synonymous_island = true;
                        }
                        s = best_e;
                    }
                }
            }

            // 4D-2: Auto-adjudicate every detected SynonymousConstraintIsland via exact 64x64 Dual-Frame vs Cis-RNA CTMC
            if (!res.synonymous_islands.empty() && N >= 3 && C >= 15) {
                try {
                    std::vector<std::tuple<size_t, size_t, std::string>> isl_windows;
                    isl_windows.reserve(res.synonymous_islands.size());
                    for (const auto& isl : res.synonymous_islands) {
                        isl_windows.emplace_back(isl.start_codon, isl.end_codon, "dS_island");
                    }
                    DualFrameSettings dfs;
                    dfs.include_antisense = settings.include_antisense_frames;
                    dfs.auto_discover_windows = false;
                    dfs.quiet = true;
                    GTRParameters pre_gtr;
                    pre_gtr.theta_AC = mg_params.theta_AC;
                    pre_gtr.theta_AT = mg_params.theta_AT;
                    pre_gtr.theta_CG = mg_params.theta_CG;
                    pre_gtr.theta_CT = mg_params.theta_CT;
                    pre_gtr.theta_GT = mg_params.theta_GT;
                    dfs.prefit_gtr = pre_gtr;
                    dfs.prefit_global_omega = mg_params.beta;
                    Tree df_tree = work_tree;
                    df_tree.bridges.clear();
                    auto df_res = DualFrameAnalyzer::run_from_alignment(aln, df_tree, dfs, isl_windows);
                    const size_t n_match = std::min(res.synonymous_islands.size(), df_res.windows.size());
                    for (size_t i = 0; i < n_match; ++i) {
                        auto& isl = res.synonymous_islands[i];
                        const auto& wr = df_res.windows[i];
                        isl.mechanism_call = wr.call;
                        isl.best_alt_frame = wr.best_alt_frame;
                        isl.rho_rna = wr.rho_rna;
                        isl.omega_alt = wr.omega_alt;
                        isl.alt_stop_free_fraction = wr.alt_stop_free_fraction;
                        isl.dll_rna_vs_f0 = wr.ll_rna - wr.ll_f0;
                        isl.dll_dual_vs_rna = wr.dll_dual_minus_rna;
                        isl.dll_dual_vs_stopfree = wr.ll_dual - wr.ll_stopfree;
                    }
                } catch (const std::exception& e) {
                    if (!settings.quiet) {
                        std::cerr << "[WALRUS] Dual-frame island adjudication skipped: " << e.what() << "\n";
                    }
                }
            }

            // 4A: Domain-partitioned RELAX heterogeneity test when a macro-regime contrast is triggered
            if (res.clade_macro_regime.triggered &&
                res.clade_macro_regime.num_test_branches > 0 &&
                res.clade_macro_regime.num_reference_branches > 0) {
                std::string eff_dom_spec = settings.domains_spec;
                if (eff_dom_spec.empty() && res.spatial_domains.size() >= 2 && C >= 30) {
                    std::ostringstream ds;
                    for (size_t di = 0; di < res.spatial_domains.size(); ++di) {
                        if (di > 0) ds << ",";
                        ds << "Domain_" << (di + 1) << ":"
                           << (res.spatial_domains[di].start_codon + 1) << "-"
                           << (res.spatial_domains[di].end_codon + 1);
                    }
                    eff_dom_spec = ds.str();
                }
                if (!eff_dom_spec.empty()) {
                    try {
                        Tree relax_tree = work_tree;
                        relax_tree.bridges.clear();
                        for (size_t nid = 0; nid < relax_tree.num_nodes(); ++nid) {
                            relax_tree.nodes[nid].model_tag.clear();
                        }
                        for (size_t bi = 0; bi < B; ++bi) {
                            int32_t bid = active_branches[bi];
                            const std::string& mr = res.branch_profiles[bi].macro_regime;
                            bool is_ref = (mr == "Reference" || mr == res.clade_macro_regime.reference_regime_label);
                            bool is_tst = !is_ref && mr != "Unlabeled" && mr != "Homogeneous";
                            if (bid >= 0 && static_cast<size_t>(bid) < relax_tree.num_nodes()) {
                                relax_tree.nodes[bid].model_tag = is_tst ? "FG" : (is_ref ? "BG" : "");
                            }
                        }
                        RELAXSettings rset;
                        rset.p_value_threshold = settings.p_value_threshold;
                        rset.test_branch_regex = "FG";
                        rset.reference_branch_regex = "BG";
                        rset.domains_spec = eff_dom_spec;
                        rset.domains_only = false;
                        rset.verbose = false;
                        std::vector<Scalar> fixed_bl(relax_tree.num_nodes(), 0.0);
                        for (size_t nid = 0; nid < relax_tree.num_nodes(); ++nid) {
                            fixed_bl[nid] = (static_cast<int32_t>(nid) == relax_tree.root_id)
                                ? 0.0 : std::max<Scalar>(1e-6, relax_tree.nodes[nid].branch_length);
                        }
                        RELAXAnalyzer ran(relax_tree, aln, rset);
                        Scalar w1 = std::clamp<Scalar>(res.gene_wide.omega_classes[1], 1e-3, 0.94);
                        Scalar w0 = std::min<Scalar>(w1, std::clamp<Scalar>(res.gene_wide.omega_classes[0], 1e-4, 0.85));
                        Scalar w2 = std::max<Scalar>(1.05, res.gene_wide.omega_classes[2]);
                        std::vector<Scalar> init_om_r = {w0, w1, w2};
                        std::vector<Scalar> init_wt_r = {
                            res.gene_wide.omega_weights[0],
                            res.gene_wide.omega_weights[1],
                            res.gene_wide.omega_weights[2]
                        };
                        Scalar init_k = std::clamp<Scalar>(res.clade_macro_regime.clade_relax_k, 0.05, 10.0);
                        auto da = ran.run_domain_analysis(fixed_bl, mg_params, init_om_r, init_wt_r, init_om_r, init_wt_r, init_k);
                        res.clade_macro_regime.domain_relax_enabled = da.enabled;
                        res.clade_macro_regime.domain_omega_mode = da.omega_mode;
                        res.clade_macro_regime.domain_heterogeneity_lrt = da.heterogeneity_lrt;
                        res.clade_macro_regime.domain_heterogeneity_p_value = da.heterogeneity_p_value;
                        res.clade_macro_regime.domains_decoupled = da.domains_decoupled;
                        res.clade_macro_regime.domain_fits = std::move(da.domains);
                    } catch (const std::exception& e) {
                        if (!settings.domains_spec.empty()) {
                            throw;
                        }
                        if (!settings.quiet) {
                            std::cerr << "[WALRUS] Auto-domain RELAX skipped: " << e.what() << "\n";
                        }
                    }
                }
            }
        }

        // ---------------------------------------------------------------------
        // Decision 6: Multiple Testing Control (BH q-values per test family +
        //             Clean Single-Pass Directional Diversifying Simes + Priority Hierarchy)
        // ---------------------------------------------------------------------
        {
            std::vector<Scalar> p_fel(C), p_dfel(C), p_meme(C), p_cfel(C), p_exch(C);
            std::vector<Scalar> p_rate_simes(C, 1.0), p_div_simes(C, 1.0), p_purifying(C, 1.0);
            for (size_t c = 0; c < C; ++c) {
                const auto& s = res.site_atlas[c];
                p_fel[c] = s.fel_p_value;
                p_dfel[c] = s.dfel_p_value;
                p_meme[c] = s.meme_p_value;
                p_cfel[c] = s.contrast_fel_p_value;
                p_exch[c] = s.exchangeability_p_value;
            }

            auto q_fel = compute_bh_q_values(p_fel);
            auto q_dfel = compute_bh_q_values(p_dfel);
            auto q_meme = compute_bh_q_values(p_meme);
            auto q_cfel = compute_bh_q_values(p_cfel);
            auto q_exch = compute_bh_q_values(p_exch);

            for (size_t c = 0; c < C; ++c) {
                auto& s = res.site_atlas[c];
                s.fel_bh_q = q_fel[c];
                s.dfel_bh_q = q_dfel[c];
                s.meme_bh_q = q_meme[c];
                s.contrast_fel_bh_q = q_cfel[c];
                s.exchangeability_bh_q = q_exch[c];

                const bool is_oligo_bal = (s.toggle_regime == "oligo_balancing" && s.column_homology_posterior >= 0.50);
                // Require exchangeability_p_value <= 0.05 and exchangeability_bh_q <= fdr_threshold for non-TOGGLE calls
                if (!is_oligo_bal &&
                    (s.exchangeability_mode.rfind("Constrained Toggle", 0) == 0 ||
                     s.exchangeability_p_value > 0.05 ||
                     s.exchangeability_bh_q > settings.fdr_threshold)) {
                    s.key_property_driver.clear();
                }

                if (s.rigid_alignment_artifact_eliminated) {
                    p_rate_simes[c] = 1.0;
                    p_div_simes[c] = 1.0;
                    p_purifying[c] = 1.0;
                } else {
                    const Scalar active_perv_p = res.directional_drift_active ? s.dfel_p_value : s.fel_p_value;
                    const bool is_purifying_dir = (s.alpha > s.beta_pervasive);
                    const Scalar p1_rate_div = (s.beta_pervasive > s.alpha) ? active_perv_p : Scalar(1.0);
                    const Scalar p2_epi_div = (s.beta_plus > s.meme_alpha) ? s.meme_p_value : Scalar(1.0);
                    p_rate_simes[c] = compute_simes_p_value({p1_rate_div, p2_epi_div});

                    Scalar p3_exch_div = 1.0;
                    if (is_oligo_bal) {
                        p3_exch_div = std::min(s.toggle_p_joint, s.exchangeability_p_value);
                    } else if (!is_purifying_dir && s.exchangeability_mode.rfind("Constrained Toggle", 0) != 0) {
                        p3_exch_div = s.exchangeability_p_value;
                    }

                    if (res.clade_macro_regime.triggered) {
                        Scalar max_reg_beta = std::max(s.beta_test, s.beta_reference);
                        if (!s.regime_betas.empty()) {
                            max_reg_beta = -1.0;
                            for (const auto& [r_name, r_beta] : s.regime_betas) {
                                (void)r_name;
                                if (std::isfinite(r_beta) && r_beta > max_reg_beta) max_reg_beta = r_beta;
                            }
                            if (max_reg_beta < 0.0) max_reg_beta = std::max(s.beta_test, s.beta_reference);
                        }
                        const Scalar p4_cfel = (max_reg_beta > s.alpha) ? s.contrast_fel_p_value : Scalar(1.0);
                        p_div_simes[c] = compute_simes_p_value({p1_rate_div, p2_epi_div, p3_exch_div, p4_cfel});
                    } else {
                        p_div_simes[c] = compute_simes_p_value({p1_rate_div, p2_epi_div, p3_exch_div});
                    }
                    p_purifying[c] = is_purifying_dir ? active_perv_p : Scalar(1.0);
                }
                s.simes_omnibus_div_p = p_div_simes[c];
            }

            auto q_rate_simes = compute_bh_q_values(p_rate_simes);
            auto q_div_simes = compute_bh_q_values(p_div_simes);
            auto q_purifying = compute_bh_q_values(p_purifying);

            for (size_t c = 0; c < C; ++c) {
                auto& entry = res.site_atlas[c];
                entry.rate_simes_bh_q = q_rate_simes[c];
                entry.simes_omnibus_div_q = q_div_simes[c];
                entry.purifying_p_value = p_purifying[c];
                entry.purifying_bh_q = q_purifying[c];
                entry.fdr_significant = false;
                entry.fdr_family = "none";

                const Scalar perv_p = res.directional_drift_active ? entry.dfel_p_value : entry.fel_p_value;
                const bool not_artifact = !entry.rigid_alignment_artifact_eliminated;
                const bool is_perv_pos = not_artifact && (perv_p <= settings.p_value_threshold && entry.beta_pervasive > entry.alpha);
                const bool is_perv_neg = not_artifact && (perv_p <= settings.p_value_threshold && entry.beta_pervasive < entry.alpha);
                const bool is_epi_pos = not_artifact && (entry.meme_p_value <= settings.p_value_threshold && entry.beta_plus > entry.meme_alpha);
                const bool is_cfel = not_artifact && res.clade_macro_regime.triggered &&
                                     std::isfinite(entry.contrast_fel_p_value) && (entry.contrast_fel_p_value <= 0.05);
                const bool is_exch = not_artifact && !entry.key_property_driver.empty();
                const bool is_oligo_bal = not_artifact && (entry.toggle_regime == "oligo_balancing" && entry.column_homology_posterior >= 0.50);

                entry.expected_neutral_nonsyn =
                    0.75 * total_tree_subs * std::max<Scalar>(0.0, 1.0 - entry.gap_fraction);
                char first_aa = 0;
                size_t distinct_obs_aa = 0;
                for (size_t t = 0; t < N; ++t) {
                    int8_t cod = aln.sequences[t].codons[c];
                    if (cod >= 0 && cod < S) {
                        char aa = gcode.sense_codon_aa[cod];
                        if (distinct_obs_aa == 0) {
                            first_aa = aa;
                            distinct_obs_aa = 1;
                        } else if (aa != first_aa) {
                            distinct_obs_aa = 2;
                            break;
                        }
                    }
                }
                entry.invariant_aa_zero_ds =
                    (distinct_obs_aa <= 1 && entry.beta_pervasive <= 1e-4 && entry.alpha <= 1e-4);

                if (is_oligo_bal && !is_cfel) {
                    entry.classification = "Oligo-Allelic Balancing";
                    res.sites_oligo_balancing++;
                    if (is_perv_pos) res.sites_pervasive_diversifying++;
                    if (is_epi_pos) res.sites_episodic_diversifying++;
                } else if (is_perv_pos && is_epi_pos) {
                    entry.classification = "Pervasive + Episodic Diversifying";
                    res.sites_pervasive_diversifying++;
                    res.sites_episodic_diversifying++;
                } else if (is_epi_pos) {
                    entry.classification = "Episodic Diversifying";
                    res.sites_episodic_diversifying++;
                } else if (is_perv_pos) {
                    entry.classification = "Pervasive Diversifying";
                    res.sites_pervasive_diversifying++;
                } else if (is_cfel) {
                    entry.classification = "Regime-Specific Shift";
                    res.sites_regime_differential++;
                } else if (is_perv_neg) {
                    entry.classification = is_exch ? "Purifying (Toggle/Convergent)" : "Pervasive Purifying";
                } else if (is_exch) {
                    entry.classification = "Toggle / Convergent";
                } else if (entry.beta_pervasive <= 1e-4 && entry.alpha <= 1e-4) {
                    if (entry.in_synonymous_island) {
                        entry.classification = "Invariant (Synonymous Island)";
                    } else if (entry.invariant_aa_zero_ds && entry.expected_neutral_nonsyn >= 3.0) {
                        entry.classification = "Invariant (dS-Suppressed)";
                    } else {
                        entry.classification = "Invariant";
                    }
                } else {
                    entry.classification = "Neutral";
                }
                if (is_perv_neg) res.sites_pervasive_purifying++;
                if (is_oligo_bal && is_cfel) {
                    res.sites_oligo_balancing++;
                }

                if (not_artifact) {
                    if (entry.simes_omnibus_div_q <= settings.fdr_threshold) {
                        entry.fdr_significant = true;
                        entry.fdr_family = "diversifying";
                        res.sites_simes_diversifying++;
                        res.sites_simes_fdr_significant++;
                    } else if (q_purifying[c] <= settings.fdr_threshold && entry.alpha > entry.beta_pervasive) {
                        entry.fdr_significant = true;
                        entry.fdr_family = "purifying";
                        res.sites_simes_purifying++;
                        res.sites_simes_fdr_significant++;
                    }
                }

                // Backward-compatible omnibus field: always expose purifying p/q when fdr_family == "purifying"
                if (entry.fdr_family == "purifying" ||
                    (is_perv_neg && !is_perv_pos && !is_epi_pos && !is_oligo_bal &&
                     entry.simes_omnibus_div_q > settings.fdr_threshold)) {
                    entry.simes_omnibus_p = p_purifying[c];
                    entry.simes_omnibus_q = q_purifying[c];
                } else {
                    entry.simes_omnibus_p = entry.simes_omnibus_div_p;
                    entry.simes_omnibus_q = entry.simes_omnibus_div_q;
                }

                if (is_exch || is_oligo_bal) res.sites_property_constrained_or_shifting++;
                if (is_cfel && entry.classification != "Regime-Specific Shift") {
                    res.sites_regime_differential++;
                }
            }
            if (res.clade_macro_regime.triggered) {
                res.clade_macro_regime.contrast_fel_differing_sites = res.sites_regime_differential;
            }
        }

        // 4D. Tier 2 Triggered CpG / APOBEC Mutational Context Forensics & Tier 3 Opt-In Coevolution
        {
            size_t total_cpg_sites = 0;
            size_t selected_sites_count = 0;
            size_t selected_cpg_apobec_count = 0;

            for (size_t c = 0; c < C; ++c) {
                auto& entry = res.site_atlas[c];
                size_t cpg_taxa = 0, apobec_taxa = 0, valid_t = 0;
                for (size_t t = 0; t < N; ++t) {
                    int8_t cod = aln.sequences[t].codons[c];
                    if (cod < 0 || cod >= S) continue;
                    if (3 * c + 3 > aln.sequences[t].raw_seq.size()) continue;
                    valid_t++;
                    std::string triplet = aln.sequences[t].raw_seq.substr(3 * c, 3);
                    for (char& ch : triplet) ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
                    bool has_cpg = (triplet.substr(0, 2) == "CG" || triplet.substr(1, 2) == "CG");
                    if (!has_cpg && c + 1 < C && 3 * (c + 1) + 1 <= aln.sequences[t].raw_seq.size()) {
                        char next_b0 = static_cast<char>(std::toupper(static_cast<unsigned char>(aln.sequences[t].raw_seq[3 * (c + 1)])));
                        if (triplet[2] == 'C' && next_b0 == 'G') {
                            has_cpg = true;
                        }
                    }
                    if (has_cpg) cpg_taxa++;
                    if (triplet.substr(0, 2) == "TC" || triplet.substr(1, 2) == "TC" ||
                        triplet.substr(0, 2) == "GA" || triplet.substr(1, 2) == "GA") {
                        apobec_taxa++;
                    }
                }
                bool is_cpg_hotspot = (valid_t > 0 && static_cast<Scalar>(cpg_taxa) / static_cast<Scalar>(valid_t) >= 0.20);
                bool is_apobec_hotspot = (valid_t > 0 && static_cast<Scalar>(apobec_taxa) / static_cast<Scalar>(valid_t) >= 0.35);
                if (is_cpg_hotspot) total_cpg_sites++;

                bool is_pos_selected = (entry.classification.find("Diversifying") != std::string::npos);
                if (is_pos_selected) {
                    selected_sites_count++;
                    if (is_cpg_hotspot) {
                        entry.cpg_hypermutable_context = true;
                        selected_cpg_apobec_count++;
                        res.mutational_context_alert.cpg_driven_selected_sites++;
                        res.mutational_context_alert.flagged_cpg_sites.push_back(c + 1);
                    } else if (is_apobec_hotspot && entry.pair_concentration >= 0.65) {
                        entry.apobec_motif_context = true;
                        selected_cpg_apobec_count++;
                        res.mutational_context_alert.apobec_driven_selected_sites++;
                        res.mutational_context_alert.flagged_apobec_sites.push_back(c + 1);
                    }
                }
            }

            res.mutational_context_alert.num_selected_sites_evaluated = selected_sites_count;
            if (selected_sites_count > 0 && selected_cpg_apobec_count >= 2) {
                Scalar bg_p = std::clamp<Scalar>(static_cast<Scalar>(total_cpg_sites) / static_cast<Scalar>(std::max<size_t>(1, C)), 0.05, 0.85);
                Scalar obs_frac = static_cast<Scalar>(selected_cpg_apobec_count) / static_cast<Scalar>(selected_sites_count);
                Scalar n_sel = static_cast<Scalar>(selected_sites_count);
                Scalar k_sel = static_cast<Scalar>(selected_cpg_apobec_count);
                Scalar enrich = obs_frac / bg_p;
                Scalar g_stat = 0.0;
                if (obs_frac > bg_p) {
                    g_stat = 2.0 * (k_sel * std::log(obs_frac / bg_p)
                           + std::max<Scalar>(0.0, n_sel - k_sel) * std::log(std::max<Scalar>(1e-9, (1.0 - obs_frac) / (1.0 - bg_p))));
                }
                Scalar p_enr = (g_stat <= 1e-6) ? 1.0 : stats::chi2_p_value(g_stat, 1.0);
                res.mutational_context_alert.cpg_enrichment_fold = enrich;
                res.mutational_context_alert.cpg_fisher_p = p_enr;
                if (p_enr <= 0.05 || (selected_cpg_apobec_count >= 2 && obs_frac >= 0.50)) {
                    res.mutational_context_alert.triggered = true;
                    std::ostringstream msg;
                    msg << selected_cpg_apobec_count << " of " << selected_sites_count
                        << " positively selected sites (" << std::fixed << std::setprecision(0) << (obs_frac * 100.0)
                        << "%) occur at hypermutable CpG/deamination dinucleotides (" << std::setprecision(1)
                        << enrich << "x enrichment, p = " << std::setprecision(4) << p_enr
                        << "). Inspect for mutational hotspot confounding.";
                    res.mutational_context_alert.alert_summary = msg.str();
                }
            }

            // Tier 3 (Opt-In via --coevolution): Epistatic Co-Substitution Pairs
            // Exclude stop-free localized core-cluster branches (assembly/exon-annotation suspects)
            // so localized stretches of spurious nonsynonymous diffs do not induce false epistatic pairs.
            std::vector<size_t> coev_br_idx;
            coev_br_idx.reserve(B);
            for (size_t bi = 0; bi < B; ++bi) {
                if (res.branch_profiles[bi].constraint_anomaly_tier != "Localized_Core_Cluster_Suspect") {
                    coev_br_idx.push_back(bi);
                }
            }
            const size_t B_coev = coev_br_idx.size();
            if (settings.enable_coevolution && C >= 2 && B_coev >= 6) {
                // Empirical branch amino-acid substitution load w_b across all C codons
                Vector br_load(B_coev);
                for (size_t kbi = 0; kbi < B_coev; ++kbi) {
                    size_t bi = coev_br_idx[kbi];
                    Scalar s_b = 0.25 * std::max<Scalar>(1e-4, res.branch_profiles[bi].branch_length_subs);
                    for (size_t c = 0; c < C; ++c) {
                        s_b += site_branch_aa_diff[c][bi];
                    }
                    br_load(static_cast<Eigen::Index>(kbi)) = std::max<Scalar>(1e-4, s_b);
                }
                Scalar total_load = std::max<Scalar>(1e-9, br_load.sum());
                Vector w_br = br_load / total_load;
                Scalar bl_norm2 = std::max<Scalar>(1e-12, br_load.squaredNorm());
                Scalar b_simpson = 1.0 / std::max<Scalar>(1e-6, w_br.squaredNorm());

                std::vector<size_t> active_sites;
                std::vector<Scalar> site_m_subs;
                std::vector<size_t> site_n_br;
                for (size_t c = 0; c < C; ++c) {
                    if (res.site_atlas[c].gap_fraction > 0.30) continue;
                    Scalar m_c = 0.0;
                    size_t n_br_c = 0;
                    for (size_t kbi = 0; kbi < B_coev; ++kbi) {
                        size_t bi = coev_br_idx[kbi];
                        m_c += site_branch_aa_diff[c][bi];
                        if (site_branch_aa_diff[c][bi] >= 0.45) n_br_c++;
                    }
                    if (n_br_c >= 2 && m_c >= 1.1) {
                        active_sites.push_back(c);
                        site_m_subs.push_back(m_c);
                        site_n_br.push_back(n_br_c);
                    }
                }

                const size_t n_act = active_sites.size();
                const size_t n_mask_words = (B_coev + 63) / 64;
                Matrix U_norm = Matrix::Zero(static_cast<Eigen::Index>(B_coev), static_cast<Eigen::Index>(n_act));
                std::vector<Scalar> u_norms(n_act, 0.0);
                std::vector<uint64_t> co_masks(n_act * n_mask_words, 0ULL);

                #ifdef _OPENMP
                #pragma omp parallel for schedule(static)
                #endif
                for (size_t idx = 0; idx < n_act; ++idx) {
                    size_t c = active_sites[idx];
                    Vector u(B_coev);
                    uint64_t* m_row = &co_masks[idx * n_mask_words];
                    for (size_t kbi = 0; kbi < B_coev; ++kbi) {
                        size_t bi = coev_br_idx[kbi];
                        Scalar p_val = site_branch_aa_diff[c][bi];
                        u(static_cast<Eigen::Index>(kbi)) = p_val;
                        if (p_val >= 0.45) {
                            m_row[kbi >> 6] |= (1ULL << (kbi & 63));
                        }
                    }
                    Vector u_proj = u - (u.dot(br_load) / bl_norm2) * br_load;
                    u_proj.array() -= u_proj.mean();
                    Scalar nrm = u_proj.norm();
                    u_norms[idx] = nrm;
                    if (nrm > 1e-6) {
                        U_norm.col(static_cast<Eigen::Index>(idx)) = u_proj / nrm;
                    }
                }

                auto log_choose = [](int n_val, int k_val) -> Scalar {
                    if (k_val < 0 || k_val > n_val) return -1e30;
                    return static_cast<Scalar>(
                        std::lgamma(n_val + 1.0) - std::lgamma(k_val + 1.0) - std::lgamma(n_val - k_val + 1.0)
                    );
                };

                std::vector<std::vector<CoevolutionSitePair>> row_pairs(n_act);
                size_t total_pairs_screened = 0;
                constexpr size_t TILE_ACT = 1024;

                for (size_t tile_i = 0; tile_i < n_act; tile_i += TILE_ACT) {
                    const size_t blk_i = std::min(TILE_ACT, n_act - tile_i);
                    const size_t rem_j = n_act - tile_i;
                    // Tiled BLAS GEMM computes pairwise cosine correlations for rows [tile_i, tile_i + blk_i)
                    // against columns [tile_i, n_act), bounding correlation scratch even for large alignments.
                    Matrix R_tile = U_norm.middleCols(static_cast<Eigen::Index>(tile_i), static_cast<Eigen::Index>(blk_i)).transpose()
                                  * U_norm.rightCols(static_cast<Eigen::Index>(rem_j));

                    #ifdef _OPENMP
                    #pragma omp parallel for reduction(+:total_pairs_screened) schedule(dynamic, 8)
                    #endif
                    for (size_t li = 0; li < blk_i; ++li) {
                        const size_t i = tile_i + li;
                        if (u_norms[i] <= 1e-6) continue;
                        const size_t c1 = active_sites[i];
                        const uint64_t* mask_i = &co_masks[i * n_mask_words];

                        for (size_t j = i + 1; j < n_act; ++j) {
                            if (u_norms[j] <= 1e-6) continue;
                            const size_t c2 = active_sites[j];
                            if (c2 <= c1 + 2) continue; // Skip immediate neighbor MNMs
                            total_pairs_screened++;

                            const Scalar r_cos = R_tile(static_cast<Eigen::Index>(li), static_cast<Eigen::Index>(j - tile_i));
                            if (r_cos <= 0.45) continue;

                            const uint64_t* mask_j = &co_masks[j * n_mask_words];
                            size_t n_co_branches = 0;
                            for (size_t w = 0; w < n_mask_words; ++w) {
                                n_co_branches += static_cast<size_t>(std::popcount(mask_i[w] & mask_j[w]));
                            }
                            if (n_co_branches < 2) continue;

                            Scalar shared_br = 0.0;
                            Scalar sum_w_co = 0.0;
                            std::string top_br_str;
                            for (size_t w = 0; w < n_mask_words; ++w) {
                                uint64_t both = mask_i[w] & mask_j[w];
                                while (both) {
                                    unsigned bit = static_cast<unsigned>(std::countr_zero(both));
                                    size_t kbi = (w << 6) + bit;
                                    size_t bi = coev_br_idx[kbi];
                                    Scalar p1 = site_branch_aa_diff[c1][bi];
                                    Scalar p2 = site_branch_aa_diff[c2][bi];
                                    shared_br += std::min<Scalar>(1.0, std::min(p1, p2));
                                    sum_w_co += w_br(static_cast<Eigen::Index>(kbi));
                                    if (top_br_str.size() < 48) {
                                        if (!top_br_str.empty()) top_br_str += ",";
                                        top_br_str += res.branch_profiles[bi].branch_name;
                                    }
                                    both &= (both - 1ULL);
                                }
                            }
                            if (shared_br < 1.10) continue;

                            int n1 = static_cast<int>(site_n_br[i]);
                            int n2 = static_cast<int>(site_n_br[j]);
                            int k_co = static_cast<int>(n_co_branches);
                            Scalar exp_shared = 0.0;
                            for (size_t kbi = 0; kbi < B_coev; ++kbi) {
                                Scalar w_kbi = w_br(static_cast<Eigen::Index>(kbi));
                                Scalar pi1 = std::min<Scalar>(1.0, static_cast<Scalar>(n1) * w_kbi);
                                Scalar pi2 = std::min<Scalar>(1.0, static_cast<Scalar>(n2) * w_kbi);
                                exp_shared += pi1 * pi2;
                            }
                            exp_shared = std::max<Scalar>(0.02, exp_shared);
                            if (static_cast<Scalar>(k_co) <= 1.5 * exp_shared) continue;

                            Scalar mean_w_co = sum_w_co / static_cast<Scalar>(k_co);
                            Scalar eff_pool_f = 0.5 * (1.0 / std::max<Scalar>(1e-4, mean_w_co)) + 0.5 * b_simpson;
                            int b_pool = std::clamp<int>(
                                static_cast<int>(std::round(eff_pool_f)),
                                std::max(n1, n2) + (n1 + n2 - k_co > static_cast<int>(B_coev) ? 0 : 2),
                                static_cast<int>(B_coev) + 4
                            );
                            b_pool = std::max(b_pool, n1 + n2 - k_co);
                            Scalar denom_lc = log_choose(b_pool, n2);
                            Scalar p_hyper = 0.0;
                            for (int x = k_co; x <= std::min(n1, n2); ++x) {
                                if (b_pool - n1 < n2 - x) continue;
                                Scalar lp = log_choose(n1, x) + log_choose(b_pool - n1, n2 - x) - denom_lc;
                                p_hyper += std::exp(std::clamp<Scalar>(lp, -80.0, 0.0));
                            }
                            p_hyper = std::clamp<Scalar>(p_hyper, 1e-15, 1.0);

                            Scalar df_eff = std::clamp<Scalar>(b_simpson - 2.0, 4.0, std::max<Scalar>(4.0, static_cast<Scalar>(B_coev) - 3.0));
                            Scalar r_eff = std::min<Scalar>(0.95, r_cos * (shared_br / (shared_br + 0.35)));
                            Scalar t_stat = r_eff * std::sqrt(df_eff / std::max<Scalar>(1e-4, 1.0 - r_eff * r_eff));
                            Scalar p_corr = std::clamp<Scalar>(stats::chi2_p_value(t_stat * t_stat, 1.0), 1e-15, 1.0);

                            Scalar p_val = std::clamp<Scalar>(std::sqrt(p_hyper * p_corr), 1e-15, 1.0);
                            if (p_val <= 0.02) {
                                CoevolutionSitePair cp;
                                cp.site_i = c1;
                                cp.site_j = c2;
                                cp.shared_branches = static_cast<Scalar>(n_co_branches);
                                cp.expected_shared = exp_shared;
                                cp.cosine_similarity = r_cos;
                                cp.p_value = p_val;
                                cp.top_co_mutating_branches = top_br_str;
                                row_pairs[i].push_back(std::move(cp));
                            }
                        }
                    }
                }

                std::vector<CoevolutionSitePair> raw_pairs;
                for (auto& rp : row_pairs) {
                    for (auto& cp : rp) raw_pairs.push_back(std::move(cp));
                }
                if (!raw_pairs.empty()) {
                    std::sort(raw_pairs.begin(), raw_pairs.end(), [](const auto& a, const auto& b) {
                        return a.p_value < b.p_value;
                    });
                    const Scalar m_tot = static_cast<Scalar>(std::max<size_t>(total_pairs_screened, raw_pairs.size()));
                    for (size_t k = 0; k < raw_pairs.size(); ++k) {
                        raw_pairs[k].bh_q_value = std::min<Scalar>(
                            1.0,
                            (raw_pairs[k].p_value * m_tot) / static_cast<Scalar>(k + 1)
                        );
                    }
                    for (size_t k = raw_pairs.size() - 1; k > 0; --k) {
                        raw_pairs[k - 1].bh_q_value = std::min(raw_pairs[k - 1].bh_q_value, raw_pairs[k].bh_q_value);
                    }
                    std::vector<CoevolutionSitePair> passing_pairs;
                    passing_pairs.reserve(raw_pairs.size());
                    for (const auto& rp : raw_pairs) {
                        if (rp.bh_q_value <= 0.20 && rp.p_value <= 0.01) {
                            res.coevolution_pairs_total_q20++;
                            if (rp.bh_q_value <= 0.10) {
                                res.coevolution_pairs_total_q10++;
                            }
                            passing_pairs.push_back(rp);
                        }
                    }
                    const size_t emit_limit = (settings.max_coev_pairs > 0)
                        ? std::min<size_t>(settings.max_coev_pairs, passing_pairs.size())
                        : passing_pairs.size();
                    res.coevolution_pairs.assign(
                        passing_pairs.begin(),
                        passing_pairs.begin() + static_cast<std::ptrdiff_t>(emit_limit));
                }
            }
        }

        for (const auto& bp : res.branch_profiles) {
            if (std::isfinite(bp.absrel_p_value) && bp.absrel_p_value <= 0.05) res.branches_episodic_diversifying++;
            if (std::isfinite(bp.absrel_holm_p) && bp.absrel_holm_p <= 0.05) res.branches_episodic_diversifying_holm++;
            if (bp.relax_call == "Intensified") res.branches_intensified++;
            if (bp.relax_call == "Relaxed") res.branches_relaxed++;
        }

        // Optional Stage 5: HyphAeon-Gen Coupled Epistatic Pairs & ESM-2 Landscape (--hyphaeon-gen / --landscape / --esm)
        std::optional<core::LandscapePriors> resolved_hyphaeon_land;
        if ((settings.enable_hyphaeon_gen || settings.preloaded_landscape.has_value()) && C > 0) {
            core::LandscapePriors hland;
            if (settings.preloaded_landscape.has_value()) {
                hland = settings.preloaded_landscape->slice_for_alignment(aln);
            } else {
                core::hyphaeon_gen::BridgeOptions bopts = settings.hyphaeon_gen_options;
                bopts.quiet = settings.quiet;
                if (aln.hierarchical_meta == nullptr && bopts.landscape_path.empty() &&
                    !bopts.alignment_filepath.empty() &&
                    (res.joint_align.total_codons_shifted > 0 ||
                     aln.num_codons != res.joint_align.initial_alignment.num_codons)) {
                    bopts.alignment_filepath.clear();
                }
                hland = core::hyphaeon_gen::resolve_landscape(aln, &tree, bopts);
            }

            EpistaticBundle hbundle = EpistaticBundle::prepare(aln, tree, &hland);
            auto href_aa = EpistaticLandscape::resolve_reference_aa_indices(hbundle, hland);
            auto ep_rows = EpistaticLandscape::extract_epistatic_pairs(hbundle, hland, href_aa);

            std::vector<CoevolutionSitePair> land_pairs;
            land_pairs.reserve(ep_rows.size());
            std::vector<std::pair<Scalar, size_t>> p_order;
            p_order.reserve(ep_rows.size());
            for (size_t k = 0; k < ep_rows.size(); ++k) {
                const auto& er = ep_rows[k];
                CoevolutionSitePair cp;
                cp.site_i = static_cast<size_t>(er.idx_i_0based);
                cp.site_j = static_cast<size_t>(er.idx_j_0based);
                cp.shared_branches = static_cast<Scalar>(er.n_same_branch_co_mut);
                cp.expected_shared = (er.n_branches_total > 0)
                    ? (static_cast<Scalar>(er.n_branches_mut_i) * static_cast<Scalar>(er.n_branches_mut_j) /
                       static_cast<Scalar>(er.n_branches_total))
                    : 0.0;
                Scalar denom = std::sqrt(static_cast<Scalar>(er.n_branches_mut_i) * static_cast<Scalar>(er.n_branches_mut_j));
                cp.cosine_similarity = (denom > 0.0)
                    ? std::clamp<Scalar>(static_cast<Scalar>(er.n_same_branch_co_mut) / denom, -1.0, 1.0)
                    : 0.0;
                cp.p_value = std::clamp<Scalar>(er.branch_co_mut_fisher_p, 0.0, 1.0);
                cp.bh_q_value = 1.0;
                std::string top_br_str;
                if (cp.site_i < C && cp.site_j < C) {
                    std::vector<std::pair<Scalar, size_t>> co_brs;
                    for (size_t bi = 0; bi < B; ++bi) {
                        const Scalar p1 = site_branch_aa_diff[cp.site_i][bi];
                        const Scalar p2 = site_branch_aa_diff[cp.site_j][bi];
                        if (p1 >= 0.45 && p2 >= 0.45) {
                            co_brs.emplace_back(std::min(p1, p2), bi);
                        }
                    }
                    std::sort(co_brs.begin(), co_brs.end(), [](const auto& a, const auto& b) {
                        return a.first > b.first;
                    });
                    for (const auto& [sc_val, bi] : co_brs) {
                        (void)sc_val;
                        if (top_br_str.size() >= 48) break;
                        if (!top_br_str.empty()) top_br_str += ",";
                        top_br_str += res.branch_profiles[bi].branch_name;
                    }
                }
                cp.top_co_mutating_branches = std::move(top_br_str);
                cp.j_frobenius = er.J_frobenius;
                cp.j_ref_pair = er.J_ref_pair;
                cp.esm2_contact_prob = er.esm2_contact_prob;
                cp.top_favorable_pairs = er.top_favorable_pairs;
                cp.top_clash_pairs = er.top_clash_pairs;
                p_order.emplace_back(cp.p_value, k);
                land_pairs.push_back(std::move(cp));
            }
            if (!land_pairs.empty()) {
                std::sort(p_order.begin(), p_order.end());
                const Scalar m_tot = static_cast<Scalar>(land_pairs.size());
                std::vector<Scalar> bh(land_pairs.size(), 1.0);
                for (size_t k = 0; k < p_order.size(); ++k) {
                    bh[k] = std::min<Scalar>(1.0, (p_order[k].first * m_tot) / static_cast<Scalar>(k + 1));
                }
                for (size_t k = p_order.size() - 1; k > 0; --k) {
                    bh[k - 1] = std::min(bh[k - 1], bh[k]);
                }
                res.coevolution_pairs_total_q10 = 0;
                res.coevolution_pairs_total_q20 = 0;
                for (size_t k = 0; k < p_order.size(); ++k) {
                    auto& lp = land_pairs[p_order[k].second];
                    lp.bh_q_value = bh[k];
                    if (lp.bh_q_value <= 0.20 && lp.p_value <= 0.01) {
                        res.coevolution_pairs_total_q20++;
                        if (lp.bh_q_value <= 0.10) res.coevolution_pairs_total_q10++;
                    }
                }
            }
            const size_t emit_limit = (settings.max_coev_pairs > 0)
                ? std::min<size_t>(settings.max_coev_pairs, land_pairs.size())
                : land_pairs.size();
            res.coevolution_pairs.assign(
                land_pairs.begin(),
                land_pairs.begin() + static_cast<std::ptrdiff_t>(emit_limit)
            );
            resolved_hyphaeon_land = std::move(hland);
        }

        // Optional Stage 5: ESM-2 Informed Mutation-Selection Layer (--esm / --site-priors / --hyphaeon-gen / --landscape)
        if ((settings.enable_esm || settings.preloaded_site_priors.has_value() || resolved_hyphaeon_land.has_value()) && C > 0) {
            if (!settings.quiet) {
                std::cout << Console::bold("  [6/6] Running ESM-2 Landscape Baseline, ESM-BUSTED-E, ESM-FEL & Matched-Landscape ESM-MEME...\n")
                          << std::flush;
            }
            core::Preferences priors;
            bool landscape_beta_one = false;
            if (settings.preloaded_site_priors.has_value()) {
                priors = core::slice_priors_for_alignment(*settings.preloaded_site_priors, aln);
            } else if (resolved_hyphaeon_land.has_value()) {
                priors = resolved_hyphaeon_land->to_preferences(settings.hyphaeon_gen_options.field);
                landscape_beta_one = true;
            } else {
                core::ESMBridgeOptions bopts = settings.esm_options;
                bopts.quiet = settings.quiet;
                if (aln.hierarchical_meta == nullptr && bopts.site_priors_path.empty() &&
                    !bopts.alignment_filepath.empty() &&
                    (res.joint_align.total_codons_shifted > 0 ||
                     aln.num_codons != res.joint_align.initial_alignment.num_codons)) {
                    bopts.alignment_filepath.clear();
                }
                priors = core::ESMBridge::resolve_site_priors(aln, &tree, gcode, bopts);
            }
            if (priors.metadata().schema == "hyphy3_landscape_v1") {
                landscape_beta_one = true;
            }

            ESMSelectionSettings esm_cfg;
            esm_cfg.p_value_threshold = settings.p_value_threshold;
            esm_cfg.fdr_threshold = settings.fdr_threshold;
            esm_cfg.weight_homology = !aln.site_homology_posteriors.empty();
            esm_cfg.test_branches = settings.foreground_tag.empty() ? "All" : settings.foreground_tag;
            esm_cfg.quiet = settings.quiet;
            if (landscape_beta_one) esm_cfg.beta_fixed = 1.0;

            ESMSelectionAnalyzer esm_an(tree, aln, std::move(priors), esm_cfg);
            auto base = esm_an.fit_baseline();
            auto bust = esm_an.run_busted(true);
            auto efel = esm_an.run_fel();
            auto ememe = esm_an.run_meme(&efel);

            res.esm_enabled = true;
            res.esm_baseline.model_name = base.model_name;
            res.esm_baseline.reference_mode = base.reference_mode;
            res.esm_baseline.alignment_sha256 = base.alignment_sha256;
            res.esm_baseline.windowed_inference = base.windowed_inference;
            res.esm_baseline.beta_0 = base.beta_0;
            res.esm_baseline.omega_0 = base.omega_0;
            res.esm_baseline.expected_omega_esm = base.expected_omega_esm;
            res.esm_baseline.mg94_log_l = base.mg94_log_l;
            res.esm_baseline.esm_log_l = base.esm_log_l;
            res.esm_baseline.delta_log_l = base.delta_log_l;
            res.esm_baseline.delta_aic = base.delta_aic;
            res.esm_baseline.esm_omega_lrt = base.omega_test_lrt;
            res.esm_baseline.esm_omega_p_value = base.omega_test_p_value;
            res.esm_baseline.busted_escape_lrt = bust.lrt;
            res.esm_baseline.busted_escape_p_value = bust.p_value;
            res.esm_baseline.busted_has_positive_selection = bust.has_positive_selection;
            res.esm_baseline.busted_class_omegas = bust.class_omegas;
            res.esm_baseline.busted_class_weights = bust.class_weights;

            std::vector<Scalar> esm_p_simes(C, 1.0);
            for (size_t c = 0; c < C; ++c) {
                Scalar pf = (c < efel.sites.size() && std::isfinite(efel.sites[c].p_diversifying)) ? efel.sites[c].p_diversifying : 1.0;
                Scalar pm = (c < ememe.sites.size() && std::isfinite(ememe.sites[c].p_value)) ? ememe.sites[c].p_value : 1.0;
                Scalar pmin = std::min(pf, pm);
                Scalar pmax = std::max(pf, pm);
                esm_p_simes[c] = std::clamp<Scalar>(std::min(2.0 * pmin, pmax), 0.0, 1.0);
            }
            auto esm_q_simes = stats::benjamini_hochberg_fdr(esm_p_simes);

            const Scalar p_thr = settings.p_value_threshold;
            const Scalar q_thr = settings.fdr_threshold;
            for (size_t c = 0; c < C; ++c) {
                auto& entry = res.site_atlas[c];
                entry.expected_omega_esm = (c < base.site_expected_omega_esm.size()) ? base.site_expected_omega_esm[c] : 1.0;
                if (c < efel.sites.size()) {
                    const auto& f = efel.sites[c];
                    entry.esm_alpha = f.alpha;
                    entry.esm_omega_e = f.omega_e;
                    entry.esm_fel_lrt = f.lrt;
                    entry.esm_fel_p_value = f.p_value;
                    entry.esm_fel_p_diversifying = f.p_diversifying;
                    entry.esm_fel_bh_q = f.bh_q_value;
                }
                if (c < ememe.sites.size()) {
                    const auto& m = ememe.sites[c];
                    entry.esm_omega_minus = m.omega_minus;
                    entry.esm_omega_plus = m.omega_plus;
                    entry.esm_weight_plus = m.weight_plus;
                    entry.esm_meme_lrt = m.lrt;
                    entry.esm_meme_p_value = m.p_value;
                    entry.esm_meme_bh_q = m.bh_q_value;
                    entry.esm_max_branch_ebf = m.max_branch_ebf;
                }
                if (c < bust.site_ebf_adaptive.size()) {
                    entry.esm_busted_ebf_adaptive = bust.site_ebf_adaptive[c];
                }
                if (c < bust.site_ebf_neutral_escape.size()) {
                    entry.esm_busted_ebf_neutral_escape = bust.site_ebf_neutral_escape[c];
                }
                entry.esm_simes_omnibus_p = esm_p_simes[c];
                entry.esm_simes_omnibus_q = esm_q_simes[c];

                const bool is_esm_epi = (entry.esm_meme_p_value <= p_thr && entry.esm_omega_plus > 1.0);
                const bool is_esm_perv_div = (entry.esm_fel_p_diversifying <= p_thr);
                const bool is_esm_hyper_pur = (!is_esm_perv_div && entry.esm_fel_p_value <= p_thr && entry.esm_omega_e < 1.0);
                const bool is_neut_esc = (entry.esm_busted_ebf_neutral_escape >= 5.0);

                if (is_esm_epi) {
                    entry.esm_classification = "Episodic Diversifying";
                } else if (is_esm_perv_div) {
                    entry.esm_classification = "Pervasive Diversifying";
                } else if (is_esm_hyper_pur) {
                    entry.esm_classification = "Hyper-Purifying";
                } else if (is_neut_esc) {
                    entry.esm_classification = "Neutral Escape";
                } else {
                    entry.esm_classification = "Landscape-Consistent";
                }

                if (is_esm_perv_div) res.sites_esm_pervasive_diversifying++;
                if (is_esm_hyper_pur) res.sites_esm_hyper_purifying++;
                if (is_esm_epi) res.sites_esm_episodic_diversifying++;
                if (entry.esm_simes_omnibus_q <= q_thr) res.sites_esm_simes_fdr_significant++;

                const bool mg94_div =
                    (entry.fel_p_value <= p_thr && entry.beta_pervasive > entry.alpha) ||
                    (entry.meme_p_value <= p_thr && entry.beta_plus > entry.meme_alpha);
                const bool esm_div = is_esm_perv_div || is_esm_epi;
                if (mg94_div && !esm_div) res.sites_mg94_purified_by_esm++;
                if (!mg94_div && esm_div) res.sites_esm_cryptic_unmasked++;
            }
        }

        if (!settings.quiet) {
            std::ostringstream ss;
            ss << "      Simes FDR (q<=" << std::fixed << std::setprecision(2) << settings.fdr_threshold
               << "): " << res.sites_simes_fdr_significant
               << "  │  Episodic: " << res.sites_episodic_diversifying
               << "  │  Pervasive: " << res.sites_pervasive_diversifying
               << "  │  Purifying: " << res.sites_pervasive_purifying
               << "  │  Toggle/Conv: " << res.sites_property_constrained_or_shifting
               << "  │  Domains: " << res.spatial_domains.size()
               << "  │  LoF Branches: " << res.branches_loss_of_constraint << "\n\n";
            std::cout << Console::muted(ss.str()) << std::flush;
        }

        return res;
    }
};

} // namespace hyphy::analyses

