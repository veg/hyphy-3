// Out-of-line JSON emitter definitions for toggle (TOGGLE-BS).
#include "hyphy/analyses/toggle.hpp"
#include "hyphy/core/json_output.hpp"
#include "hyphy/core/provenance.hpp"

namespace hyphy::analyses {

using namespace hyphy::core;

nlohmann::json ToggleAnalyzer::to_legacy_json(
    const std::string& input_filepath,
    const std::string& tree_string,
    double runtime_seconds
) const {
    nlohmann::json j;

    j["analysis"]["authors"] = "Sergei L Kosakovsky Pond and HyPhy Team";
    j["analysis"]["citation"] = "Closed-Alphabet Super-Toggling Codon Model for Oligo-Allelic Balancing Selection (TOGGLE-BS, HyPhy 3)";
    j["analysis"]["contact"] = "spond@temple.edu";
    j["analysis"]["info"] = "TOGGLE-BS (Option C1 marginalized mixture) separates closed-alphabet oligo-allelic long-term balancing selection (omega_in >> 1, omega_out < 1) from constrained neutral toggling, shallow ILS, and open-alphabet diversifying selection.";
    j["analysis"]["requirements"] = "in-frame codon alignment and a phylogenetic tree";
    j["analysis"]["settings"]["max_alleles"] = settings.max_alleles;
    j["analysis"]["settings"]["srv"] = settings.srv ? 1 : 0;
    j["analysis"]["settings"]["multihit_in"] = settings.multihit_in ? 1 : 0;
    j["analysis"]["settings"]["min_depth_frac"] = finite_or_null(settings.min_depth_frac);
    j["analysis"]["settings"]["pvalue"] = finite_or_null(settings.p_value_threshold);
    j["analysis"]["settings"]["fdr"] = finite_or_null(settings.fdr_threshold);
    j["analysis"]["settings"]["candidate_subsets"] = candidate_masks.size();
    j["analysis"]["version"] = "3.0.0";

    j["MLE"]["headers"] = nlohmann::json::array({
        nlohmann::json::array({"alpha", "Synonymous substitution rate at a site under M_toggle"}),
        nlohmann::json::array({"beta_in", "Within-repertoire S_i nonsynonymous rate estimate"}),
        nlohmann::json::array({"beta_out", "Outside-repertoire nonsynonymous escape rate estimate"}),
        nlohmann::json::array({"omega_in", "Within-repertoire rate ratio beta_in / alpha"}),
        nlohmann::json::array({"omega_out", "Outside-repertoire escape ratio beta_out / alpha"}),
        nlohmann::json::array({"beta_mg94", "Standard single-beta MG94 nonsynonymous rate estimate"}),
        nlohmann::json::array({"active_set", "Top K_max observed amino-acid repertoire S_i"}),
        nlohmann::json::array({"n_aa", "Distinct unambiguous amino acids observed at site"}),
        nlohmann::json::array({"is_1step_connected", "1 if S_i is 1-step codon-reachable at the AA level, else 0"}),
        nlohmann::json::array({"LRT_super", "2 * (ll_toggle - ll_null_neut) testing omega_in > 1"}),
        nlohmann::json::array({"p_super", "One-sided asymptotic p-value for omega_in > 1"}),
        nlohmann::json::array({"LRT_closed", "2 * (ll_toggle - ll_MG94) testing beta_in != beta_out under Option C1"}),
        nlohmann::json::array({"p_closed", "One-sided Option C1 marginalized p-value for beta_in > beta_out"}),
        nlohmann::json::array({"parsimony_in", "Fitch parsimony switches within S_i"}),
        nlohmann::json::array({"mrca_depth_shared", "Deepest polymorphic split height (expected subs/site)"}),
        nlohmann::json::array({"frac_tree_depth_shared", "mrca_depth_shared / tree_height"}),
        nlohmann::json::array({"classification", "Regime call (invariable, purifying, neutral_constrained, open_diversifying, shallow_ils, oligo_balancing)"})
    });

    nlohmann::json content = nlohmann::json::array();
    for (const auto& r : site_results) {
        nlohmann::json row = nlohmann::json::array({
            finite_or_null(r.alpha),
            finite_or_null(r.beta_in),
            finite_or_null(r.beta_out),
            finite_or_null(r.omega_in),
            finite_or_null(r.omega_out),
            finite_or_null(r.beta_mg94),
            r.active_set,
            static_cast<int>(r.n_aa),
            r.is_1step_connected ? 1 : 0,
            finite_or_null(r.lrt_super),
            finite_or_null(r.p_super),
            finite_or_null(r.lrt_closed),
            finite_or_null(r.p_closed),
            static_cast<int>(r.parsimony_in),
            finite_or_null(r.mrca_depth_shared),
            finite_or_null(r.frac_tree_depth_shared),
            r.classification
        });
        content.push_back(std::move(row));
    }
    j["MLE"]["content"]["0"] = std::move(content);

    j["input"]["file name"] = input_filepath;
    j["input"]["genetic code"] = aln.code ? aln.code->name : "Universal";
    j["input"]["number of sequences"] = aln.num_taxa;
    j["input"]["number of sites"] = aln.num_codons;
    j["input"]["partition count"] = 1;
    if (!tree_string.empty()) {
        j["input"]["trees"]["0"] = tree_string;
    } else {
        j["input"]["trees"]["0"] = tree.to_newick();
    }

    nlohmann::json tested_branches = nlohmann::json::object();
    nlohmann::json branch_attr = nlohmann::json::object();
    for (const auto& node : tree.nodes) {
        if (node.id != tree.root_id) {
            const Scalar node_conv = (static_cast<size_t>(node.id) < is_test_branch.size() && !is_test_branch[node.id])
                ? bg_conversion_factor : conversion_factor;
            Scalar orig_bl = (node_conv > 0.0) ? (node.branch_length / node_conv) : node.branch_length;
            branch_attr[node.name]["Global MG94xREV"] = finite_or_null(orig_bl);
            if (has_gtr_fit) {
                branch_attr[node.name]["Nucleotide GTR"] = finite_or_null(
                    gtr_branch_lengths.count(node.name) ? gtr_branch_lengths.at(node.name) : orig_bl);
            }
            branch_attr[node.name]["original name"] = node.name;
            tested_branches[node.name] = is_test_branch[node.id] ? "test" : "background";
        }
    }
    j["tested"]["0"] = tested_branches;
    j["branch attributes"]["0"] = branch_attr;

    if (has_gtr_fit) {
        j["fits"]["Nucleotide GTR"]["Log Likelihood"] = finite_or_null(gtr_log_l);
        j["fits"]["Nucleotide GTR"]["AIC-c"] = finite_or_null(gtr_aicc);
    }
    j["fits"]["Global MG94xREV"]["Log Likelihood"] = finite_or_null(global_log_l);
    j["fits"]["Global MG94xREV"]["AIC-c"] = finite_or_null(global_aicc);

    j["timers"]["Total time"]["timer"] = finite_or_null(runtime_seconds);
    return j;
}

nlohmann::json ToggleAnalyzer::to_modern_json(
    const std::string& input_filepath,
    const std::string& tree_string,
    const Provenance& prov,
    double runtime_seconds
) const {
    auto json_settings = nlohmann::json{
        {"max_alleles", settings.max_alleles},
        {"srv", settings.srv},
        {"multihit_in", settings.multihit_in},
        {"full_model", settings.full_model},
        {"calibration_method", "option_c1_marginalized_mixture"},
        {"candidate_subsets", candidate_masks.size()},
        {"pvalue_threshold", finite_or_null(settings.p_value_threshold)},
        {"fdr_threshold", finite_or_null(settings.fdr_threshold)},
        {"min_depth_frac", finite_or_null(settings.min_depth_frac)},
        {"min_parsimony_in", settings.min_parsimony_in},
        {"test_branches", settings.test_branches}
    };
    if (!settings.test_branch_regex.empty()) {
        json_settings["test_branch_regex"] = settings.test_branch_regex;
    }

    AnalysisMetadata meta{
        "toggle",
        "Closed-Alphabet Super-Toggling Model (TOGGLE-BS)",
        "3.0.0",
        "site_selection",
        "Tests each codon site for closed-alphabet oligo-allelic long-term balancing selection (omega_in >> 1 inside repertoire S_i, omega_out < 1 outside) marginalized across all candidate repertoires (Option C1).",
        {citation("Kosakovsky Pond SL et al. Closed-Alphabet Super-Toggling Codon Model for Oligo-Allelic Balancing Selection (TOGGLE-BS), HyPhy 3 (2026).")},
        std::move(json_settings)
    };

    nlohmann::json j = new_analysis_json(meta, prov, input_filepath);
    j["dataset"] = dataset_block(aln);
    j["phylogeny"] = phylogeny_block(
        tree, tree_string,
        [&](const TreeNode& node) {
            std::map<std::string, Scalar> lengths;
            if (node.id != tree.root_id) {
                const Scalar node_conv = (static_cast<size_t>(node.id) < is_test_branch.size() && !is_test_branch[node.id])
                    ? bg_conversion_factor : conversion_factor;
                Scalar orig = (node_conv > 0.0) ? (node.branch_length / node_conv) : node.branch_length;
                lengths["mg94"] = orig;
                if (has_gtr_fit) {
                    auto it = gtr_branch_lengths.find(node.name);
                    lengths["gtr"] = (it != gtr_branch_lengths.end()) ? it->second : orig;
                }
            }
            return lengths;
        },
        [&](const TreeNode& node) -> nlohmann::json {
            if (node.id == tree.root_id) return nlohmann::json::object();
            return {{"tested", is_test_branch[node.id]}};
        });

    const int num_branches = (tree.nodes.size() > 0) ? (static_cast<int>(tree.nodes.size()) - 1) : 0;
    if (has_gtr_fit) {
        j["model_fits"]["nucleotide_gtr"] = nucleotide_gtr_fit(
            aln, gtr_rates, gtr_log_l, gtr_aicc,
            5 + num_branches);
    }
    const int k_mg_fitted = (global_mg_params > 0)
        ? static_cast<int>(global_mg_params)
        : (5 + ((num_tested > 0 && num_background > 0) ? 2 : 1) + num_branches);
    j["model_fits"]["codon_mg94"] = fit_entry(
        "Muse-Gaut 1994 x GTR codon model with shared global omega",
        global_log_l, global_aicc,
        k_mg_fitted);
    j["model_fits"]["codon_mg94"]["global_parameters"] = {
        {"omega", finite_or_null((base_params.alpha > 0.0) ? (base_params.beta / base_params.alpha) : 1.0)},
        {"tree_scale", 1.0}
    };

    std::unordered_map<std::string, int> regime_counts = {
        {"invariable", 0},
        {"purifying", 0},
        {"neutral_constrained", 0},
        {"open_diversifying", 0},
        {"shallow_ils", 0},
        {"oligo_balancing", 0}
    };
    int tested_variable = 0;
    for (const auto& r : site_results) {
        regime_counts[r.classification]++;
        if (!r.invariable) tested_variable++;
    }

    j["statistical_tests"]["site_level_summary"] = {
        {"method", "TOGGLE-BS (Option C1 Marginalized Mixture)"},
        {"calibration", "Uniform marginal likelihood across all 1-step K-allele repertoires"},
        {"candidate_subsets", static_cast<int>(candidate_masks.size())},
        {"threshold", finite_or_null(settings.p_value_threshold)},
        {"fdr_threshold", finite_or_null(settings.fdr_threshold)},
        {"total_sites", static_cast<int>(site_results.size())},
        {"variable_aa_sites", tested_variable},
        {"oligo_balancing_count", regime_counts["oligo_balancing"]},
        {"shallow_ils_count", regime_counts["shallow_ils"]},
        {"open_diversifying_count", regime_counts["open_diversifying"]},
        {"purifying_count", regime_counts["purifying"]},
        {"neutral_constrained_count", regime_counts["neutral_constrained"]},
        {"invariable_count", regime_counts["invariable"]},
        {"tree_height", finite_or_null(tree_height_subs)},
        {"tested_branches_count", static_cast<int>(num_tested)},
        {"background_branches_count", static_cast<int>(num_background)}
    };

    ColumnarResults table;
    const size_t n = site_results.size();
    std::vector<int> col_site, col_naa, col_1step, col_c1step, col_pars, col_deep_cl;
    std::vector<double> col_alpha, col_bin, col_bout, col_win, col_wout, col_amg, col_bmg,
                        col_fellrt, col_felp, col_lrts, col_ps, col_lrtc, col_pc,
                        col_pjoint, col_bhq, col_post_act, col_mrca_d, col_frac_d, col_tbl,
                        col_ll_mg, col_ll_nn, col_ll_tg;
    std::vector<std::string> col_set, col_cls;

    col_site.reserve(n); col_set.reserve(n); col_naa.reserve(n); col_1step.reserve(n); col_c1step.reserve(n);
    col_alpha.reserve(n); col_bin.reserve(n); col_bout.reserve(n); col_win.reserve(n); col_wout.reserve(n);
    col_amg.reserve(n); col_bmg.reserve(n); col_fellrt.reserve(n); col_felp.reserve(n);
    col_lrts.reserve(n); col_ps.reserve(n); col_lrtc.reserve(n); col_pc.reserve(n);
    col_pjoint.reserve(n); col_bhq.reserve(n); col_post_act.reserve(n);
    col_pars.reserve(n); col_mrca_d.reserve(n); col_frac_d.reserve(n); col_deep_cl.reserve(n);
    col_tbl.reserve(n); col_ll_mg.reserve(n); col_ll_nn.reserve(n); col_ll_tg.reserve(n);
    col_cls.reserve(n);

    for (size_t i = 0; i < n; ++i) {
        const auto& r = site_results[i];
        col_site.push_back(static_cast<int>(i + 1));
        col_set.push_back(r.active_set);
        col_naa.push_back(static_cast<int>(r.n_aa));
        col_1step.push_back(r.is_1step_connected ? 1 : 0);
        col_c1step.push_back(r.is_codon_1step_connected ? 1 : 0);
        col_alpha.push_back(r.alpha);
        col_bin.push_back(r.beta_in);
        col_bout.push_back(r.beta_out);
        col_win.push_back(r.omega_in);
        col_wout.push_back(r.omega_out);
        col_amg.push_back(r.alpha_mg94);
        col_bmg.push_back(r.beta_mg94);
        col_fellrt.push_back(r.fel_lrt);
        col_felp.push_back(r.fel_p_value);
        col_lrts.push_back(r.lrt_super);
        col_ps.push_back(r.p_super);
        col_lrtc.push_back(r.lrt_closed);
        col_pc.push_back(r.p_closed);
        col_pjoint.push_back(r.p_joint);
        col_bhq.push_back(r.bh_q_value);
        col_post_act.push_back(r.posterior_active_set);
        col_pars.push_back(static_cast<int>(r.parsimony_in));
        col_mrca_d.push_back(r.mrca_depth_shared);
        col_frac_d.push_back(r.frac_tree_depth_shared);
        col_deep_cl.push_back(static_cast<int>(r.n_deep_clades_polymorphic));
        col_tbl.push_back(r.total_branch_length);
        col_ll_mg.push_back(r.log_l_mg94);
        col_ll_nn.push_back(r.log_l_null_neut);
        col_ll_tg.push_back(r.log_l_toggle);
        col_cls.push_back(r.classification);
    }

    table.add_column("site", {"integer", "1-based codon site index"}, col_site);
    table.add_column("active_set", {"string", "Active amino-acid repertoire S_i"}, col_set);
    table.add_column("n_aa", {"integer", "Distinct unambiguous amino acids observed"}, col_naa);
    table.add_column("is_1step_connected", {"integer", "1 if S_i is 1-step AA-connected, else 0"}, col_1step);
    table.add_column("is_codon_1step_connected", {"integer", "1 if observed codons of S_i are 1-step connected, else 0"}, col_c1step);
    table.add_column("alpha", {"number", "Synonymous rate under M_toggle"}, col_alpha);
    table.add_column("beta_in", {"number", "Within-repertoire S_i nonsynonymous rate"}, col_bin);
    table.add_column("beta_out", {"number", "Outside-repertoire nonsynonymous escape rate"}, col_bout);
    table.add_column("omega_in", {"number", "Within-repertoire beta_in / alpha"}, col_win);
    table.add_column("omega_out", {"number", "Outside-repertoire beta_out / alpha"}, col_wout);
    table.add_column("alpha_mg94", {"number", "Standard FEL synonymous rate"}, col_amg);
    table.add_column("beta_mg94", {"number", "Standard single-beta FEL nonsynonymous rate"}, col_bmg);
    table.add_column("fel_lrt", {"number", "Standard FEL LRT (beta != alpha)"}, col_fellrt);
    table.add_column("fel_p_value", {"number", "Standard FEL two-sided p-value"}, col_felp);
    table.add_column("lrt_super", {"number", "Super-toggling LRT 2*(L_toggle - L_null_neut)"}, col_lrts);
    table.add_column("p_super", {"number", "One-sided p-value for omega_in > 1"}, col_ps);
    table.add_column("lrt_closed", {"number", "Closed-alphabet LRT 2*(L_toggle - L_MG94)"}, col_lrtc);
    table.add_column("p_closed", {"number", "One-sided Option C1 p-value for beta_in > beta_out"}, col_pc);
    table.add_column("p_joint", {"number", "max(p_super, p_closed) when omega_in > 1 and omega_out < 1"}, col_pjoint);
    table.add_column("bh_q_value", {"number", "Benjamini-Hochberg FDR q-value on p_joint across variable sites"}, col_bhq);
    table.add_column("posterior_active_set", {"number", "Option C1 posterior probability on observed S_i"}, col_post_act);
    table.add_column("parsimony_in", {"integer", "Fitch parsimony switches inside S_i"}, col_pars);
    table.add_column("mrca_depth_shared", {"number", "Deepest shared polymorphic split height"}, col_mrca_d);
    table.add_column("frac_tree_depth_shared", {"number", "mrca_depth_shared / tree_height"}, col_frac_d);
    table.add_column("n_deep_clades_polymorphic", {"integer", "Disjoint half-depth clades polymorphic for S_i"}, col_deep_cl);
    table.add_column("total_branch_length", {"number", "Total neutral branch length at site"}, col_tbl);
    table.add_column("log_l_mg94", {"number", "Option C1 / MG94 null log-likelihood"}, col_ll_mg);
    table.add_column("log_l_null_neut", {"number", "Constrained neutral-toggling null log-likelihood"}, col_ll_nn);
    table.add_column("log_l_toggle", {"number", "Full M_toggle Option C1 log-likelihood"}, col_ll_tg);
    table.add_column("classification", {"string", "Evolutionary regime classification"}, col_cls);
    j["site_results"] = table.to_json();

    j["timers"]["total"] = finite_or_null(runtime_seconds);
    return j;
}

} // namespace hyphy::analyses
