// Out-of-line JSON emitter definitions for absrel.
// Moved from include/hyphy/analyses/absrel.hpp so that emitter
// edits recompile this single TU instead of every consumer
// (tests, apps, Python bindings).
#include "hyphy/analyses/absrel.hpp"
#include "hyphy/core/json_output.hpp"
#include "hyphy/core/provenance.hpp"

#include <iomanip>
#include <sstream>

namespace hyphy::analyses {

using namespace hyphy::core;
using namespace hyphy::opt;

namespace {

std::string to_vision_newick(const Tree& tree, const Alignment& aln) {
    if (tree.root_id == INVALID_INDEX || tree.nodes.empty()) {
        return aln.embedded_tree_newick;
    }
    auto write_node = [&](auto& self, int32_t nid) -> std::string {
        const auto& node = tree.nodes[static_cast<size_t>(nid)];
        std::string res;
        if (!node.children.empty()) {
            res += "(";
            for (size_t i = 0; i < node.children.size(); ++i) {
                if (i > 0) res += ",";
                res += self(self, node.children[i]);
            }
            res += ")";
        }
        if (nid != tree.root_id) {
            res += Tree::quote_newick_label(node.name);
            std::ostringstream ss;
            ss << ":" << std::setprecision(8) << node.branch_length;
            res += ss.str();
        }
        return res;
    };
    return write_node(write_node, tree.root_id) + ";";
}

} // namespace

nlohmann::json ABSRELResult::to_legacy_json(const Tree& tree, const Alignment& aln, const Provenance& prov) const {
        nlohmann::json j;

        // Analysis metadata
        j["analysis"] = {
            {"authors", "Martin D. Smith, Joel O. Wertheim, Steven Weaver, Ben Murrell, Konrad Scheffler, and Sergei L. Kosakovsky Pond"},
            {"citation", "Less Is More: An Adaptive Branch-Site Random Effects Model for Efficient Detection of Episodic Diversifying Selection (2015). _Mol Biol Evol_ 32 (5): 1342-1353"},
            {"contact", "spond@temple.edu"},
            {"info", "aBSREL (Adaptive branch-site random effects likelihood) uses an adaptive random effects branch-site model framework to test whether each branch has evolved under positive selection, inferring an optimal number of rate categories per branch."},
            {"reference", "Less Is More: An Adaptive Branch-Site Random Effects Model for Efficient Detection of Episodic Diversifying Selection (2015). Mol Biol Evol 32 (5): 1342-1353."},
            {"requirements", "in-frame codon alignment and a phylogenetic tree"},
            {"version", "3.0"}
        };

        // Input
        std::string input_file = "alignment";
        if (auto it = prov.inputs.find("alignment"); it != prov.inputs.end() && !it->second.path.empty()) {
            input_file = it->second.path;
        } else if (!prov.inputs.empty() && !prov.inputs.begin()->second.path.empty()) {
            input_file = prov.inputs.begin()->second.path;
        }
        j["input"] = {
            {"file name", input_file},
            {"number of sequences", aln.num_taxa},
            {"number of sites", aln.num_codons},
            {"partition count", 1},
            {"trees", {{"0", to_vision_newick(tree, aln)}}}
        };

        // Data partitions
        nlohmann::json cov = nlohmann::json::array();
        for (size_t i = 0; i < aln.num_codons; ++i) {
            cov.push_back(i);
        }
        j["data partitions"] = {
            {"0", {
                {"name", "absrel.filter.default"},
                {"coverage", nlohmann::json::array({cov})}
            }}
        };

        // Fits
        nlohmann::json gtr_entry = {
            {"Log Likelihood", finite_or_null(gtr_fit.log_likelihood)},
            {"estimated parameters", gtr_fit.parameters},
            {"AIC-c", finite_or_null(gtr_fit.aicc)},
            {"display order", 0}
        };
        if (gtr_fit.parameters > 0 || gtr_fit.log_likelihood != 0.0) {
            nlohmann::json gtr_ef = nlohmann::json::array();
            for (int i = 0; i < 4; ++i) {
                gtr_ef.push_back({finite_or_null(aln.nuc_frequencies(i))});
            }
            gtr_entry["Equilibrium frequencies"] = std::move(gtr_ef);
            gtr_entry["Rate Distributions"] = {
                {"Substitution rate from nucleotide A to nucleotide C", finite_or_null(gtr_params.theta_AC)},
                {"Substitution rate from nucleotide A to nucleotide G", 1.0},
                {"Substitution rate from nucleotide A to nucleotide T", finite_or_null(gtr_params.theta_AT)},
                {"Substitution rate from nucleotide C to nucleotide G", finite_or_null(gtr_params.theta_CG)},
                {"Substitution rate from nucleotide C to nucleotide T", finite_or_null(gtr_params.theta_CT)},
                {"Substitution rate from nucleotide G to nucleotide T", finite_or_null(gtr_params.theta_GT)}
            };
        }
        j["fits"] = {
            {"Nucleotide GTR", std::move(gtr_entry)},
            {"Baseline MG94xREV", {
                {"Log Likelihood", finite_or_null(baseline_fit.log_likelihood)},
                {"estimated parameters", baseline_fit.parameters},
                {"AIC-c", finite_or_null(baseline_fit.aicc)},
                {"display order", 1}
            }},
            {"Full adaptive model", {
                {"Log Likelihood", finite_or_null(full_adaptive_fit.log_likelihood)},
                {"estimated parameters", full_adaptive_fit.parameters},
                {"AIC-c", finite_or_null(full_adaptive_fit.aicc)},
                {"display order", 2}
            }}
        };

        // Branch Attributes
        nlohmann::json ba = nlohmann::json::object();
        for (const auto& [name, bres] : branches) {
            nlohmann::json b_dict;
            b_dict["Baseline MG94xREV"] = finite_or_null(bres.baseline_branch_length);
            b_dict["Baseline MG94xREV omega ratio"] = finite_or_null(bres.baseline_omega);
            b_dict["Global MG94xREV"] = finite_or_null(bres.baseline_branch_length);
            b_dict["Rate classes"] = bres.rate_classes;
            b_dict["Full adaptive model"] = finite_or_null(bres.full_branch_length);
            b_dict["Full adaptive model (synonymous subs/site)"] = finite_or_null(bres.full_es);
            b_dict["Full adaptive model (non-synonymous subs/site)"] = finite_or_null(bres.full_en);
            b_dict["original name"] = name;

            // Rate distributions: [[omega, weight], ...]
            nlohmann::json rdist = nlohmann::json::array();
            for (size_t k = 0; k < bres.rate_distribution.rates.size(); ++k) {
                rdist.push_back(sanitized_doubles({bres.rate_distribution.rates[k], bres.rate_distribution.weights[k]}));
            }
            b_dict["Rate Distributions"] = rdist;

            if (bres.is_tested) {
                b_dict["LRT"] = finite_or_null(bres.lrt);
                b_dict["Uncorrected P-value"] = finite_or_null(bres.uncorrected_p_value);
                b_dict["Corrected P-value"] = finite_or_null(bres.corrected_p_value);
                b_dict["Sites @ EBF>=100"] = bres.sites_ebf_100;
                if (!bres.class_posteriors.empty()) {
                    nlohmann::json post_arr = nlohmann::json::array();
                    for (const auto& row_p : bres.class_posteriors) {
                        post_arr.push_back(sanitized_doubles(row_p));
                    }
                    b_dict["posterior"] = std::move(post_arr);
                }
            }
            ba[name] = b_dict;
        }
        j["branch attributes"] = {
            {"0", std::move(ba)},
            {"attributes", {
                {"Baseline MG94xREV", {{"attribute type", "branch length"}, {"display order", 1}}},
                {"Baseline MG94xREV omega ratio", {{"attribute type", "branch label"}, {"display order", 2}}},
                {"Corrected P-value", {{"attribute type", "branch label"}, {"display order", 8}}},
                {"Full adaptive model", {{"attribute type", "branch length"}, {"display order", 2}}},
                {"Full adaptive model (non-synonymous subs/site)", {{"attribute type", "branch label"}, {"display order", 6}}},
                {"Full adaptive model (synonymous subs/site)", {{"attribute type", "branch label"}, {"display order", 5}}},
                {"Global MG94xREV", {{"attribute type", "branch length"}, {"display order", 3}}},
                {"LRT", {{"attribute type", "branch label"}, {"display order", 7}}},
                {"Rate Distributions", {{"attribute type", "branch label"}, {"display order", 4}}},
                {"Rate classes", {{"attribute type", "branch label"}, {"display order", 3}}},
                {"Sites @ EBF>=100", {{"attribute type", "branch label"}, {"display order", 10}}},
                {"Uncorrected P-value", {{"attribute type", "branch label"}, {"display order", 9}}},
                {"original name", {{"attribute type", "node label"}, {"display order", -1}}},
                {"posterior", {{"attribute type", "branch annotations"}, {"display order", -1}}}
            }}
        };

        // Branch-site log-likelihoods (HyPhy 2.5.58+ / HyPhy Vision Figure 1 & Table 2)
        if (!unconstrained_site_log_l.empty()) {
            nlohmann::json tested_sll = nlohmann::json::object();
            for (const auto& [name, bres] : branches) {
                if (bres.is_tested && !bres.tested_null_site_log_l.empty()) {
                    tested_sll[name] = nlohmann::json::array({sanitized_doubles(bres.tested_null_site_log_l)});
                }
            }
            j["Site Log Likelihood"] = {
                {"unconstrained", nlohmann::json::array({sanitized_doubles(unconstrained_site_log_l)})},
                {"tested", std::move(tested_sll)}
            };
        }

        // Compressed ancestral substitutions
        if (site_substitutions.size() == aln.num_codons) {
            nlohmann::json subs_0 = nlohmann::json::object();
            for (size_t s = 0; s < site_substitutions.size(); ++s) {
                nlohmann::json site_obj = nlohmann::json::object();
                site_obj["root"] = site_substitutions[s].root_codon;
                for (const auto& [bname, codon] : site_substitutions[s].branch_codons) {
                    site_obj[bname] = codon;
                }
                subs_0[std::to_string(s)] = std::move(site_obj);
            }
            j["substitutions"] = {{"0", std::move(subs_0)}};
        }

        // Test Results
        j["test results"] = {
            {"P-value threshold", finite_or_null(p_threshold)},
            {"tested", tested_branches.size()},
            {"positive test results", positive_branches.size()}
        };

        // Tested map
        nlohmann::json tested_map = nlohmann::json::object();
        for (const auto& [name, bres] : branches) {
            tested_map[name] = bres.is_tested ? "test" : "background";
        }
        j["tested"] = {{"0", tested_map}};

        // Timers & Runtime
        j["timers"] = {
            {"Overall", {{"timer", static_cast<int>(std::isfinite(runtime_seconds) ? runtime_seconds : 0.0)}, {"order", 0}}}
        };
        j["runtime"] = HYPHY3_VERSION;

        return j;
    }

nlohmann::json ABSRELResult::to_modern_json(const Tree& tree, const Alignment& aln, const Provenance& prov) const {
        AnalysisMetadata meta{
            "absrel",
            "Adaptive Branch-Site Random Effects Likelihood",
            "3.0.0",
            "branch_site_selection",
            "aBSREL (Adaptive branch-site random effects likelihood) uses an adaptive random effects branch-site model framework to test whether each branch has evolved under positive selection, inferring an optimal number of rate categories per branch.",
            {citation("Smith MD, Wertheim JO, Weaver S, Murrell B, Scheffler K, Kosakovsky Pond SL (2015). Less Is More: An Adaptive Branch-Site Random Effects Model for Efficient Detection of Episodic Diversifying Selection. Mol Biol Evol 32(5): 1342-1353.",
                      "10.1093/molbev/msv022", "25697341")},
            {
                {"p_threshold", finite_or_null(p_threshold)},
                {"tested_branches", tested_branches.size()}
            }
        };

        nlohmann::json j = new_analysis_json(meta, prov);
        // Preserve measured runtime when the caller supplied no real provenance.
        if (prov.invocation.cli_command.empty() && prov.inputs.empty() &&
            j["provenance"].contains("execution")) {
            j["provenance"]["execution"]["wall_time_seconds"] = finite_or_null(runtime_seconds);
        }
        j["dataset"] = dataset_block(aln);
        j["phylogeny"] = phylogeny_block(
            tree, "",
            [this](const TreeNode& node) {
                std::map<std::string, Scalar> lengths;
                auto it = branches.find(node.name);
                if (it != branches.end()) {
                    lengths["baseline_mg94"] = it->second.baseline_branch_length;
                    lengths["full_adaptive"] = it->second.full_branch_length;
                }
                return lengths;
            },
            [this](const TreeNode& node) -> nlohmann::json {
                auto it = branches.find(node.name);
                if (it == branches.end()) return nlohmann::json::object();
                const auto& bres = it->second;
                nlohmann::json entry;
                entry["rate_classes"] = bres.rate_classes;
                entry["baseline_omega"] = finite_or_null(bres.baseline_omega);
                entry["full_es"] = finite_or_null(bres.full_es);
                entry["full_en"] = finite_or_null(bres.full_en);
                entry["is_tested"] = bres.is_tested;
                entry["is_positive"] = bres.is_positive;
                const auto& rd = bres.rate_distribution;
                if (rd.rates.size() != rd.weights.size()) {
                    throw std::runtime_error(
                        "absrel: rate_distribution length mismatch on branch '" +
                        node.name + "' (rates=" + std::to_string(rd.rates.size()) +
                        ", weights=" + std::to_string(rd.weights.size()) + ")");
                }
                nlohmann::json rdist = nlohmann::json::array();
                for (size_t k = 0; k < rd.rates.size(); ++k) {
                    rdist.push_back({
                        {"omega", finite_or_null(rd.rates[k])},
                        {"proportion", finite_or_null(rd.weights[k])}
                    });
                }
                entry["rate_distribution"] = rdist;
                if (bres.is_tested) {
                    entry["lrt"] = finite_or_null(bres.lrt);
                    entry["uncorrected_p_value"] = finite_or_null(bres.uncorrected_p_value);
                    entry["corrected_p_value"] = finite_or_null(bres.corrected_p_value);
                    entry["sites_ebf_100"] = bres.sites_ebf_100;
                }
                return entry;
            });

        // Model fits
        if (gtr_fit.parameters > 0 || gtr_fit.log_likelihood != 0.0) {
            j["model_fits"]["nucleotide_gtr"] = nucleotide_gtr_fit(
                aln, gtr_params, gtr_fit.log_likelihood, gtr_fit.aicc,
                static_cast<int>(gtr_fit.parameters));
        }
        j["model_fits"]["baseline_mg94"] = fit_entry(
            "Baseline MG94xREV model with individual branch omegas and branch lengths",
            baseline_fit.log_likelihood, baseline_fit.aicc,
            static_cast<int>(baseline_fit.parameters));
        j["model_fits"]["full_adaptive"] = fit_entry(
            "Full adaptive aBSREL mixture model with branch-specific rate categories",
            full_adaptive_fit.log_likelihood, full_adaptive_fit.aicc,
            static_cast<int>(full_adaptive_fit.parameters));

        // Statistical tests
        j["statistical_tests"]["branch_level_summary"] = {
            {"method", "Adaptive Branch-Site Random Effects Likelihood (aBSREL)"},
            {"test_statistic", "Likelihood Ratio Test (LRT)"},
            {"distribution", "Asymptotic mixture distribution"},
            {"multiple_testing_correction", "Holm-Bonferroni step-down procedure"},
            {"threshold", finite_or_null(p_threshold)},
            {"tested_branches_count", static_cast<int>(tested_branches.size())},
            {"positive_branches_count", static_cast<int>(positive_branches.size())},
            {"positive_branches", positive_branches}
        };

        // Branch results (columnar; ColumnarResults enforces equal-length)
        ColumnarResults table;
        std::vector<std::string> col_branch;
        std::vector<int> col_k, col_ebf;
        std::vector<double> col_base_omega, col_len, col_lrt, col_raw_p, col_adj_p;
        std::vector<bool> col_pos;

        for (const auto& bname : tested_branches) {
            auto it = branches.find(bname);
            if (it != branches.end()) {
                const auto& bres = it->second;
                col_branch.push_back(bname);
                col_k.push_back(bres.rate_classes);
                col_base_omega.push_back(bres.baseline_omega);
                col_len.push_back(bres.full_branch_length);
                col_lrt.push_back(bres.lrt);
                col_raw_p.push_back(bres.uncorrected_p_value);
                col_adj_p.push_back(bres.corrected_p_value);
                col_ebf.push_back(bres.sites_ebf_100);
                col_pos.push_back(bres.is_positive);
            }
        }

        table.add_column("branch", {"string", "Branch name in phylogeny"}, col_branch);
        table.add_column("rate_classes", {"integer", "Number of inferred omega rate classes"}, col_k);
        table.add_column("baseline_omega", {"number", "Baseline single omega estimate"}, col_base_omega);
        table.add_column("full_branch_length", {"number", "Estimated branch length under full adaptive model", "substitutions/site"}, col_len);
        table.add_column("lrt", {"number", "Likelihood ratio test statistic for episodic positive selection"}, col_lrt);
        table.add_column("uncorrected_p_value", {"number", "Asymptotic uncorrected p-value"}, col_raw_p);
        table.add_column("corrected_p_value", {"number", "Holm-Bonferroni corrected p-value"}, col_adj_p);
        table.add_column("sites_ebf_100", {"integer", "Number of sites with Empirical Bayes Factor (EBF) >= 100 favoring selection"}, col_ebf);
        table.add_column("positive", {"boolean", "Flag indicating episodic diversifying selection at threshold"}, col_pos);
        j["branch_results"] = table.to_json();

        nlohmann::json mr = nlohmann::json::object();
        if (!unconstrained_site_log_l.empty()) {
            mr["unconstrained_site_log_likelihood"] = sanitized_doubles(unconstrained_site_log_l);
        }
        nlohmann::json tested_sll = nlohmann::json::object();
        nlohmann::json branch_ebf = nlohmann::json::object();
        for (const auto& bname : tested_branches) {
            auto it = branches.find(bname);
            if (it == branches.end()) continue;
            const auto& bres = it->second;
            if (!bres.tested_null_site_log_l.empty()) {
                tested_sll[bname] = sanitized_doubles(bres.tested_null_site_log_l);
            }
            if (!bres.site_ebf.empty() && bres.rate_classes >= 2 &&
                !bres.rate_distribution.rates.empty() && bres.rate_distribution.rates.back() > 1.0) {
                branch_ebf[bname] = sanitized_doubles(bres.site_ebf);
            }
        }
        if (!tested_sll.empty()) {
            mr["tested_site_log_likelihood"] = std::move(tested_sll);
        }
        if (!branch_ebf.empty()) {
            mr["branch_site_ebf"] = std::move(branch_ebf);
        }
        if (!mr.empty()) {
            j["method_results"] = std::move(mr);
        }

        return j;
    }

} // namespace hyphy::analyses
