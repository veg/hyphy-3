#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/string_view.h>
#include <nanobind/stl/vector.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/shared_ptr.h>
#include <nanobind/stl/unordered_map.h>
#include <nanobind/stl/map.h>
#include <nanobind/stl/function.h>
#include <nanobind/stl/array.h>
#include <nanobind/stl/optional.h>
#include <nanobind/eigen/dense.h>

#include "hyphy/core/types.hpp"
#include "hyphy/core/genetic_code.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/core/rate_matrix.hpp"
#include "hyphy/core/likelihood.hpp"
#include "hyphy/analyses/fel.hpp"
#include "hyphy/analyses/meme.hpp"
#include "hyphy/analyses/busted.hpp"
#include "hyphy/analyses/absrel.hpp"
#include "hyphy/analyses/relax.hpp"
#include "hyphy/analyses/fubar.hpp"
#include "hyphy/analyses/prime.hpp"
#include "hyphy/analyses/forecast.hpp"
#include "hyphy/core/neighbor_joining.hpp"
#include "hyphy/analyses/gard.hpp"
#include "hyphy/analyses/slac.hpp"
#include "hyphy/analyses/directional_fel.hpp"
#include "hyphy/core/ohmic_network.hpp"
#include "hyphy/core/wheatstone_likelihood.hpp"
#include "hyphy/analyses/ohmic.hpp"
#include "hyphy/core/hierarchical_alignment.hpp"
#include "hyphy/analyses/horizon_bubbles.hpp"
#include "hyphy/core/preferences.hpp"
#include "hyphy/core/esm_bridge.hpp"
#include "hyphy/analyses/esm_selection.hpp"
#include "hyphy/analyses/epistatic_landscape.hpp"
#include "hyphy/analyses/code_scan.hpp"
#include "hyphy/analyses/dual_frame.hpp"

namespace nb = nanobind;
using namespace nb::literals;
using namespace hyphy::core;
using namespace hyphy::analyses;

NB_MODULE(_hyphy3, m) {
    m.doc() = "HyPhy 3: Next-Generation High-Performance Molecular Evolution & Phylogenetics";

    // GeneticCode
    nb::class_<GeneticCode>(m, "GeneticCode")
        .def_static("universal", &GeneticCode::universal)
        .def_static("from_name", &GeneticCode::from_name, "name"_a)
        .def_ro("name", &GeneticCode::name)
        .def_ro("num_sense_codons", &GeneticCode::num_sense_codons);

    // TreeNode
    nb::class_<TreeNode>(m, "TreeNode")
        .def_ro("id", &TreeNode::id)
        .def_ro("name", &TreeNode::name)
        .def_ro("support_label", &TreeNode::support_label)
        .def_ro("parent_id", &TreeNode::parent_id)
        .def_ro("children", &TreeNode::children)
        .def_rw("branch_length", &TreeNode::branch_length)
        .def_ro("is_leaf", &TreeNode::is_leaf);

    // Tree
    nb::class_<Tree>(m, "Tree")
        .def(nb::init<>())
        .def_static("from_newick", &Tree::from_newick, "newick"_a, "keep_rooted"_a = true)
        .def_static("from_newick_file", &Tree::from_newick_file, "filepath"_a, "keep_rooted"_a = true)
        .def("num_nodes", &Tree::num_nodes)
        .def("num_leaves", &Tree::num_leaves)
        .def_ro("root_id", &Tree::root_id)
        .def_ro("post_order", &Tree::post_order)
        .def_ro("nodes", &Tree::nodes)
        .def_ro("leaf_name_to_id", &Tree::leaf_name_to_id)
        .def("get_branch_lengths", [](const Tree& tree) {
            std::vector<Scalar> bl(tree.num_nodes(), 0.0);
            for (size_t i = 0; i < tree.nodes.size(); ++i) {
                bl[i] = tree.nodes[i].branch_length;
            }
            return bl;
        })
        .def("set_branch_lengths", [](Tree& tree, const std::vector<Scalar>& bl) {
            for (size_t i = 0; i < tree.nodes.size() && i < bl.size(); ++i) {
                tree.nodes[i].branch_length = bl[i];
            }
        })
        .def("get_branch_length", [](const Tree& tree, int32_t id) {
            return tree.nodes.at(id).branch_length;
        }, "id"_a)
        .def("set_branch_length", [](Tree& tree, int32_t id, Scalar length) {
            tree.nodes.at(id).branch_length = length;
        }, "id"_a, "length"_a);

    // Alignment
    nb::class_<Alignment>(m, "Alignment")
        .def(nb::init<>())
        .def_static("load", [](const std::string& filepath, std::shared_ptr<const GeneticCode> code) {
            return Alignment::load(filepath, std::move(code));
        }, "filepath"_a, "code"_a = GeneticCode::universal(), nb::call_guard<nb::gil_scoped_release>())
        .def_static("load_nucleotide", [](const std::string& filepath) { return Alignment::load_nucleotide(filepath); }, "filepath"_a, nb::call_guard<nb::gil_scoped_release>())
        .def_static("from_fasta", [](const std::string& filepath, std::shared_ptr<const GeneticCode> code) {
            return Alignment::from_fasta(filepath, std::move(code));
        }, "filepath"_a, "code"_a = GeneticCode::universal(), nb::call_guard<nb::gil_scoped_release>())
        .def_static("from_fasta_nucleotide", [](const std::string& filepath) { return Alignment::from_fasta_nucleotide(filepath); }, "filepath"_a, nb::call_guard<nb::gil_scoped_release>())
        .def_static("from_nexus", [](const std::string& filepath, std::shared_ptr<const GeneticCode> code) {
            return Alignment::from_nexus(filepath, std::move(code));
        }, "filepath"_a, "code"_a = GeneticCode::universal(), nb::call_guard<nb::gil_scoped_release>())
        .def_static("from_nexus_nucleotide", [](const std::string& filepath) { return Alignment::from_nexus_nucleotide(filepath); }, "filepath"_a, nb::call_guard<nb::gil_scoped_release>())
        .def("slice_nucleotide", &Alignment::slice_nucleotide, "start"_a, "end"_a)
        .def_ro("num_taxa", &Alignment::num_taxa)
        .def_prop_ro("num_sequences", [](const Alignment& a) { return a.num_taxa; })
        .def_ro("num_codons", &Alignment::num_codons)
        .def_ro("num_nucleotides", &Alignment::num_nucleotides)
        .def_prop_ro("num_sites", [](const Alignment& a) { return a.num_codons; })
        .def_prop_ro("num_patterns", [](const Alignment& a) { return a.patterns.size(); })
        .def_ro("embedded_tree_newick", &Alignment::embedded_tree_newick)
        .def_ro("taxon_names", &Alignment::taxon_names)
        .def_ro("site_homology_posteriors", &Alignment::site_homology_posteriors)
        .def_static("from_hnex", [](const std::string& path_or_str, const std::string& code_name, int component_id) {
            HierarchicalArchive arch = HierarchicalArchive::is_hnex_text(path_or_str)
                ? HierarchicalArchive::from_hnex_str(path_or_str)
                : HierarchicalArchive::load(path_or_str, component_id);
            auto gcode = code_name.empty() ? std::shared_ptr<const GeneticCode>(nullptr) : GeneticCode::from_name(code_name);
            MaterializeOptions opts;
            opts.component_id = component_id;
            opts.allow_auto_mito_code = code_name.empty();
            return arch.materialize_component(0, opts, gcode);
        }, "filepath_or_str"_a, "code_name"_a = "", "component_id"_a = -1, nb::call_guard<nb::gil_scoped_release>());

    // MG94Parameters
    nb::class_<MG94Parameters>(m, "MG94Parameters")
        .def(nb::init<>())
        .def_rw("alpha", &MG94Parameters::alpha)
        .def_rw("beta", &MG94Parameters::beta)
        .def_rw("theta_AC", &MG94Parameters::theta_AC)
        .def_rw("theta_AT", &MG94Parameters::theta_AT)
        .def_rw("theta_CG", &MG94Parameters::theta_CG)
        .def_rw("theta_CT", &MG94Parameters::theta_CT)
        .def_rw("theta_GT", &MG94Parameters::theta_GT)
        .def_rw("delta", &MG94Parameters::delta)
        .def_rw("psi", &MG94Parameters::psi);

    // FEL Settings, Results & Analyzer
    nb::class_<FELSettings>(m, "FELSettings")
        .def(nb::init<>())
        .def_rw("p_value_threshold", &FELSettings::p_value_threshold)
        .def_rw("full_model", &FELSettings::full_model)
        .def_rw("srv", &FELSettings::srv)
        .def_rw("test_branches", &FELSettings::test_branches)
        .def_rw("test_branch_regex", &FELSettings::test_branch_regex)
        .def_rw("test_branch_names", &FELSettings::test_branch_names);

    nb::class_<SubstitutionEvent>(m, "SubstitutionEvent")
        .def_ro("node_id", &SubstitutionEvent::node_id)
        .def_ro("branch_name", &SubstitutionEvent::branch_name)
        .def_ro("is_tested", &SubstitutionEvent::is_tested)
        .def_ro("branch_length", &SubstitutionEvent::branch_length)
        .def_ro("parent_codon", &SubstitutionEvent::parent_codon)
        .def_ro("child_codon", &SubstitutionEvent::child_codon)
        .def_prop_ro("parent_aa", [](const SubstitutionEvent& ev) { return std::string(1, ev.parent_aa); })
        .def_prop_ro("child_aa", [](const SubstitutionEvent& ev) { return std::string(1, ev.child_aa); })
        .def_ro("nt_distance", &SubstitutionEvent::nt_distance)
        .def_ro("is_synonymous", &SubstitutionEvent::is_synonymous)
        .def_ro("transition_prob", &SubstitutionEvent::transition_prob)
        .def_ro("surprise_bits", &SubstitutionEvent::surprise_bits);

    nb::class_<SiteSubstitutions>(m, "SiteSubstitutions")
        .def_ro("site_index", &SiteSubstitutions::site_index)
        .def_ro("root_codon", &SiteSubstitutions::root_codon)
        .def_prop_ro("root_aa", [](const SiteSubstitutions& s) { return std::string(1, s.root_aa); })
        .def_ro("events", &SiteSubstitutions::events)
        .def_ro("syn_test", &SiteSubstitutions::syn_test)
        .def_ro("nonsyn_test", &SiteSubstitutions::nonsyn_test)
        .def_ro("syn_bg", &SiteSubstitutions::syn_bg)
        .def_ro("nonsyn_bg", &SiteSubstitutions::nonsyn_bg)
        .def_ro("subs_1nt", &SiteSubstitutions::subs_1nt)
        .def_ro("subs_2nt", &SiteSubstitutions::subs_2nt)
        .def_ro("subs_3nt", &SiteSubstitutions::subs_3nt)
        .def_ro("mean_surprise_bits", &SiteSubstitutions::mean_surprise_bits)
        .def_ro("total_surprise_bits", &SiteSubstitutions::total_surprise_bits)
        .def_ro("mean_branch_length", &SiteSubstitutions::mean_branch_length)
        .def_ro("site_perplexity", &SiteSubstitutions::site_perplexity)
        .def_ro("summary_string", &SiteSubstitutions::summary_string)
        .def_ro("summary_string_partitioned", &SiteSubstitutions::summary_string_partitioned);

    nb::class_<SiteResult>(m, "FELSiteResult")
        .def_ro("site_index", &SiteResult::site_index)
        .def_ro("alpha", &SiteResult::alpha)
        .def_ro("beta", &SiteResult::beta)
        .def_ro("beta_nuisance", &SiteResult::beta_nuisance)
        .def_ro("beta_background", &SiteResult::beta_nuisance)
        .def_ro("alpha_null", &SiteResult::alpha_null)
        .def_ro("lrt", &SiteResult::lrt)
        .def_ro("p_value", &SiteResult::p_value)
        .def_ro("total_branch_length", &SiteResult::total_branch_length)
        .def_ro("log_l_alt", &SiteResult::log_l_alt)
        .def_ro("log_l_null", &SiteResult::log_l_null)
        .def_ro("expected_neutral_nonsyn", &SiteResult::expected_neutral_nonsyn)
        .def_ro("invariant_aa_zero_ds", &SiteResult::invariant_aa_zero_ds)
        .def_ro("in_synonymous_island", &SiteResult::in_synonymous_island)
        .def_ro("invariant_diagnostic", &SiteResult::invariant_diagnostic)
        .def_ro("subs", &SiteResult::subs);

    nb::class_<FELAnalyzer>(m, "FELAnalyzer")
        .def("__init__", [](FELAnalyzer* self, Tree tree, Alignment aln, const MG94Parameters& params, const FELSettings& settings) {
            new (self) FELAnalyzer(std::move(tree), std::move(aln), params, settings);
        }, "tree"_a, "alignment"_a, "params"_a = MG94Parameters{}, "settings"_a = FELSettings{})
        .def_static("create_and_fit", [](Tree tree, Alignment aln, const FELSettings& settings) {
            return FELAnalyzer::create_and_fit(std::move(tree), std::move(aln), settings);
        }, "tree"_a, "alignment"_a, "settings"_a = FELSettings{}, nb::call_guard<nb::gil_scoped_release>())
        .def_static("create_and_fit", [](Tree tree, Alignment aln, Scalar pvalue_threshold, bool full_model) {
            return FELAnalyzer::create_and_fit(std::move(tree), std::move(aln), pvalue_threshold, nullptr, full_model);
        }, "tree"_a, "alignment"_a, "pvalue_threshold"_a = 0.1, "full_model"_a = true, nb::call_guard<nb::gil_scoped_release>())
        .def("run", &FELAnalyzer::run, "show_progress"_a = false, "force_progress"_a = false, nb::call_guard<nb::gil_scoped_release>())
        .def("to_json", [](const FELAnalyzer& fel, const std::string& fmt) {
            auto format = (fmt == "legacy") ? JSONFormat::Legacy : JSONFormat::ModernV3;
            return fel.to_json("", "", format).dump();
        }, "format"_a = "modern")
        .def("to_legacy_json", [](const FELAnalyzer& fel) {
            return fel.to_legacy_json().dump();
        })
        .def("to_modern_json", [](const FELAnalyzer& fel) {
            return fel.to_modern_json().dump();
        })
        .def_ro("global_log_l", &FELAnalyzer::global_log_l)
        .def_ro("global_aicc", &FELAnalyzer::global_aicc)
        .def_ro("site_results", &FELAnalyzer::site_results)
        .def_ro("num_tested", &FELAnalyzer::num_tested)
        .def_ro("num_background", &FELAnalyzer::num_background)
        .def_ro("test_branch_names", &FELAnalyzer::test_branch_names)
        .def_ro("bg_branch_names", &FELAnalyzer::bg_branch_names)
        .def_ro("is_test_branch", &FELAnalyzer::is_test_branch)
        .def_ro("settings", &FELAnalyzer::settings);

    // MEME Results & Analyzer
    nb::class_<MEMESiteResult>(m, "MEMESiteResult")
        .def_ro("site_index", &MEMESiteResult::site_index)
        .def_ro("alpha", &MEMESiteResult::alpha)
        .def_ro("beta1", &MEMESiteResult::beta1)
        .def_ro("p1", &MEMESiteResult::p1)
        .def_ro("beta_plus", &MEMESiteResult::beta_plus)
        .def_ro("p_plus", &MEMESiteResult::p_plus)
        .def_ro("lrt", &MEMESiteResult::lrt)
        .def_ro("p_value", &MEMESiteResult::p_value)
        .def_ro("branches_under_selection", &MEMESiteResult::branches_under_selection)
        .def_ro("total_branch_length", &MEMESiteResult::total_branch_length)
        .def_ro("log_l_meme", &MEMESiteResult::log_l_meme)
        .def_ro("log_l_fel", &MEMESiteResult::log_l_fel)
        .def_ro("p_value_meme_vs_fel", &MEMESiteResult::p_value_meme_vs_fel)
        .def_ro("branch_ebf", &MEMESiteResult::branch_ebf);

    nb::class_<MEMEAnalyzer>(m, "MEMEAnalyzer")
        .def("__init__", [](MEMEAnalyzer* self, Tree tree, Alignment aln, const MG94Parameters& params) {
            new (self) MEMEAnalyzer(std::move(tree), std::move(aln), params);
        }, "tree"_a, "alignment"_a, "params"_a = MG94Parameters{})
        .def_static("create_and_fit", [](Tree tree, Alignment aln, Scalar pvalue_threshold, bool full_model) {
            return MEMEAnalyzer::create_and_fit(std::move(tree), std::move(aln), pvalue_threshold, nullptr, full_model);
        }, "tree"_a, "alignment"_a, "pvalue_threshold"_a = 0.1, "full_model"_a = true, nb::call_guard<nb::gil_scoped_release>())
        .def("run", &MEMEAnalyzer::run, "show_progress"_a = false, "force_progress"_a = false, nb::call_guard<nb::gil_scoped_release>())
        .def("to_json", [](const MEMEAnalyzer& meme, const std::string& fmt) {
            auto format = (fmt == "legacy") ? JSONFormat::Legacy : JSONFormat::ModernV3;
            return meme.to_json(format).dump();
        }, "format"_a = "modern")
        .def("to_legacy_json", [](const MEMEAnalyzer& meme) {
            return meme.to_legacy_json().dump();
        })
        .def("to_modern_json", [](const MEMEAnalyzer& meme) {
            return meme.to_modern_json().dump();
        })
        .def_ro("global_log_l", &MEMEAnalyzer::global_log_l)
        .def_ro("global_aicc", &MEMEAnalyzer::global_aicc)
        .def_ro("site_results", &MEMEAnalyzer::site_results);

    // BUSTED Results & Analyzer
    nb::class_<BUSTEDSettings>(m, "BUSTEDSettings")
        .def(nb::init<>())
        .def_rw("full_auto", &BUSTEDSettings::full_auto)
        .def_rw("num_rate_classes", &BUSTEDSettings::num_rate_classes)
        .def_rw("srv", &BUSTEDSettings::srv)
        .def_rw("num_syn_rate_classes", &BUSTEDSettings::num_syn_rate_classes)
        .def_rw("auto_select_k", &BUSTEDSettings::auto_select_k)
        .def_rw("max_k", &BUSTEDSettings::max_k)
        .def_rw("refine_branch_lengths", &BUSTEDSettings::refine_branch_lengths)
        .def_rw("multiple_hits", &BUSTEDSettings::multiple_hits)
        .def_rw("error_sink", &BUSTEDSettings::error_sink)
        .def_rw("error_sink_max_weight", &BUSTEDSettings::error_sink_max_weight)
        .def_rw("error_sink_bf_threshold", &BUSTEDSettings::error_sink_bf_threshold)
        .def_rw("test_branches", &BUSTEDSettings::test_branches)
        .def_rw("phenotype_mode", &BUSTEDSettings::phenotype_mode)
        .def_rw("relax_mode", &BUSTEDSettings::relax_mode)
        .def_rw("include_relax_in_ph", &BUSTEDSettings::include_relax_in_ph)
        .def_rw("comparison_branches", &BUSTEDSettings::comparison_branches)
        .def_rw("p_value_threshold", &BUSTEDSettings::p_value_threshold);

    nb::class_<BUSTEDRateDistribution>(m, "BUSTEDRateDistribution")
        .def_ro("omegas", &BUSTEDRateDistribution::omegas)
        .def_ro("weights", &BUSTEDRateDistribution::weights)
        .def_ro("syn_rates", &BUSTEDRateDistribution::syn_rates)
        .def_ro("syn_weights", &BUSTEDRateDistribution::syn_weights)
        .def_ro("error_sink_weight", &BUSTEDRateDistribution::error_sink_weight)
        .def_ro("annotations", &BUSTEDRateDistribution::annotations);

    nb::class_<BUSTEDFit>(m, "BUSTEDFit")
        .def_ro("log_likelihood", &BUSTEDFit::log_likelihood)
        .def_ro("aicc", &BUSTEDFit::aicc)
        .def_ro("tree_scale", &BUSTEDFit::tree_scale)
        .def_ro("num_rate_classes", &BUSTEDFit::num_rate_classes)
        .def_ro("test_distribution", &BUSTEDFit::test_distribution)
        .def_ro("has_background_distribution", &BUSTEDFit::has_background_distribution)
        .def_ro("background_distribution", &BUSTEDFit::background_distribution)
        .def_ro("branch_lengths", &BUSTEDFit::branch_lengths)
        .def_ro("delta", &BUSTEDFit::delta)
        .def_ro("psi", &BUSTEDFit::psi)
        .def_ro("frac_delta", &BUSTEDFit::frac_delta)
        .def_ro("frac_psi", &BUSTEDFit::frac_psi)
        .def_ro("error_sink_weight", &BUSTEDFit::error_sink_weight);

    nb::class_<BUSTEDResult>(m, "BUSTEDResult")
        .def_ro("optimal_k", &BUSTEDResult::optimal_k)
        .def_ro("lrt", &BUSTEDResult::lrt)
        .def_ro("p_value", &BUSTEDResult::p_value)
        .def_ro("unconstrained", &BUSTEDResult::unconstrained)
        .def_ro("constrained", &BUSTEDResult::constrained)
        .def_ro("has_background_test", &BUSTEDResult::has_background_test)
        .def_ro("background_lrt", &BUSTEDResult::background_lrt)
        .def_ro("background_p_value", &BUSTEDResult::background_p_value)
        .def_ro("shared_lrt", &BUSTEDResult::shared_lrt)
        .def_ro("shared_p_value", &BUSTEDResult::shared_p_value)
        .def_ro("shared_df", &BUSTEDResult::shared_df)
        .def_ro("union_intersection_p_value", &BUSTEDResult::union_intersection_p_value)
        .def_ro("background_delta_aicc", &BUSTEDResult::background_delta_aicc)
        .def_ro("background_neutral_supported", &BUSTEDResult::background_neutral_supported)
        .def_ro("ranking_score", &BUSTEDResult::ranking_score)
        .def_ro("phenotype_associated", &BUSTEDResult::phenotype_associated)
        .def_ro("phenotype_verdict", &BUSTEDResult::phenotype_verdict)
        .def_ro("constrained_background", &BUSTEDResult::constrained_background)
        .def_ro("shared_distributions", &BUSTEDResult::shared_distributions)
        .def_ro("has_relax_test", &BUSTEDResult::has_relax_test)
        .def_ro("relax_k", &BUSTEDResult::relax_k)
        .def_ro("relax_lrt", &BUSTEDResult::relax_lrt)
        .def_ro("relax_p_value", &BUSTEDResult::relax_p_value)
        .def_ro("relax_direction", &BUSTEDResult::relax_direction)
        .def_ro("relax_alternative", &BUSTEDResult::relax_alternative)
        .def_ro("settings", &BUSTEDResult::settings)
        .def_ro("evidence_ratios", &BUSTEDResult::evidence_ratios)
        .def_ro("runtime_seconds", &BUSTEDResult::runtime_seconds);

    nb::class_<BUSTEDAnalyzer>(m, "BUSTEDAnalyzer")
        .def("__init__", [](BUSTEDAnalyzer* self, Tree tree, Alignment aln, const MG94Parameters& params) {
            new (self) BUSTEDAnalyzer(std::move(tree), std::move(aln), params);
        }, "tree"_a, "alignment"_a, "params"_a = MG94Parameters{})
        .def_static("create_and_fit", [](Tree tree, Alignment aln) {
            return BUSTEDAnalyzer::create_and_fit(std::move(tree), std::move(aln));
        }, "tree"_a, "alignment"_a, nb::call_guard<nb::gil_scoped_release>())
        .def("run", &BUSTEDAnalyzer::run, "settings"_a = BUSTEDSettings{}, "show_progress"_a = false, "force_progress"_a = false, nb::call_guard<nb::gil_scoped_release>())
        .def("to_json", [](const BUSTEDAnalyzer& busted, const BUSTEDResult& res, const std::string& fmt) {
            auto format = (fmt == "legacy") ? JSONFormat::Legacy : JSONFormat::ModernV3;
            return busted.to_json(res, format).dump();
        }, "res"_a, "format"_a = "modern")
        .def("to_legacy_json", [](const BUSTEDAnalyzer& busted, const BUSTEDResult& res) {
            return busted.to_legacy_json(res).dump();
        })
        .def("to_modern_json", [](const BUSTEDAnalyzer& busted, const BUSTEDResult& res) {
            return busted.to_modern_json(res).dump();
        });

    // aBSREL Results & Analyzer
    nb::class_<ABSRELSettings>(m, "ABSRELSettings")
        .def(nb::init<>())
        .def_rw("max_rate_classes", &ABSRELSettings::max_rate_classes)
        .def_rw("p_threshold", &ABSRELSettings::p_threshold)
        .def_rw("test_branches", &ABSRELSettings::test_branches)
        .def_rw("verbose", &ABSRELSettings::verbose);

    nb::class_<ABSRELRateDistribution>(m, "ABSRELRateDistribution")
        .def(nb::init<>())
        .def_ro("rates", &ABSRELRateDistribution::rates)
        .def_ro("weights", &ABSRELRateDistribution::weights);

    nb::class_<ABSRELBranchResult>(m, "ABSRELBranchResult")
        .def(nb::init<>())
        .def_ro("branch_name", &ABSRELBranchResult::branch_name)
        .def_ro("node_id", &ABSRELBranchResult::node_id)
        .def_ro("baseline_omega", &ABSRELBranchResult::baseline_omega)
        .def_ro("baseline_branch_length", &ABSRELBranchResult::baseline_branch_length)
        .def_ro("rate_classes", &ABSRELBranchResult::rate_classes)
        .def_ro("rate_distribution", &ABSRELBranchResult::rate_distribution)
        .def_ro("full_branch_length", &ABSRELBranchResult::full_branch_length)
        .def_ro("full_es", &ABSRELBranchResult::full_es)
        .def_ro("full_en", &ABSRELBranchResult::full_en)
        .def_ro("lrt", &ABSRELBranchResult::lrt)
        .def_ro("uncorrected_p_value", &ABSRELBranchResult::uncorrected_p_value)
        .def_ro("corrected_p_value", &ABSRELBranchResult::corrected_p_value)
        .def_ro("is_tested", &ABSRELBranchResult::is_tested)
        .def_ro("is_positive", &ABSRELBranchResult::is_positive)
        .def_ro("sites_ebf_100", &ABSRELBranchResult::sites_ebf_100)
        .def_ro("site_ebf", &ABSRELBranchResult::site_ebf);

    nb::class_<ABSRELFitSummary>(m, "ABSRELFitSummary")
        .def(nb::init<>())
        .def_ro("log_likelihood", &ABSRELFitSummary::log_likelihood)
        .def_ro("parameters", &ABSRELFitSummary::parameters)
        .def_ro("aicc", &ABSRELFitSummary::aicc);

    nb::class_<ABSRELResult>(m, "ABSRELResult")
        .def(nb::init<>())
        .def_ro("gtr_fit", &ABSRELResult::gtr_fit)
        .def_ro("baseline_fit", &ABSRELResult::baseline_fit)
        .def_ro("full_adaptive_fit", &ABSRELResult::full_adaptive_fit)
        .def_ro("branches", &ABSRELResult::branches)
        .def_ro("tested_branches", &ABSRELResult::tested_branches)
        .def_ro("positive_branches", &ABSRELResult::positive_branches)
        .def_ro("p_threshold", &ABSRELResult::p_threshold)
        .def_ro("runtime_seconds", &ABSRELResult::runtime_seconds)
        .def("to_json", [](const ABSRELResult& res, const Tree& tree, const Alignment& aln, const std::string& fmt) {
            auto format = (fmt == "legacy") ? JSONFormat::Legacy : JSONFormat::ModernV3;
            return res.to_json(tree, aln, format).dump();
        }, "tree"_a, "alignment"_a, "format"_a = "modern")
        .def("to_legacy_json", [](const ABSRELResult& res, const Tree& tree, const Alignment& aln) {
            return res.to_legacy_json(tree, aln).dump();
        }, "tree"_a, "alignment"_a)
        .def("to_modern_json", [](const ABSRELResult& res, const Tree& tree, const Alignment& aln) {
            return res.to_modern_json(tree, aln).dump();
        }, "tree"_a, "alignment"_a);

    nb::class_<ABSRELAnalyzer>(m, "ABSRELAnalyzer")
        .def("__init__", [](ABSRELAnalyzer* self, Tree tree, Alignment aln, const ABSRELSettings& settings) {
            new (self) ABSRELAnalyzer(std::move(tree), std::move(aln), settings);
        }, "tree"_a, "alignment"_a, "settings"_a = ABSRELSettings{})
        .def_static("create", &ABSRELAnalyzer::create, "tree"_a, "alignment"_a, "settings"_a = ABSRELSettings{}, nb::call_guard<nb::gil_scoped_release>())
        .def("run", [](ABSRELAnalyzer& absrel, bool show_progress, bool force_progress) {
            return absrel.run(nullptr, show_progress, force_progress);
        }, "show_progress"_a = false, "force_progress"_a = false, nb::call_guard<nb::gil_scoped_release>());

    // RELAX Results & Analyzer
    nb::enum_<RELAXDomainOmegaMode>(m, "RELAXDomainOmegaMode")
        .value("Auto", RELAXDomainOmegaMode::Auto)
        .value("SharedSupport", RELAXDomainOmegaMode::SharedSupport)
        .value("Independent", RELAXDomainOmegaMode::Independent);

    nb::class_<RELAXDomainFitRow>(m, "RELAXDomainFitRow")
        .def(nb::init<>())
        .def_ro("name", &RELAXDomainFitRow::name)
        .def_ro("range_1based", &RELAXDomainFitRow::range_1based)
        .def_ro("num_codons", &RELAXDomainFitRow::num_codons)
        .def_ro("k", &RELAXDomainFitRow::k)
        .def_ro("log_l_null", &RELAXDomainFitRow::log_l_null)
        .def_ro("log_l_alt", &RELAXDomainFitRow::log_l_alt)
        .def_ro("lrt", &RELAXDomainFitRow::lrt)
        .def_ro("p_value", &RELAXDomainFitRow::p_value)
        .def_ro("holm_p_value", &RELAXDomainFitRow::holm_p_value)
        .def_ro("call", &RELAXDomainFitRow::call)
        .def_ro("mean_test_coverage", &RELAXDomainFitRow::mean_test_coverage)
        .def_ro("mean_reference_coverage", &RELAXDomainFitRow::mean_reference_coverage)
        .def_ro("test_to_ref_coverage_ratio", &RELAXDomainFitRow::test_to_ref_coverage_ratio)
        .def_ro("truncation_flag", &RELAXDomainFitRow::truncation_flag);

    nb::class_<RELAXDomainAnalysis>(m, "RELAXDomainAnalysis")
        .def(nb::init<>())
        .def_ro("enabled", &RELAXDomainAnalysis::enabled)
        .def_ro("omega_mode", &RELAXDomainAnalysis::omega_mode)
        .def_ro("num_domains", &RELAXDomainAnalysis::num_domains)
        .def_ro("log_l_h0_all_k1", &RELAXDomainAnalysis::log_l_h0_all_k1)
        .def_ro("log_l_h1_shared_k", &RELAXDomainAnalysis::log_l_h1_shared_k)
        .def_ro("shared_k", &RELAXDomainAnalysis::shared_k)
        .def_ro("log_l_h2_domain_k", &RELAXDomainAnalysis::log_l_h2_domain_k)
        .def_ro("shared_vs_null_lrt", &RELAXDomainAnalysis::shared_vs_null_lrt)
        .def_ro("shared_vs_null_p_value", &RELAXDomainAnalysis::shared_vs_null_p_value)
        .def_ro("heterogeneity_lrt", &RELAXDomainAnalysis::heterogeneity_lrt)
        .def_ro("heterogeneity_df", &RELAXDomainAnalysis::heterogeneity_df)
        .def_ro("heterogeneity_p_value", &RELAXDomainAnalysis::heterogeneity_p_value)
        .def_ro("domains_decoupled", &RELAXDomainAnalysis::domains_decoupled)
        .def_ro("domains", &RELAXDomainAnalysis::domains);

    nb::class_<RELAXSettings>(m, "RELAXSettings")
        .def(nb::init<>())
        .def_rw("p_value_threshold", &RELAXSettings::p_value_threshold)
        .def_rw("test_branch_regex", &RELAXSettings::test_branch_regex)
        .def_rw("test_branch_names", &RELAXSettings::test_branch_names)
        .def_rw("reference_branch_regex", &RELAXSettings::reference_branch_regex)
        .def_rw("reference_branch_names", &RELAXSettings::reference_branch_names)
        .def_rw("refine_branch_lengths", &RELAXSettings::refine_branch_lengths)
        .def_rw("max_joint_cycles", &RELAXSettings::max_joint_cycles)
        .def_rw("joint_tolerance", &RELAXSettings::joint_tolerance)
        .def_rw("min_taxon_coverage", &RELAXSettings::min_taxon_coverage)
        .def_rw("domains_spec", &RELAXSettings::domains_spec)
        .def_rw("domains_only", &RELAXSettings::domains_only)
        .def_rw("domain_omega_mode", &RELAXSettings::domain_omega_mode)
        .def_rw("verbose", &RELAXSettings::verbose);

    nb::class_<RELAXQualityAudit>(m, "RELAXQualityAudit")
        .def(nb::init<>())
        .def_ro("min_test_coverage", &RELAXQualityAudit::min_test_coverage)
        .def_ro("min_reference_coverage", &RELAXQualityAudit::min_reference_coverage)
        .def_ro("low_coverage_test_taxa", &RELAXQualityAudit::low_coverage_test_taxa)
        .def_ro("low_coverage_reference_taxa", &RELAXQualityAudit::low_coverage_reference_taxa)
        .def_ro("internal_stop_taxa", &RELAXQualityAudit::internal_stop_taxa)
        .def_ro("suspect_frameshift_test_taxa", &RELAXQualityAudit::suspect_frameshift_test_taxa)
        .def_ro("mirage_risk", &RELAXQualityAudit::mirage_risk)
        .def_ro("warnings", &RELAXQualityAudit::warnings);

    nb::class_<RELAXRateDistribution>(m, "RELAXRateDistribution")
        .def(nb::init<>())
        .def_ro("omegas", &RELAXRateDistribution::omegas)
        .def_ro("weights", &RELAXRateDistribution::weights);

    nb::class_<RELAXModelFit>(m, "RELAXModelFit")
        .def(nb::init<>())
        .def_ro("log_likelihood", &RELAXModelFit::log_likelihood)
        .def_ro("aicc", &RELAXModelFit::aicc)
        .def_ro("parameters", &RELAXModelFit::parameters)
        .def_ro("tree_scale", &RELAXModelFit::tree_scale)
        .def_ro("k", &RELAXModelFit::k)
        .def_ro("realized_cycles", &RELAXModelFit::realized_cycles)
        .def_ro("converged", &RELAXModelFit::converged)
        .def_ro("reference_distribution", &RELAXModelFit::reference_distribution)
        .def_ro("test_distribution", &RELAXModelFit::test_distribution)
        .def_ro("unclassified_distribution", &RELAXModelFit::unclassified_distribution)
        .def_ro("branch_lengths", &RELAXModelFit::branch_lengths)
        .def_ro("site_log_likelihoods", &RELAXModelFit::site_log_likelihoods);

    nb::class_<RELAXResult>(m, "RELAXResult")
        .def(nb::init<>())
        .def_ro("gtr_log_likelihood", &RELAXResult::gtr_log_likelihood)
        .def_ro("gtr_aicc", &RELAXResult::gtr_aicc)
        .def_ro("gtr_parameters", &RELAXResult::gtr_parameters)
        .def_ro("mg94_log_likelihood", &RELAXResult::mg94_log_likelihood)
        .def_ro("mg94_aicc", &RELAXResult::mg94_aicc)
        .def_ro("mg94_parameters", &RELAXResult::mg94_parameters)
        .def_ro("mg94_omega_R", &RELAXResult::mg94_omega_R)
        .def_ro("mg94_omega_T", &RELAXResult::mg94_omega_T)
        .def_ro("alternative_fit", &RELAXResult::alternative_fit)
        .def_ro("null_fit", &RELAXResult::null_fit)
        .def_ro("branch_switched_evidence_ratios", &RELAXResult::branch_switched_evidence_ratios)
        .def_ro("lrt", &RELAXResult::lrt)
        .def_ro("p_value", &RELAXResult::p_value)
        .def_ro("k", &RELAXResult::k)
        .def_ro("is_relaxed", &RELAXResult::is_relaxed)
        .def_ro("is_intensified", &RELAXResult::is_intensified)
        .def_ro("is_significant", &RELAXResult::is_significant)
        .def_ro("test_branches", &RELAXResult::test_branches)
        .def_ro("reference_branches", &RELAXResult::reference_branches)
        .def_ro("branch_class", &RELAXResult::branch_class)
        .def_ro("quality_audit", &RELAXResult::quality_audit)
        .def_ro("domain_analysis", &RELAXResult::domain_analysis)
        .def_ro("runtime_seconds", &RELAXResult::runtime_seconds)
        .def("to_json", [](const RELAXResult& res, const Tree& tree, const Alignment& aln, const std::string& fmt) {
            auto format = (fmt == "legacy") ? JSONFormat::Legacy : JSONFormat::ModernV3;
            return res.to_json(tree, aln, format).dump();
        }, "tree"_a, "alignment"_a, "format"_a = "modern")
        .def("to_legacy_json", [](const RELAXResult& res, const Tree& tree, const Alignment& aln) {
            return res.to_legacy_json(tree, aln).dump();
        }, "tree"_a, "alignment"_a)
        .def("to_modern_json", [](const RELAXResult& res, const Tree& tree, const Alignment& aln) {
            return res.to_modern_json(tree, aln).dump();
        }, "tree"_a, "alignment"_a);

    nb::class_<RELAXAnalyzer>(m, "RELAXAnalyzer")
        .def("__init__", [](RELAXAnalyzer* self, Tree tree, Alignment aln, const RELAXSettings& settings) {
            new (self) RELAXAnalyzer(std::move(tree), std::move(aln), settings);
        }, "tree"_a, "alignment"_a, "settings"_a = RELAXSettings{})
        .def_static("create", &RELAXAnalyzer::create, "tree"_a, "alignment"_a, "settings"_a = RELAXSettings{}, nb::call_guard<nb::gil_scoped_release>())
        .def("run", [](RELAXAnalyzer& relax, bool show_progress, bool force_progress) {
            return relax.run(nullptr, show_progress, force_progress);
        }, "show_progress"_a = false, "force_progress"_a = false, nb::call_guard<nb::gil_scoped_release>());

    // FUBAR
    nb::enum_<FUBARMethod>(m, "FUBARMethod")
        .value("VariationalBayes", FUBARMethod::VariationalBayes)
        .value("CollapsedGibbs", FUBARMethod::CollapsedGibbs)
        .value("MetropolisHastings", FUBARMethod::MetropolisHastings);

    nb::class_<FUBARSettings>(m, "FUBARSettings")
        .def(nb::init<>())
        .def_rw("grid_points", &FUBARSettings::grid_points)
        .def_rw("method", &FUBARSettings::method)
        .def_rw("concentration", &FUBARSettings::concentration)
        .def_rw("posterior_threshold", &FUBARSettings::posterior_threshold)
        .def_rw("non_zero", &FUBARSettings::non_zero)
        .def_rw("tree_scaling", &FUBARSettings::tree_scaling)
        .def_rw("mcmc_chains", &FUBARSettings::mcmc_chains)
        .def_rw("mcmc_chain_length", &FUBARSettings::mcmc_chain_length)
        .def_rw("mcmc_burn_in", &FUBARSettings::mcmc_burn_in)
        .def_rw("mcmc_samples", &FUBARSettings::mcmc_samples);

    nb::class_<FUBARSiteResult>(m, "FUBARSiteResult")
        .def_ro("site", &FUBARSiteResult::site)
        .def_ro("alpha", &FUBARSiteResult::alpha)
        .def_ro("beta", &FUBARSiteResult::beta)
        .def_ro("beta_minus_alpha", &FUBARSiteResult::beta_minus_alpha)
        .def_ro("prob_neg", &FUBARSiteResult::prob_neg)
        .def_ro("prob_pos", &FUBARSiteResult::prob_pos)
        .def_ro("bayes_factor", &FUBARSiteResult::bayes_factor)
        .def_ro("classification", &FUBARSiteResult::classification)
        .def_ro("posterior_weights", &FUBARSiteResult::posterior_weights);

    nb::class_<FUBARResult>(m, "FUBARResult")
        .def_ro("site_results", &FUBARResult::site_results)
        .def_ro("grid", &FUBARResult::grid)
        .def_ro("posterior_grid_weights", &FUBARResult::posterior_grid_weights)
        .def_ro("positive_sites", &FUBARResult::positive_sites)
        .def_ro("purifying_sites", &FUBARResult::purifying_sites)
        .def_ro("expected_false_positives", &FUBARResult::expected_false_positives)
        .def_ro("false_positives_ci_95", &FUBARResult::false_positives_ci_95)
        .def_ro("weight_non_positive", &FUBARResult::weight_non_positive)
        .def_ro("time_total_sec", &FUBARResult::time_total_sec);

    nb::class_<FUBARAnalyzer>(m, "FUBARAnalyzer")
        .def(nb::init<Tree, Alignment, MG94Parameters, FUBARSettings>(),
             "tree"_a, "alignment"_a, "params"_a = MG94Parameters{}, "settings"_a = FUBARSettings{})
        .def_static("create_and_fit", [](Tree tree, Alignment aln, const FUBARSettings& settings) {
            return FUBARAnalyzer::create_and_fit(std::move(tree), std::move(aln), settings, nullptr);
        }, "tree"_a, "alignment"_a, "settings"_a = FUBARSettings{}, nb::call_guard<nb::gil_scoped_release>())
        .def("run", [](FUBARAnalyzer& fubar, bool verbose) {
            return fubar.run(nullptr, verbose);
        }, "verbose"_a = false, nb::call_guard<nb::gil_scoped_release>())
        .def("to_modern_json", &FUBARAnalyzer::to_modern_json, "result"_a, "cli_cmd"_a = "hyphy3 fubar", "input_filepath"_a = "")
        .def("to_legacy_json", &FUBARAnalyzer::to_legacy_json, "result"_a, "input_filepath"_a = "");
    // PRIME
    nb::class_<AminoAcidProperty>(m, "AminoAcidProperty")
        .def_ro("name", &AminoAcidProperty::name)
        .def_ro("description", &AminoAcidProperty::description)
        .def_ro("mean", &AminoAcidProperty::mean)
        .def_ro("std_dev", &AminoAcidProperty::std_dev);

    nb::class_<PropertySiteInference>(m, "PropertySiteInference")
        .def_ro("property_name", &PropertySiteInference::property_name)
        .def_ro("lambda_", &PropertySiteInference::lambda)
        .def_ro("lrt", &PropertySiteInference::lrt)
        .def_ro("p_value", &PropertySiteInference::p_value)
        .def_ro("adjusted_p_value", &PropertySiteInference::adjusted_p_value)
        .def_ro("log_l_null", &PropertySiteInference::log_l_null)
        .def_ro("classification", &PropertySiteInference::classification);

    nb::class_<PRIMESettings>(m, "PRIMESettings")
        .def(nb::init<>())
        .def_rw("p_value_threshold", &PRIMESettings::p_value_threshold)
        .def_rw("stage2_p_value", &PRIMESettings::stage2_p_value)
        .def_rw("property_set", &PRIMESettings::property_set)
        .def_rw("custom_property_file", &PRIMESettings::custom_property_file)
        .def_rw("shrinkage_lambda", &PRIMESettings::shrinkage_lambda)
        .def_rw("shrinkage_prior", &PRIMESettings::shrinkage_prior)
        .def_rw("max_bound", &PRIMESettings::max_bound)
        .def_rw("full_model", &PRIMESettings::full_model)
        .def_rw("fit_global", &PRIMESettings::fit_global)
        .def_rw("impute_states", &PRIMESettings::impute_states)
        .def_rw("test_branches", &PRIMESettings::test_branches)
        .def_rw("test_branch_regex", &PRIMESettings::test_branch_regex)
        .def_rw("test_branch_names", &PRIMESettings::test_branch_names);

    nb::class_<PRIMESiteResult>(m, "PRIMESiteResult")
        .def_ro("site_index", &PRIMESiteResult::site_index)
        .def_ro("alpha", &PRIMESiteResult::alpha)
        .def_ro("beta", &PRIMESiteResult::beta)
        .def_ro("beta_nuisance", &PRIMESiteResult::beta_nuisance)
        .def_ro("fel_alpha", &PRIMESiteResult::fel_alpha)
        .def_ro("fel_beta", &PRIMESiteResult::fel_beta)
        .def_ro("log_l_alt", &PRIMESiteResult::log_l_alt)
        .def_ro("log_l_fel", &PRIMESiteResult::log_l_fel)
        .def_ro("omnibus_lrt", &PRIMESiteResult::omnibus_lrt)
        .def_ro("omnibus_p_value", &PRIMESiteResult::omnibus_p_value)
        .def_ro("omnibus_q_value", &PRIMESiteResult::omnibus_q_value)
        .def_ro("total_branch_length", &PRIMESiteResult::total_branch_length)
        .def_ro("properties", &PRIMESiteResult::properties)
        .def_ro("nonsyn_subs", &PRIMESiteResult::nonsyn_subs)
        .def_ro("unique_aa", &PRIMESiteResult::unique_aa)
        .def_ro("redundancy_ratio", &PRIMESiteResult::redundancy_ratio)
        .def("is_significant", &PRIMESiteResult::is_significant, "threshold"_a = 0.10);

    nb::class_<PRIMEGlobalResult>(m, "PRIMEGlobalResult")
        .def_ro("log_likelihood", &PRIMEGlobalResult::log_likelihood)
        .def_ro("aicc", &PRIMEGlobalResult::aicc)
        .def_ro("alpha", &PRIMEGlobalResult::alpha)
        .def_ro("beta", &PRIMEGlobalResult::beta)
        .def_ro("lambdas", &PRIMEGlobalResult::lambdas)
        .def_ro("property_names", &PRIMEGlobalResult::property_names)
        .def_ro("baseline_tree_length", &PRIMEGlobalResult::baseline_tree_length);

    nb::class_<PRIMEResult>(m, "PRIMEResult")
        .def_ro("settings", &PRIMEResult::settings)
        .def_ro("properties", &PRIMEResult::properties)
        .def_ro("global_fit", &PRIMEResult::global_fit)
        .def_ro("site_results", &PRIMEResult::site_results)
        .def_ro("total_sites", &PRIMEResult::total_sites)
        .def_ro("invariant_sites", &PRIMEResult::invariant_sites)
        .def_ro("significant_sites", &PRIMEResult::significant_sites)
        .def_ro("conserved_counts", &PRIMEResult::conserved_counts)
        .def_ro("changing_counts", &PRIMEResult::changing_counts)
        .def_ro("runtime_seconds", &PRIMEResult::runtime_seconds)
        .def("to_modern_json", [](const PRIMEResult& res, const Tree& tree, const Alignment& aln, const std::string& cli_cmd, const std::string& input_filepath) {
            return res.to_modern_json(tree, aln, cli_cmd, input_filepath).dump();
        }, "tree"_a, "alignment"_a, "cli_cmd"_a = "hyphy3 prime", "input_filepath"_a = "")
        .def("to_legacy_json", [](const PRIMEResult& res, const Tree& tree, const Alignment& aln, const std::string& input_filepath) {
            return res.to_legacy_json(tree, aln, input_filepath).dump();
        }, "tree"_a, "alignment"_a, "input_filepath"_a = "");

    nb::class_<PRIMEAnalyzer>(m, "PRIMEAnalyzer")
        .def(nb::init<Tree, Alignment, MG94Parameters, PRIMESettings>(),
             "tree"_a, "alignment"_a, "params"_a = MG94Parameters{}, "settings"_a = PRIMESettings{})
        .def_static("create_and_fit", [](Tree tree, Alignment aln, const PRIMESettings& settings) {
            return PRIMEAnalyzer::create_and_fit(std::move(tree), std::move(aln), settings);
        }, "tree"_a, "alignment"_a, "settings"_a = PRIMESettings{}, nb::call_guard<nb::gil_scoped_release>())
        .def("run", [](
            PRIMEAnalyzer& prime,
            bool show_progress,
            bool force_progress,
            std::function<void(size_t, const PRIMESiteResult&)> site_cb,
            std::function<void(size_t, size_t, size_t, const PRIMESiteResult&)> live_site_cb
        ) {
            std::function<void(size_t, const PRIMESiteResult&)> wrapped_site_cb;
            if (site_cb) {
                wrapped_site_cb = [&site_cb](size_t idx, const PRIMESiteResult& res) {
                    nb::gil_scoped_acquire gil;
                    site_cb(idx, res);
                };
            }
            std::function<void(size_t, size_t, size_t, const PRIMESiteResult&)> wrapped_live_cb;
            if (live_site_cb) {
                wrapped_live_cb = [&live_site_cb](size_t done, size_t total, size_t sig, const PRIMESiteResult& res) {
                    nb::gil_scoped_acquire gil;
                    live_site_cb(done, total, sig, res);
                };
            }
            nb::gil_scoped_release release;
            return prime.run(nullptr, show_progress, force_progress, wrapped_site_cb, wrapped_live_cb);
        }, "show_progress"_a = false, "force_progress"_a = false,
           "site_callback"_a = nb::none(), "live_site_callback"_a = nb::none());

    // Mutational Fitness & Evolutionary Trajectory Forecasting (FORECAST)
    nb::class_<ForecastSettings>(m, "ForecastSettings")
        .def(nb::init<>())
        .def_rw("branches", &ForecastSettings::branches)
        .def_rw("branch_regex", &ForecastSettings::branch_regex)
        .def_rw("branch_names", &ForecastSettings::branch_names)
        .def_rw("property_set", &ForecastSettings::property_set)
        .def_rw("custom_property_file", &ForecastSettings::custom_property_file)
        .def_rw("shrinkage_lambda", &ForecastSettings::shrinkage_lambda)
        .def_rw("shrinkage_prior", &ForecastSettings::shrinkage_prior)
        .def_rw("max_bound", &ForecastSettings::max_bound)
        .def_rw("syn_model", &ForecastSettings::syn_model)
        .def_rw("syn_shrinkage", &ForecastSettings::syn_shrinkage)
        .def_rw("ancestral_weighting", &ForecastSettings::ancestral_weighting)
        .def_rw("ancestral_exponent", &ForecastSettings::ancestral_exponent)
        .def_rw("ancestral_pseudocount", &ForecastSettings::ancestral_pseudocount)
        .def_rw("omega_prior_weight", &ForecastSettings::omega_prior_weight)
        .def_rw("rate_prior_weight", &ForecastSettings::rate_prior_weight)
        .def_rw("horizon", &ForecastSettings::horizon)
        .def_rw("compress_identical_tips", &ForecastSettings::compress_identical_tips)
        .def_rw("mode", &ForecastSettings::mode)
        .def_rw("reference_taxon", &ForecastSettings::reference_taxon)
        .def_rw("p_value_threshold", &ForecastSettings::p_value_threshold)
        .def_rw("landscape_priors", &ForecastSettings::landscape_priors)
        .def_rw("landscape_field", &ForecastSettings::landscape_field);

    nb::class_<ForecastSiteResult>(m, "ForecastSiteResult")
        .def_ro("site_index", &ForecastSiteResult::site_index)
        .def_ro("focal_codon_index", &ForecastSiteResult::focal_codon_index)
        .def_ro("focal_codon", &ForecastSiteResult::focal_codon)
        .def_prop_ro("focal_aa", [](const ForecastSiteResult& s) { return std::string(1, s.focal_aa); })
        .def_ro("root_codon_index", &ForecastSiteResult::root_codon_index)
        .def_ro("root_codon", &ForecastSiteResult::root_codon)
        .def_prop_ro("root_aa", [](const ForecastSiteResult& s) { return std::string(1, s.root_aa); })
        .def_ro("alpha", &ForecastSiteResult::alpha)
        .def_ro("beta", &ForecastSiteResult::beta)
        .def_ro("beta_background", &ForecastSiteResult::beta_background)
        .def_ro("effective_omega", &ForecastSiteResult::effective_omega)
        .def_ro("omnibus_lrt", &ForecastSiteResult::omnibus_lrt)
        .def_ro("omnibus_p_value", &ForecastSiteResult::omnibus_p_value)
        .def_ro("omnibus_q_value", &ForecastSiteResult::omnibus_q_value)
        .def_ro("expected_substitutions_horizon", &ForecastSiteResult::expected_substitutions_horizon)
        .def_ro("stationary_aa_entropy", &ForecastSiteResult::stationary_aa_entropy)
        .def_ro("effective_aa_count", &ForecastSiteResult::effective_aa_count)
        .def_ro("lambdas", &ForecastSiteResult::lambdas);

    nb::class_<ForecastResult>(m, "ForecastResult")
        .def_ro("settings", &ForecastResult::settings)
        .def_ro("effective_branches", &ForecastResult::effective_branches)
        .def_ro("effective_syn_model", &ForecastResult::effective_syn_model)
        .def_ro("effective_ancestral_weighting", &ForecastResult::effective_ancestral_weighting)
        .def_ro("effective_mode", &ForecastResult::effective_mode)
        .def_ro("original_taxa_count", &ForecastResult::original_taxa_count)
        .def_ro("compressed_taxa_count", &ForecastResult::compressed_taxa_count)
        .def_ro("resolved_reference_taxon", &ForecastResult::resolved_reference_taxon)
        .def_ro("aa_alphabet", &ForecastResult::aa_alphabet)
        .def_ro("sense_codons", &ForecastResult::sense_codons)
        .def_ro("sense_codon_aa", &ForecastResult::sense_codon_aa)
        .def_ro("property_names", &ForecastResult::property_names)
        .def_ro("total_sites", &ForecastResult::total_sites)
        .def_ro("num_sense_codons", &ForecastResult::num_sense_codons)
        .def_ro("num_properties", &ForecastResult::num_properties)
        .def_ro("gtr_log_l", &ForecastResult::gtr_log_l)
        .def_ro("prime_global_log_l", &ForecastResult::prime_global_log_l)
        .def_ro("prime_global_aicc", &ForecastResult::prime_global_aicc)
        .def_ro("global_omega", &ForecastResult::global_omega)
        .def_ro("global_lambdas", &ForecastResult::global_lambdas)
        .def_ro("mss_baseline_log_l", &ForecastResult::mss_baseline_log_l)
        .def_ro("mss_log_l", &ForecastResult::mss_log_l)
        .def_ro("mss_omnibus_lrt", &ForecastResult::mss_omnibus_lrt)
        .def_ro("mss_omnibus_p_value", &ForecastResult::mss_omnibus_p_value)
        .def_ro("mss_num_classes", &ForecastResult::mss_num_classes)
        .def_ro("mss_class_names", &ForecastResult::mss_class_names)
        .def_ro("mss_class_rates", &ForecastResult::mss_class_rates)
        .def_ro("syn_pair_matrix", &ForecastResult::syn_pair_matrix)
        .def_ro("baseline_scale_factor", &ForecastResult::baseline_scale_factor)
        .def_ro("horizon_tau", &ForecastResult::horizon_tau)
        .def_ro("aa_dms_matrix", &ForecastResult::aa_dms_matrix)
        .def_ro("aa_stationary_matrix", &ForecastResult::aa_stationary_matrix)
        .def_ro("ancestral_aa_matrix", &ForecastResult::ancestral_aa_matrix)
        .def_ro("site_lambda_matrix", &ForecastResult::site_lambda_matrix)
        .def_ro("codon_rate_matrix", &ForecastResult::codon_rate_matrix)
        .def_ro("codon_log_prob_matrix", &ForecastResult::codon_log_prob_matrix)
        .def_ro("site_results", &ForecastResult::site_results)
        .def_ro("runtime_seconds", &ForecastResult::runtime_seconds)
        .def("aa_horizon_prob_matrix", &ForecastResult::aa_horizon_prob_matrix)
        .def("write_dms_tsv", &ForecastResult::write_dms_tsv, "filepath"_a)
        .def("write_codon_tsv", &ForecastResult::write_codon_tsv, "filepath"_a)
        .def("to_modern_json", [](const ForecastResult& res, const Tree& tree, const Alignment& aln, const std::string& input_filepath) {
            return res.to_modern_json(tree, aln, Provenance{}, input_filepath).dump();
        }, "tree"_a, "alignment"_a, "input_filepath"_a = "");

    nb::class_<ForecastAnalyzer>(m, "ForecastAnalyzer")
        .def(nb::init<Tree, Alignment, ForecastSettings>(),
             "tree"_a, "alignment"_a, "settings"_a = ForecastSettings{})
        .def_static("create", &ForecastAnalyzer::create,
             "tree"_a, "alignment"_a, "settings"_a = ForecastSettings{}, nb::call_guard<nb::gil_scoped_release>())
        .def("run", &ForecastAnalyzer::run, "show_progress"_a = false, "force_progress"_a = false, nb::call_guard<nb::gil_scoped_release>())
        .def_ro("tree", &ForecastAnalyzer::tree)
        .def_ro("aln", &ForecastAnalyzer::aln)
        .def_ro("settings", &ForecastAnalyzer::settings);

    // Differentiable Engine: Inside-Outside Likelihood and Analytical Adjoint Gradients!
    m.def("compute_branch_length_gradients", [](
        const Tree& tree,
        const Alignment& aln,
        const MG94Parameters& params,
        const std::vector<Scalar>& branch_lengths
    ) -> std::pair<Scalar, std::vector<Scalar>> {
        return LikelihoodEngine::compute_branch_length_gradients(tree, aln, params, branch_lengths);
    }, "tree"_a, "aln"_a, "params"_a, "branch_lengths"_a = std::vector<Scalar>{}, nb::call_guard<nb::gil_scoped_release>(), "Compute log-likelihood and exact analytical branch gradients d ln L / d t_b via Inside-Outside");

    // Neighbor Joining
    m.def("compute_tn93_distances", &NeighborJoining::compute_tn93_distances, "aln"_a, nb::call_guard<nb::gil_scoped_release>());
    m.def("infer_nj_tree", &NeighborJoining::infer, "aln"_a, nb::call_guard<nb::gil_scoped_release>());

    // GARD Settings, Partitions, Models, Results & Analyzer
    nb::class_<GARDSettings>(m, "GARDSettings")
        .def(nb::init<>())
        .def_rw("input_file", &GARDSettings::input_file)
        .def_rw("output_file", &GARDSettings::output_file)
        .def_rw("run_mode", &GARDSettings::run_mode)
        .def_rw("max_breakpoints", &GARDSettings::max_breakpoints)
        .def_rw("population_size", &GARDSettings::population_size)
        .def_rw("mutation_rate", &GARDSettings::mutation_rate)
        .def_rw("rate_small_shifts", &GARDSettings::rate_small_shifts)
        .def_rw("caic_diversity_threshold", &GARDSettings::caic_diversity_threshold)
        .def_rw("max_stagnant_generations", &GARDSettings::max_stagnant_generations)
        .def_rw("caic_improvement_threshold", &GARDSettings::caic_improvement_threshold)
        .def_rw("quiet", &GARDSettings::quiet)
        .def_rw("dynamic_chart", &GARDSettings::dynamic_chart)
        .def_rw("force_tty", &GARDSettings::force_tty)
        .def_rw("legacy_json", &GARDSettings::legacy_json);

    nb::class_<GARDPartition>(m, "GARDPartition")
        .def_ro("start_site", &GARDPartition::start_site)
        .def_ro("end_site", &GARDPartition::end_site)
        .def_ro("tree", &GARDPartition::tree)
        .def_ro("log_likelihood", &GARDPartition::log_likelihood);

    nb::class_<GARDModel>(m, "GARDModel")
        .def_ro("breakpoints", &GARDModel::breakpoints)
        .def_ro("log_likelihood", &GARDModel::log_likelihood)
        .def_ro("aicc", &GARDModel::aicc)
        .def_ro("partitions", &GARDModel::partitions);

    nb::class_<GARDResult>(m, "GARDResult")
        .def_ro("baseline_aicc", &GARDResult::baseline_aicc)
        .def_ro("baseline_log_l", &GARDResult::baseline_log_l)
        .def_ro("baseline_tree", &GARDResult::baseline_tree)
        .def_ro("num_sites", &GARDResult::num_sites)
        .def_ro("num_taxa", &GARDResult::num_taxa)
        .def_ro("potential_breakpoints", &GARDResult::potential_breakpoints)
        .def_ro("min_partition_size", &GARDResult::min_partition_size)
        .def_ro("variable_sites", &GARDResult::variable_sites)
        .def_ro("best_model", &GARDResult::best_model)
        .def_ro("single_tree_aicc", &GARDResult::single_tree_aicc)
        .def_ro("topological_incongruence", &GARDResult::topological_incongruence)
        .def_ro("site_breakpoint_support", &GARDResult::site_breakpoint_support)
        .def_ro("improvements", &GARDResult::improvements)
        .def_ro("total_models_evaluated", &GARDResult::total_models_evaluated)
        .def_ro("time_elapsed", &GARDResult::time_elapsed)
        .def("to_modern_json", [](const GARDResult& res) { return res.to_json().dump(); })
        .def("to_legacy_json", [](const GARDResult& res) { return res.to_legacy_json().dump(); });

    nb::class_<GARDAnalyzer>(m, "GARDAnalyzer")
        .def(nb::init<const Alignment&, GARDSettings>(), "alignment"_a, "settings"_a = GARDSettings{})
        .def("run", &GARDAnalyzer::run, nb::call_guard<nb::gil_scoped_release>());

    // SLAC Settings, Results & Analyzer
    nb::class_<SLACSettings>(m, "SLACSettings")
        .def(nb::init<>())
        .def_rw("p_value_threshold", &SLACSettings::p_value_threshold)
        .def_rw("samples", &SLACSettings::samples)
        .def_rw("test_branches", &SLACSettings::test_branches)
        .def_rw("test_branch_regex", &SLACSettings::test_branch_regex)
        .def_rw("test_branch_names", &SLACSettings::test_branch_names)
        .def_rw("full_model", &SLACSettings::full_model)
        .def_rw("quiet", &SLACSettings::quiet)
        .def_rw("all_sites", &SLACSettings::all_sites)
        .def_rw("random_seed", &SLACSettings::random_seed);

    nb::class_<SLACSiteResult>(m, "SLACSiteResult")
        .def_ro("site_index", &SLACSiteResult::site_index)
        .def_ro("ES", &SLACSiteResult::ES)
        .def_ro("EN", &SLACSiteResult::EN)
        .def_ro("S", &SLACSiteResult::S)
        .def_ro("N", &SLACSiteResult::N)
        .def_ro("P_S", &SLACSiteResult::P_S)
        .def_ro("dS", &SLACSiteResult::dS)
        .def_ro("dN", &SLACSiteResult::dN)
        .def_ro("dN_minus_dS", &SLACSiteResult::dN_minus_dS)
        .def_ro("p_positive", &SLACSiteResult::p_positive)
        .def_ro("p_negative", &SLACSiteResult::p_negative)
        .def_ro("total_branch_length", &SLACSiteResult::total_branch_length)
        .def_ro("has_dS", &SLACSiteResult::has_dS)
        .def_ro("has_dN", &SLACSiteResult::has_dN)
        .def_ro("has_dN_minus_dS", &SLACSiteResult::has_dN_minus_dS)
        .def_ro("quantiles_2_5", &SLACSiteResult::quantiles_2_5)
        .def_ro("quantiles_median", &SLACSiteResult::quantiles_median)
        .def_ro("quantiles_97_5", &SLACSiteResult::quantiles_97_5);

    nb::class_<SLACBranchResult>(m, "SLACBranchResult")
        .def_ro("branch_name", &SLACBranchResult::branch_name)
        .def_ro("branch_length", &SLACBranchResult::branch_length)
        .def_ro("ES", &SLACBranchResult::ES)
        .def_ro("EN", &SLACBranchResult::EN)
        .def_ro("S", &SLACBranchResult::S)
        .def_ro("N", &SLACBranchResult::N)
        .def_ro("P_S", &SLACBranchResult::P_S)
        .def_ro("dS", &SLACBranchResult::dS)
        .def_ro("dN", &SLACBranchResult::dN)
        .def_ro("dN_minus_dS", &SLACBranchResult::dN_minus_dS)
        .def_ro("p_positive", &SLACBranchResult::p_positive)
        .def_ro("p_negative", &SLACBranchResult::p_negative)
        .def_ro("has_dS", &SLACBranchResult::has_dS)
        .def_ro("has_dN", &SLACBranchResult::has_dN)
        .def_ro("has_dN_minus_dS", &SLACBranchResult::has_dN_minus_dS);

    nb::class_<SLACResult>(m, "SLACResult")
        .def_ro("settings", &SLACResult::settings)
        .def_ro("baseline_log_l", &SLACResult::baseline_log_l)
        .def_ro("baseline_aicc", &SLACResult::baseline_aicc)
        .def_ro("gtr_log_l", &SLACResult::gtr_log_l)
        .def_ro("gtr_aicc", &SLACResult::gtr_aicc)
        .def_ro("global_omega", &SLACResult::global_omega)
        .def_ro("total_tree_length", &SLACResult::total_tree_length)
        .def_ro("total_tested_tree_length", &SLACResult::total_tested_tree_length)
        .def_ro("num_tested_branches", &SLACResult::num_tested_branches)
        .def_ro("num_background_branches", &SLACResult::num_background_branches)
        .def_ro("tested_branch_names", &SLACResult::tested_branch_names)
        .def_ro("background_branch_names", &SLACResult::background_branch_names)
        .def_ro("resolved_sites", &SLACResult::resolved_sites)
        .def_ro("averaged_sites", &SLACResult::averaged_sites)
        .def_ro("resolved_branches", &SLACResult::resolved_branches)
        .def_ro("averaged_branches", &SLACResult::averaged_branches)
        .def_ro("total_sites", &SLACResult::total_sites)
        .def_ro("diversifying_sites", &SLACResult::diversifying_sites)
        .def_ro("purifying_sites", &SLACResult::purifying_sites)
        .def_ro("neutral_sites", &SLACResult::neutral_sites)
        .def_ro("runtime_seconds", &SLACResult::runtime_seconds)
        .def("to_modern_json", [](const SLACResult& res, const std::string& input_filepath, const std::string& tree_string) {
            return res.to_modern_json(input_filepath, tree_string).dump();
        }, "input_filepath"_a = "", "tree_string"_a = "")
        .def("to_legacy_json", [](const SLACResult& res, const std::string& input_filepath, const std::string& tree_string) {
            return res.to_legacy_json(input_filepath, tree_string).dump();
        }, "input_filepath"_a = "", "tree_string"_a = "");

    nb::class_<SLACAnalyzer>(m, "SLACAnalyzer")
        .def(nb::init<Tree, Alignment, MG94Parameters, SLACSettings>(),
             "tree"_a, "alignment"_a, "params"_a = MG94Parameters{}, "settings"_a = SLACSettings{})
        .def_static("create_and_fit", [](Tree tree, Alignment aln, const SLACSettings& settings) {
            return SLACAnalyzer::create_and_fit(std::move(tree), std::move(aln), settings);
        }, "tree"_a, "alignment"_a, "settings"_a = SLACSettings{}, nb::call_guard<nb::gil_scoped_release>())
        .def("run", [](SLACAnalyzer& slac, bool show_progress, bool force_progress) {
            return slac.run(nullptr, show_progress, force_progress);
        }, "show_progress"_a = false, "force_progress"_a = false, nb::call_guard<nb::gil_scoped_release>());

    // Directional FEL Results & Analyzer
    nb::class_<DirectionalFELSettings>(m, "DirectionalFELSettings")
        .def(nb::init<>())
        .def_rw("p_value_threshold", &DirectionalFELSettings::p_value_threshold)
        .def_rw("heterogeneity_threshold", &DirectionalFELSettings::heterogeneity_threshold)
        .def_rw("root_strategy", &DirectionalFELSettings::root_strategy)
        .def_rw("num_regimes", &DirectionalFELSettings::num_regimes)
        .def_rw("full_model", &DirectionalFELSettings::full_model);

    nb::class_<TaxonComposition>(m, "TaxonComposition")
        .def_ro("name", &TaxonComposition::name)
        .def_ro("total_codons", &TaxonComposition::total_codons)
        .def_ro("gc_overall", &TaxonComposition::gc_overall)
        .def_ro("gc_cp3", &TaxonComposition::gc_cp3);

    nb::class_<CompositionTestResult>(m, "CompositionTestResult")
        .def_ro("chi2_overall", &CompositionTestResult::chi2_overall)
        .def_ro("df_overall", &CompositionTestResult::df_overall)
        .def_ro("p_value_overall", &CompositionTestResult::p_value_overall)
        .def_ro("chi2_cp3", &CompositionTestResult::chi2_cp3)
        .def_ro("df_cp3", &CompositionTestResult::df_cp3)
        .def_ro("p_value_cp3", &CompositionTestResult::p_value_cp3)
        .def_ro("is_heterogeneous", &CompositionTestResult::is_heterogeneous)
        .def_ro("taxa", &CompositionTestResult::taxa);

    nb::class_<RootCandidate>(m, "RootCandidate")
        .def_ro("rank", &RootCandidate::rank)
        .def_ro("branch_name", &RootCandidate::branch_name)
        .def_ro("is_terminal", &RootCandidate::is_terminal)
        .def_ro("log_l", &RootCandidate::log_l)
        .def_ro("delta_log_l", &RootCandidate::delta_log_l)
        .def_ro("weight", &RootCandidate::weight);

    nb::class_<AutoRootResult>(m, "AutoRootResult")
        .def_ro("chosen_branch_name", &AutoRootResult::chosen_branch_name)
        .def_ro("chosen_log_l", &AutoRootResult::chosen_log_l)
        .def_ro("chosen_weight", &AutoRootResult::chosen_weight)
        .def_ro("candidates", &AutoRootResult::candidates);

    nb::class_<DirectionalRegime>(m, "DirectionalRegime")
        .def_ro("id", &DirectionalRegime::id)
        .def_ro("name", &DirectionalRegime::name)
        .def_ro("psi", &DirectionalRegime::psi)
        .def_ro("mean_gc", &DirectionalRegime::mean_gc)
        .def_ro("branch_count", &DirectionalRegime::branch_count);

    nb::class_<DirectionalSiteResult>(m, "DirectionalSiteResult")
        .def_ro("site_index", &DirectionalSiteResult::site_index)
        .def_ro("alpha", &DirectionalSiteResult::alpha)
        .def_ro("beta", &DirectionalSiteResult::beta)
        .def_ro("alpha_null", &DirectionalSiteResult::alpha_null)
        .def_ro("lrt", &DirectionalSiteResult::lrt)
        .def_ro("p_value", &DirectionalSiteResult::p_value)
        .def_ro("total_branch_length", &DirectionalSiteResult::total_branch_length);

    nb::class_<DirectionalFELAnalyzer>(m, "DirectionalFELAnalyzer")
        .def(nb::init<Tree, Alignment, MG94Parameters, DirectionalFELSettings>(),
             "tree"_a, "alignment"_a, "params"_a = MG94Parameters{}, "settings"_a = DirectionalFELSettings{})
        .def_static("run_composition_test", &DirectionalFELAnalyzer::run_composition_test, "alignment"_a, "threshold"_a = 0.05, nb::call_guard<nb::gil_scoped_release>())
        .def_static("create_and_fit", [](Tree tree, Alignment aln, const DirectionalFELSettings& settings) {
            return DirectionalFELAnalyzer::create_and_fit(std::move(tree), std::move(aln), settings);
        }, "tree"_a, "alignment"_a, "settings"_a = DirectionalFELSettings{}, nb::call_guard<nb::gil_scoped_release>())
        .def("run", &DirectionalFELAnalyzer::run, "show_progress"_a = false, "force_progress"_a = false, nb::call_guard<nb::gil_scoped_release>())
        .def("to_modern_json", [](const DirectionalFELAnalyzer& dfel, const std::string& input_filepath, const std::string& tree_string) {
            return dfel.to_modern_json(input_filepath, tree_string).dump();
        }, "input_filepath"_a = "", "tree_string"_a = "")
        .def("to_legacy_json", [](const DirectionalFELAnalyzer& dfel, const std::string& input_filepath, const std::string& tree_string) {
            return dfel.to_legacy_json(input_filepath, tree_string).dump();
        }, "input_filepath"_a = "", "tree_string"_a = "")
        .def_ro("comp_test", &DirectionalFELAnalyzer::comp_test)
        .def_ro("root_result", &DirectionalFELAnalyzer::root_result)
        .def_ro("regimes", &DirectionalFELAnalyzer::regimes)
        .def_ro("branch_regime_ids", &DirectionalFELAnalyzer::branch_regime_ids)
        .def_ro("branch_regime_weights", &DirectionalFELAnalyzer::branch_regime_weights)
        .def_ro("site_results", &DirectionalFELAnalyzer::site_results);

    // Ohmic Phylogenetic Networks & Wheatstone Pruning
    nb::enum_<OhmicScaleMode>(m, "OhmicScaleMode")
        .value("Auto", OhmicScaleMode::Auto)
        .value("ExactDense", OhmicScaleMode::ExactDense)
        .value("ScalableWoodbury", OhmicScaleMode::ScalableWoodbury);

    nb::class_<OhmicSettings>(m, "OhmicSettings")
        .def(nb::init<>())
        .def_rw("scale_mode", &OhmicSettings::scale_mode)
        .def_rw("dense_switch_threshold", &OhmicSettings::dense_switch_threshold)
        .def_rw("rank_ratio_threshold", &OhmicSettings::rank_ratio_threshold)
        .def_rw("woodbury_rank", &OhmicSettings::woodbury_rank)
        .def_rw("min_shunt_stress", &OhmicSettings::min_shunt_stress)
        .def_rw("max_bridges", &OhmicSettings::max_bridges)
        .def_rw("collapse_ohmic_polytomies", &OhmicSettings::collapse_ohmic_polytomies)
        .def_rw("include_tertiary", &OhmicSettings::include_tertiary)
        .def_rw("use_hamming_distance", &OhmicSettings::use_hamming_distance)
        .def_rw("fixed_sigma", &OhmicSettings::fixed_sigma)
        .def_rw("epsilon_0", &OhmicSettings::epsilon_0);

    nb::class_<WheatstoneBridge>(m, "WheatstoneBridge")
        .def(nb::init<>())
        .def_rw("hub_node_id", &WheatstoneBridge::hub_node_id)
        .def_rw("bridge_node_id", &WheatstoneBridge::bridge_node_id)
        .def_rw("children", &WheatstoneBridge::children)
        .def_rw("weights", &WheatstoneBridge::weights)
        .def_rw("branch_lengths", &WheatstoneBridge::branch_lengths)
        .def_rw("ohmic_support", &WheatstoneBridge::ohmic_support)
        .def_rw("shunt_stress", &WheatstoneBridge::shunt_stress);

    nb::class_<OhmicNetwork>(m, "OhmicNetwork")
        .def(nb::init<>())
        .def_ro("backbone_tree", &OhmicNetwork::backbone_tree)
        .def_ro("collapsed_tree", &OhmicNetwork::collapsed_tree)
        .def_rw("bridges", &OhmicNetwork::bridges)
        .def_ro("node_to_bridge_idx", &OhmicNetwork::node_to_bridge_idx)
        .def_ro("active_mode", &OhmicNetwork::active_mode)
        .def_ro("num_super_nodes", &OhmicNetwork::num_super_nodes)
        .def_ro("num_collapsed_polytomies", &OhmicNetwork::num_collapsed_polytomies)
        .def_ro("D_tn93", &OhmicNetwork::D_tn93)
        .def_ro("Omega", &OhmicNetwork::Omega)
        .def_ro("P_edge", &OhmicNetwork::P_edge)
        .def_ro("foster_sum", &OhmicNetwork::foster_sum)
        .def_ro("inv_aug_degrees", &OhmicNetwork::inv_aug_degrees)
        .def_ro("Z_resistance_coords", &OhmicNetwork::Z_resistance_coords)
        .def("effective_resistance", &OhmicNetwork::effective_resistance, "i"_a, "j"_a)
        .def_static("infer", [](const Alignment& aln, const OhmicSettings& settings) {
            return OhmicNetwork::infer(aln, settings, nullptr);
        }, "alignment"_a, "settings"_a = OhmicSettings{}, nb::call_guard<nb::gil_scoped_release>());

    nb::class_<OhmicAnalysisSettings>(m, "OhmicAnalysisSettings")
        .def(nb::init<>())
        .def_rw("network_settings", &OhmicAnalysisSettings::network_settings)
        .def_rw("use_codon_model", &OhmicAnalysisSettings::use_codon_model)
        .def_rw("optimize_bridge_weights", &OhmicAnalysisSettings::optimize_bridge_weights)
        .def_rw("optimize_branch_lengths", &OhmicAnalysisSettings::optimize_branch_lengths)
        .def_rw("quiet", &OhmicAnalysisSettings::quiet)
        .def_rw("input_file", &OhmicAnalysisSettings::input_file)
        .def_rw("output_file", &OhmicAnalysisSettings::output_file);

    nb::class_<OhmicBridgeSummary>(m, "OhmicBridgeSummary")
        .def_ro("bridge_index", &OhmicBridgeSummary::bridge_index)
        .def_ro("hub_name", &OhmicBridgeSummary::hub_name)
        .def_ro("bridge_name", &OhmicBridgeSummary::bridge_name)
        .def_ro("child_names", &OhmicBridgeSummary::child_names)
        .def_ro("initial_weights", &OhmicBridgeSummary::initial_weights)
        .def_ro("fitted_weights", &OhmicBridgeSummary::fitted_weights)
        .def_ro("fitted_branch_lengths", &OhmicBridgeSummary::fitted_branch_lengths)
        .def_ro("ohmic_support", &OhmicBridgeSummary::ohmic_support)
        .def_ro("shunt_stress", &OhmicBridgeSummary::shunt_stress);

    nb::class_<OhmicResult>(m, "OhmicResult")
        .def_ro("network", &OhmicResult::network)
        .def_ro("num_taxa", &OhmicResult::num_taxa)
        .def_ro("num_sites", &OhmicResult::num_sites)
        .def_ro("num_patterns", &OhmicResult::num_patterns)
        .def_ro("num_super_nodes", &OhmicResult::num_super_nodes)
        .def_ro("num_bridges", &OhmicResult::num_bridges)
        .def_ro("num_collapsed_polytomies", &OhmicResult::num_collapsed_polytomies)
        .def_ro("foster_sum", &OhmicResult::foster_sum)
        .def_ro("single_tree_log_l", &OhmicResult::single_tree_log_l)
        .def_ro("single_tree_aicc", &OhmicResult::single_tree_aicc)
        .def_ro("ohmic_log_l", &OhmicResult::ohmic_log_l)
        .def_ro("ohmic_aicc", &OhmicResult::ohmic_aicc)
        .def_ro("delta_log_l", &OhmicResult::delta_log_l)
        .def_ro("delta_aicc", &OhmicResult::delta_aicc)
        .def_ro("bridge_summaries", &OhmicResult::bridge_summaries)
        .def_ro("runtime_seconds", &OhmicResult::runtime_seconds)
        .def("to_modern_json", [](const OhmicResult& res, const std::string& filepath) {
            return res.to_modern_json(filepath).dump();
        }, "filepath"_a = "")
        .def("to_legacy_json", [](const OhmicResult& res, const std::string& filepath) {
            return res.to_legacy_json(filepath).dump();
        }, "filepath"_a = "");

    nb::class_<OhmicAnalyzer>(m, "OhmicAnalyzer")
        .def(nb::init<Alignment, OhmicAnalysisSettings>(), "alignment"_a, "settings"_a = OhmicAnalysisSettings{})
        .def("run", [](OhmicAnalyzer& analyzer) {
            return analyzer.run(nullptr);
        }, nb::call_guard<nb::gil_scoped_release>());

    // Hierarchical SQUINT Alignments (.hnex / .hdb) & Horizon Bubbles
    nb::enum_<ColumnScale>(m, "ColumnScale")
        .value("GlobalFine", ColumnScale::GlobalFine)
        .value("CladeLocalFine", ColumnScale::CladeLocalFine)
        .value("LineagePrivate", ColumnScale::LineagePrivate);

    nb::enum_<SquintMode>(m, "SquintMode")
        .value("Codon", SquintMode::Codon)
        .value("Protein", SquintMode::Protein)
        .value("Dna", SquintMode::Dna)
        .value("Hybrid", SquintMode::Hybrid);

    nb::enum_<SquintScaleFilter>(m, "SquintScaleFilter")
        .value("All", SquintScaleFilter::All)
        .value("GlobalCoreOnly", SquintScaleFilter::GlobalCoreOnly)
        .value("CladeLocalOnly", SquintScaleFilter::CladeLocalOnly);

    nb::class_<FrameshiftRecord>(m, "FrameshiftRecord")
        .def(nb::init<>())
        .def_ro("seq_name", &FrameshiftRecord::seq_name)
        .def_ro("approx_codon_pos", &FrameshiftRecord::approx_codon_pos)
        .def_ro("nt_pos", &FrameshiftRecord::nt_pos)
        .def_ro("phase_shift", &FrameshiftRecord::phase_shift)
        .def_ro("mdl_gain_nats", &FrameshiftRecord::mdl_gain_nats);

    nb::class_<HorizonBubbleRecord>(m, "HorizonBubbleRecord")
        .def(nb::init<>())
        .def_ro("tree_merge_step", &HorizonBubbleRecord::tree_merge_step)
        .def_ro("split_node_id", &HorizonBubbleRecord::split_node_id)
        .def_ro("left_node_id", &HorizonBubbleRecord::left_node_id)
        .def_ro("right_node_id", &HorizonBubbleRecord::right_node_id)
        .def_ro("left_clade_size", &HorizonBubbleRecord::left_clade_size)
        .def_ro("right_clade_size", &HorizonBubbleRecord::right_clade_size)
        .def_ro("left_col_span", &HorizonBubbleRecord::left_col_span)
        .def_ro("right_col_span", &HorizonBubbleRecord::right_col_span)
        .def_ro("dominant_biophys_class", &HorizonBubbleRecord::dominant_biophys_class)
        .def_ro("macro_biophys_gain_nats", &HorizonBubbleRecord::macro_biophys_gain_nats)
        .def_ro("delta_hydropathy", &HorizonBubbleRecord::delta_hydropathy)
        .def_ro("delta_charge", &HorizonBubbleRecord::delta_charge);

    nb::class_<StratifiedPartition>(m, "StratifiedPartition")
        .def(nb::init<>())
        .def_ro("partition_id", &StratifiedPartition::partition_id)
        .def_ro("scale", &StratifiedPartition::scale)
        .def_ro("owner_node_id", &StratifiedPartition::owner_node_id)
        .def_ro("owner_clade_label", &StratifiedPartition::owner_clade_label)
        .def_ro("leaf_names", &StratifiedPartition::leaf_names)
        .def_ro("component_col_indices", &StratifiedPartition::component_col_indices)
        .def_ro("alignment", &StratifiedPartition::alignment)
        .def_ro("tree", &StratifiedPartition::tree)
        .def_ro("freq_source", &StratifiedPartition::freq_source)
        .def_ro("branch_scale", &StratifiedPartition::branch_scale)
        .def_ro("delta_aicc_f3x4", &StratifiedPartition::delta_aicc_f3x4);

    nb::class_<MaterializeOptions>(m, "MaterializeOptions")
        .def(nb::init<>())
        .def_rw("component_id", &MaterializeOptions::component_id)
        .def_rw("scale_filter", &MaterializeOptions::scale_filter)
        .def_rw("clade_label", &MaterializeOptions::clade_label)
        .def_rw("taxa_filter", &MaterializeOptions::taxa_filter)
        .def_rw("region_spec", &MaterializeOptions::region_spec)
        .def_rw("min_posterior", &MaterializeOptions::min_posterior)
        .def_rw("coding_blocks_only", &MaterializeOptions::coding_blocks_only)
        .def_rw("weight_homology", &MaterializeOptions::weight_homology)
        .def_rw("as_nucleotide", &MaterializeOptions::as_nucleotide)
        .def_rw("allow_non_codon", &MaterializeOptions::allow_non_codon)
        .def_rw("allow_auto_mito_code", &MaterializeOptions::allow_auto_mito_code)
        .def_rw("do_finalize", &MaterializeOptions::do_finalize);

    nb::class_<StratifiedOptions>(m, "StratifiedOptions")
        .def(nb::init<>())
        .def_rw("min_posterior", &StratifiedOptions::min_posterior)
        .def_rw("coding_blocks_only", &StratifiedOptions::coding_blocks_only)
        .def_rw("weight_homology", &StratifiedOptions::weight_homology)
        .def_rw("include_global_core", &StratifiedOptions::include_global_core)
        .def_rw("include_clade_local", &StratifiedOptions::include_clade_local)
        .def_rw("min_clade_taxa", &StratifiedOptions::min_clade_taxa)
        .def_rw("aicc_min_codons", &StratifiedOptions::aicc_min_codons)
        .def_rw("aicc_promo_threshold", &StratifiedOptions::aicc_promo_threshold);

    nb::class_<HierarchicalArchive>(m, "HierarchicalArchive")
        .def_static("from_hnex_str", &HierarchicalArchive::from_hnex_str, "content"_a, nb::call_guard<nb::gil_scoped_release>())
        .def_static("from_hnex_file", &HierarchicalArchive::from_hnex_file, "filepath"_a, nb::call_guard<nb::gil_scoped_release>())
        .def_static("from_hdb_file", &HierarchicalArchive::from_hdb_file,
                    "filepath"_a, "component_filter"_a = -1, "region_spec"_a = "", nb::call_guard<nb::gil_scoped_release>())
        .def_static("load", &HierarchicalArchive::load,
                    "filepath"_a, "component_filter"_a = -1, "region_spec"_a = "", nb::call_guard<nb::gil_scoped_release>())
        .def_ro("format_version", &HierarchicalArchive::format_version)
        .def_ro("mode", &HierarchicalArchive::mode)
        .def_ro("mito_tga_trp", &HierarchicalArchive::mito_tga_trp)
        .def("num_components", [](const HierarchicalArchive& a) { return a.components.size(); })
        .def("component_summary", [](const HierarchicalArchive& a, size_t comp_idx) -> std::string {
            if (comp_idx >= a.components.size()) {
                throw std::out_of_range("HierarchicalArchive component index out of range");
            }
            const auto& c = a.components[comp_idx];
            nlohmann::json j = {
                {"comp_id", c.comp_id},
                {"num_taxa", c.seq_ids.size()},
                {"num_columns", c.num_columns},
                {"num_global_fine_cols", c.num_global_fine_cols},
                {"num_clade_local_cols", c.num_clade_local_cols},
                {"num_lineage_private_cols", c.num_lineage_private_cols},
                {"mean_core_posterior", c.mean_core_posterior},
                {"newick_tree", c.newick_tree},
                {"horizon_bubbles_count", c.horizon_bubbles.size()},
                {"frameshifts_repaired_count", c.frameshifts_repaired.size()}
            };
            return j.dump();
        }, "comp_idx"_a = 0)
        .def("horizon_bubbles", [](const HierarchicalArchive& a, size_t comp_idx) {
            return a.components.at(comp_idx).horizon_bubbles;
        }, "comp_idx"_a = 0)
        .def("frameshifts", [](const HierarchicalArchive& a, size_t comp_idx) {
            return a.components.at(comp_idx).frameshifts_repaired;
        }, "comp_idx"_a = 0)
        .def("materialize_component", [](const HierarchicalArchive& a, size_t comp_idx, const MaterializeOptions& opts, const std::string& code_name) {
            auto gc = code_name.empty() ? std::shared_ptr<const GeneticCode>(nullptr) : GeneticCode::from_name(code_name);
            return a.materialize_component(comp_idx, opts, gc);
        }, "comp_idx"_a = 0, "opts"_a = MaterializeOptions{}, "code_name"_a = "", nb::call_guard<nb::gil_scoped_release>())
        .def("materialize_stratified_partitions", [](const HierarchicalArchive& a, size_t comp_idx, const Tree& fitted_backbone_tree, const Alignment& full_comp_aln, const StratifiedOptions& opts) {
            return a.materialize_stratified_partitions(comp_idx, fitted_backbone_tree, full_comp_aln, opts).partitions;
        }, "comp_idx"_a, "fitted_backbone_tree"_a, "full_comp_aln"_a, "opts"_a = StratifiedOptions{}, nb::call_guard<nb::gil_scoped_release>())
        .def("analyze_bubbles_json", [](const HierarchicalArchive& a, size_t comp_idx, const std::string& code_name) -> std::string {
            auto gc = code_name.empty() ? std::shared_ptr<const GeneticCode>(nullptr) : GeneticCode::from_name(code_name);
            auto res = HorizonBubbleAnalyzer::analyze(a, comp_idx, gc.get());
            return HorizonBubbleAnalyzer::to_json(res).dump();
        }, "comp_idx"_a = 0, "code_name"_a = "", nb::call_guard<nb::gil_scoped_release>());

    // ESM-2 Site Priors & Mutation-Selection Selection Suite
    nb::class_<SitePriorsMetadata>(m, "SitePriorsMetadata")
        .def(nb::init<>())
        .def_rw("schema", &SitePriorsMetadata::schema)
        .def_rw("model_name", &SitePriorsMetadata::model_name)
        .def_rw("reference_mode", &SitePriorsMetadata::reference_mode)
        .def_rw("reference_sequence_aa", &SitePriorsMetadata::reference_sequence_aa)
        .def_rw("alignment_sha256", &SitePriorsMetadata::alignment_sha256)
        .def_rw("windowed_inference", &SitePriorsMetadata::windowed_inference)
        .def_ro("from_log_potentials", &SitePriorsMetadata::from_log_potentials);

    nb::class_<Preferences>(m, "Preferences")
        .def(nb::init<>())
        .def_static("from_csv", &Preferences::from_csv, "filepath"_a, "minpref"_a = 0.002)
        .def_static("from_site_priors_json", &Preferences::from_site_priors_json, "filepath"_a, "use_medoid_coupled_field"_a = false)
        .def_static("from_site_priors_json_str", &Preferences::from_site_priors_json_str, "json_str"_a, "use_medoid_coupled_field"_a = false)
        .def_static("load_auto", &Preferences::load_auto, "filepath"_a, "minpref"_a = 0.002, "use_medoid_coupled_field"_a = false)
        .def_static("uniform", &Preferences::uniform, "num_sites"_a)
        .def_static("from_log_potentials", [](const Matrix& H, const SitePriorsMetadata& meta) {
            if (H.cols() != 20) {
                throw std::invalid_argument("Preferences.from_log_potentials requires an L x 20 matrix");
            }
            Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor> hr(H.rows(), 20);
            for (Eigen::Index r = 0; r < H.rows(); ++r) {
                for (Eigen::Index c = 0; c < 20; ++c) hr(r, c) = H(r, c);
            }
            return Preferences::from_log_potentials(hr, meta);
        }, "H"_a, "metadata"_a = SitePriorsMetadata{})
        .def("num_sites", &Preferences::num_sites)
        .def("has_native_log_potentials", &Preferences::has_native_log_potentials)
        .def("metadata", &Preferences::metadata)
        .def("log_potential", [](const Preferences& p, size_t r, char aa) { return p.log_potential(r, aa); }, "site"_a, "aa"_a)
        .def("log_potential_idx", [](const Preferences& p, size_t r, size_t a) { return p.log_potential(r, a); }, "site"_a, "aa_idx"_a);

    m.def("reconstruct_esm_reference_aa",
          [](const Alignment& aln, const Tree* tree, const GeneticCode& gcode, const std::string& ref_mode) {
              return reconstruct_esm_reference_aa(aln, tree, gcode, ref_mode);
          }, "alignment"_a, "tree"_a.none(), "gcode"_a, "ref_mode"_a = "map_root");

    m.def("slice_priors_for_alignment", &slice_priors_for_alignment, "priors"_a, "alignment"_a);

    nb::class_<ESMSelectionSettings>(m, "ESMSelectionSettings")
        .def(nb::init<>())
        .def_rw("p_value_threshold", &ESMSelectionSettings::p_value_threshold)
        .def_rw("fdr_threshold", &ESMSelectionSettings::fdr_threshold)
        .def_rw("srv", &ESMSelectionSettings::srv)
        .def_rw("refine_branch_lengths", &ESMSelectionSettings::refine_branch_lengths)
        .def_rw("error_sink", &ESMSelectionSettings::error_sink)
        .def_rw("error_sink_max_weight", &ESMSelectionSettings::error_sink_max_weight)
        .def_rw("error_sink_omega", &ESMSelectionSettings::error_sink_omega)
        .def_rw("weight_homology", &ESMSelectionSettings::weight_homology)
        .def_rw("beta_fixed", &ESMSelectionSettings::beta_fixed)
        .def_rw("delta_2h", &ESMSelectionSettings::delta_2h)
        .def_rw("test_branches", &ESMSelectionSettings::test_branches)
        .def_rw("test_branch_regex", &ESMSelectionSettings::test_branch_regex)
        .def_rw("reference_branches", &ESMSelectionSettings::reference_branches)
        .def_rw("reference_branch_regex", &ESMSelectionSettings::reference_branch_regex)
        .def_rw("quiet", &ESMSelectionSettings::quiet);

    nb::class_<ESMBaselineFit>(m, "ESMBaselineFit")
        .def_ro("model_name", &ESMBaselineFit::model_name)
        .def_ro("reference_mode", &ESMBaselineFit::reference_mode)
        .def_ro("alignment_sha256", &ESMBaselineFit::alignment_sha256)
        .def_ro("windowed_inference", &ESMBaselineFit::windowed_inference)
        .def_ro("mg94_log_l", &ESMBaselineFit::mg94_log_l)
        .def_ro("mg94_omega", &ESMBaselineFit::mg94_omega)
        .def_ro("esm_log_l", &ESMBaselineFit::esm_log_l)
        .def_ro("delta_log_l", &ESMBaselineFit::delta_log_l)
        .def_ro("delta_aic", &ESMBaselineFit::delta_aic)
        .def_ro("beta_0", &ESMBaselineFit::beta_0)
        .def_ro("omega_0", &ESMBaselineFit::omega_0)
        .def_ro("expected_omega_esm", &ESMBaselineFit::expected_omega_esm)
        .def_ro("omega_test_h0_omega", &ESMBaselineFit::omega_test_h0_omega)
        .def_ro("omega_test_h1_omega", &ESMBaselineFit::omega_test_h1_omega)
        .def_ro("omega_test_lrt", &ESMBaselineFit::omega_test_lrt)
        .def_ro("omega_test_p_value", &ESMBaselineFit::omega_test_p_value)
        .def_ro("fitted_tree", &ESMBaselineFit::fitted_tree)
        .def_ro("site_expected_omega_esm", &ESMBaselineFit::site_expected_omega_esm);

    nb::class_<ESMBustedResult>(m, "ESMBustedResult")
        .def_ro("escape_mode", &ESMBustedResult::escape_mode)
        .def_ro("class_omegas", &ESMBustedResult::class_omegas)
        .def_ro("class_weights", &ESMBustedResult::class_weights)
        .def_ro("null_log_l", &ESMBustedResult::null_log_l)
        .def_ro("alt_log_l", &ESMBustedResult::alt_log_l)
        .def_ro("lrt", &ESMBustedResult::lrt)
        .def_ro("p_value", &ESMBustedResult::p_value)
        .def_ro("has_positive_selection", &ESMBustedResult::has_positive_selection)
        .def_ro("evidence_ratios", &ESMBustedResult::evidence_ratios)
        .def_ro("site_posterior_adaptive", &ESMBustedResult::site_posterior_adaptive)
        .def_ro("site_ebf_adaptive", &ESMBustedResult::site_ebf_adaptive)
        .def_ro("site_posterior_neutral_escape", &ESMBustedResult::site_posterior_neutral_escape)
        .def_ro("site_ebf_neutral_escape", &ESMBustedResult::site_ebf_neutral_escape);

    nb::class_<ESMFelSiteResult>(m, "ESMFelSiteResult")
        .def_ro("site_index", &ESMFelSiteResult::site_index)
        .def_ro("n_unique_codons", &ESMFelSiteResult::n_unique_codons)
        .def_ro("n_unique_aa", &ESMFelSiteResult::n_unique_aa)
        .def_ro("invariant_aa_gated", &ESMFelSiteResult::invariant_aa_gated)
        .def_ro("alpha", &ESMFelSiteResult::alpha)
        .def_ro("omega_e", &ESMFelSiteResult::omega_e)
        .def_ro("null_log_l", &ESMFelSiteResult::null_log_l)
        .def_ro("alt_log_l", &ESMFelSiteResult::alt_log_l)
        .def_ro("lrt", &ESMFelSiteResult::lrt)
        .def_ro("p_value", &ESMFelSiteResult::p_value)
        .def_ro("p_diversifying", &ESMFelSiteResult::p_diversifying)
        .def_ro("bh_q_value", &ESMFelSiteResult::bh_q_value)
        .def_ro("bh_q_diversifying", &ESMFelSiteResult::bh_q_diversifying)
        .def_ro("classification", &ESMFelSiteResult::classification);

    nb::class_<ESMFelResult>(m, "ESMFelResult")
        .def_ro("total_null_log_l", &ESMFelResult::total_null_log_l)
        .def_ro("total_alt_log_l", &ESMFelResult::total_alt_log_l)
        .def_ro("sites_diversifying", &ESMFelResult::sites_diversifying)
        .def_ro("sites_hyper_purifying", &ESMFelResult::sites_hyper_purifying)
        .def_ro("sites_diversifying_fdr", &ESMFelResult::sites_diversifying_fdr)
        .def_ro("sites_invariant", &ESMFelResult::sites_invariant)
        .def_ro("sites", &ESMFelResult::sites);

    nb::class_<ESMMemeSiteResult>(m, "ESMMemeSiteResult")
        .def_ro("site_index", &ESMMemeSiteResult::site_index)
        .def_ro("n_unique_aa", &ESMMemeSiteResult::n_unique_aa)
        .def_ro("alpha", &ESMMemeSiteResult::alpha)
        .def_ro("omega_minus", &ESMMemeSiteResult::omega_minus)
        .def_ro("omega_plus", &ESMMemeSiteResult::omega_plus)
        .def_ro("weight_plus", &ESMMemeSiteResult::weight_plus)
        .def_ro("null_log_l", &ESMMemeSiteResult::null_log_l)
        .def_ro("alt_log_l", &ESMMemeSiteResult::alt_log_l)
        .def_ro("lrt", &ESMMemeSiteResult::lrt)
        .def_ro("p_value", &ESMMemeSiteResult::p_value)
        .def_ro("bh_q_value", &ESMMemeSiteResult::bh_q_value)
        .def_ro("max_branch_ebf", &ESMMemeSiteResult::max_branch_ebf)
        .def_ro("num_episodic_branches", &ESMMemeSiteResult::num_episodic_branches);

    nb::class_<ESMMemeResult>(m, "ESMMemeResult")
        .def_ro("sites_episodic", &ESMMemeResult::sites_episodic)
        .def_ro("sites_episodic_fdr", &ESMMemeResult::sites_episodic_fdr)
        .def_ro("sites", &ESMMemeResult::sites);

    nb::class_<ESMRelaxResult>(m, "ESMRelaxResult")
        .def_ro("num_test_branches", &ESMRelaxResult::num_test_branches)
        .def_ro("num_reference_branches", &ESMRelaxResult::num_reference_branches)
        .def_ro("k_relax", &ESMRelaxResult::k_relax)
        .def_ro("null_log_l", &ESMRelaxResult::null_log_l)
        .def_ro("alt_log_l", &ESMRelaxResult::alt_log_l)
        .def_ro("lrt", &ESMRelaxResult::lrt)
        .def_ro("p_value", &ESMRelaxResult::p_value)
        .def_ro("call", &ESMRelaxResult::call);

    nb::class_<ESMContrastFelSiteResult>(m, "ESMContrastFelSiteResult")
        .def_ro("site_index", &ESMContrastFelSiteResult::site_index)
        .def_ro("n_unique_aa", &ESMContrastFelSiteResult::n_unique_aa)
        .def_ro("alpha", &ESMContrastFelSiteResult::alpha)
        .def_ro("omega_shared", &ESMContrastFelSiteResult::omega_shared)
        .def_ro("group_omegas", &ESMContrastFelSiteResult::group_omegas)
        .def_ro("lrt", &ESMContrastFelSiteResult::lrt)
        .def_ro("p_value", &ESMContrastFelSiteResult::p_value)
        .def_ro("bh_q_value", &ESMContrastFelSiteResult::bh_q_value);

    nb::class_<ESMContrastFelResult>(m, "ESMContrastFelResult")
        .def_ro("group_names", &ESMContrastFelResult::group_names)
        .def_ro("sites_differential", &ESMContrastFelResult::sites_differential)
        .def_ro("sites_differential_fdr", &ESMContrastFelResult::sites_differential_fdr)
        .def_ro("sites", &ESMContrastFelResult::sites);

    nb::class_<ESMSelectionAnalyzer>(m, "ESMSelectionAnalyzer")
        .def(nb::init<Tree, Alignment, Preferences, ESMSelectionSettings>(),
             "tree"_a, "alignment"_a, "priors"_a, "settings"_a = ESMSelectionSettings{})
        .def("baseline", &ESMSelectionAnalyzer::baseline)
        .def("set_precomputed_mg94", [](ESMSelectionAnalyzer& an, const Tree& tree, const MG94Parameters& params, Scalar log_likelihood) {
            FitResult fr;
            fr.tree = tree;
            fr.params = params;
            fr.log_likelihood = log_likelihood;
            an.set_precomputed_mg94(fr);
        }, "tree"_a, "params"_a, "log_likelihood"_a = 0.0)
        .def("fit_baseline", &ESMSelectionAnalyzer::fit_baseline, nb::call_guard<nb::gil_scoped_release>())
        .def("run_busted", &ESMSelectionAnalyzer::run_busted, "escape_mode"_a = true, nb::call_guard<nb::gil_scoped_release>())
        .def("run_fel", &ESMSelectionAnalyzer::run_fel, nb::call_guard<nb::gil_scoped_release>())
        .def("run_meme", [](ESMSelectionAnalyzer& an) { return an.run_meme(nullptr); }, nb::call_guard<nb::gil_scoped_release>())
        .def("run_relax", &ESMSelectionAnalyzer::run_relax, "is_test"_a, "is_ref"_a, nb::call_guard<nb::gil_scoped_release>())
        .def("run_contrast_fel", &ESMSelectionAnalyzer::run_contrast_fel, "branch_sets"_a, nb::call_guard<nb::gil_scoped_release>())
        .def_static("busted_to_modern_json",
                    [](const Tree& t, const Alignment& a, const ESMBaselineFit& b, const ESMSelectionSettings& s, const ESMBustedResult& r) {
                        return ESMSelectionAnalyzer::to_modern_json("esm_busted", t, a, b, s, Provenance{}, "", &r).dump(2);
                    }, "tree"_a, "alignment"_a, "baseline"_a, "settings"_a, "result"_a,
                    nb::call_guard<nb::gil_scoped_release>())
        .def_static("fel_to_modern_json",
                    [](const Tree& t, const Alignment& a, const ESMBaselineFit& b, const ESMSelectionSettings& s, const ESMFelResult& r) {
                        return ESMSelectionAnalyzer::to_modern_json("esm_fel", t, a, b, s, Provenance{}, "", nullptr, &r).dump(2);
                    }, "tree"_a, "alignment"_a, "baseline"_a, "settings"_a, "result"_a,
                    nb::call_guard<nb::gil_scoped_release>())
        .def_static("meme_to_modern_json",
                    [](const Tree& t, const Alignment& a, const ESMBaselineFit& b, const ESMSelectionSettings& s, const ESMMemeResult& r) {
                        return ESMSelectionAnalyzer::to_modern_json("esm_meme", t, a, b, s, Provenance{}, "", nullptr, nullptr, &r).dump(2);
                    }, "tree"_a, "alignment"_a, "baseline"_a, "settings"_a, "result"_a,
                    nb::call_guard<nb::gil_scoped_release>())
        .def_static("relax_to_modern_json",
                    [](const Tree& t, const Alignment& a, const ESMBaselineFit& b, const ESMSelectionSettings& s, const ESMRelaxResult& r) {
                        return ESMSelectionAnalyzer::to_modern_json("esm_relax", t, a, b, s, Provenance{}, "", nullptr, nullptr, nullptr, &r).dump(2);
                    }, "tree"_a, "alignment"_a, "baseline"_a, "settings"_a, "result"_a,
                    nb::call_guard<nb::gil_scoped_release>())
        .def_static("contrast_fel_to_modern_json",
                    [](const Tree& t, const Alignment& a, const ESMBaselineFit& b, const ESMSelectionSettings& s, const ESMContrastFelResult& r) {
                        return ESMSelectionAnalyzer::to_modern_json("esm_contrast_fel", t, a, b, s, Provenance{}, "", nullptr, nullptr, nullptr, nullptr, &r).dump(2);
                    }, "tree"_a, "alignment"_a, "baseline"_a, "settings"_a, "result"_a,
                    nb::call_guard<nb::gil_scoped_release>());

    // HyphAeon-Gen Epistatic Landscape (v0.4.0, v4 Sparse-J)
    nb::class_<LandscapeCalib>(m, "LandscapeCalib")
        .def(nb::init<>())
        .def_rw("kappa_0", &LandscapeCalib::kappa_0)
        .def_rw("delta_2h", &LandscapeCalib::delta_2h)
        .def_rw("delta_3h", &LandscapeCalib::delta_3h)
        .def_rw("c_0", &LandscapeCalib::c_0)
        .def_rw("omega_0", &LandscapeCalib::omega_0)
        .def_rw("beta_0", &LandscapeCalib::beta_0)
        .def_rw("c_tree", &LandscapeCalib::c_tree)
        .def_rw("turnover_ratio_val", &LandscapeCalib::turnover_ratio_val);

    nb::class_<LandscapeEdge>(m, "LandscapeEdge")
        .def(nb::init<>())
        .def_ro("i", &LandscapeEdge::i)
        .def_ro("j", &LandscapeEdge::j)
        .def_ro("codon_i_1based", &LandscapeEdge::codon_i_1based)
        .def_ro("codon_j_1based", &LandscapeEdge::codon_j_1based)
        .def_ro("frobenius", &LandscapeEdge::frobenius)
        .def_ro("esm2_contact", &LandscapeEdge::esm2_contact)
        .def_ro("aeon_coevo_z", &LandscapeEdge::aeon_coevo_z)
        .def_ro("phylo_coevo_z", &LandscapeEdge::phylo_coevo_z)
        .def_ro("alpha_sym", &LandscapeEdge::alpha_sym)
        .def_prop_ro("J_ij", [](const LandscapeEdge& e) -> Matrix { return Matrix(e.J_ij); });

    nb::class_<LandscapePriors>(m, "LandscapePriors")
        .def(nb::init<>())
        .def_static("is_landscape_json_str", &LandscapePriors::is_landscape_json_str, "json_str"_a)
        .def_static("is_landscape_json_file", &LandscapePriors::is_landscape_json_file, "filepath"_a)
        .def_static("from_json_file", &LandscapePriors::from_json_file, "filepath"_a)
        .def_static("from_json_str", &LandscapePriors::from_json_str, "json_str"_a)
        .def("to_preferences",
             [](const LandscapePriors& l, const std::string& field) { return l.to_preferences(field); },
             "field"_a = "w_r3")
        .def("slice_by_col_map", &LandscapePriors::slice_by_col_map,
             "col_map"_a, "expected_full_cols"_a = 0)
        .def("slice_for_alignment",
             [](const LandscapePriors& l, const Alignment& aln) { return l.slice_for_alignment(aln); },
             "alignment"_a)
        .def("apply_depth_pair_gate", &LandscapePriors::apply_depth_pair_gate, "mode"_a = "auto")
        .def_ro("schema", &LandscapePriors::schema)
        .def_ro("model_name", &LandscapePriors::model_name)
        .def_ro("gene_id", &LandscapePriors::gene_id)
        .def_ro("reference_taxon", &LandscapePriors::reference_taxon)
        .def_ro("reference_sequence_aa", &LandscapePriors::reference_sequence_aa)
        .def_ro("num_sites", &LandscapePriors::num_sites)
        .def_ro("num_taxa", &LandscapePriors::num_taxa)
        .def_ro("rank", &LandscapePriors::rank)
        .def_ro("orig_codon_pos_1based", &LandscapePriors::orig_codon_pos_1based)
        .def_ro("reference_imputed_positions_1based", &LandscapePriors::reference_imputed_positions_1based)
        .def_ro("calib", &LandscapePriors::calib)
        .def_ro("m_max", &LandscapePriors::m_max)
        .def_ro("c_tree_r3", &LandscapePriors::c_tree_r3)
        .def_ro("c_tree_r4", &LandscapePriors::c_tree_r4)
        .def_ro("c_tree_bridge_eval", &LandscapePriors::c_tree_bridge_eval)
        .def_ro("c_tree_r4_role", &LandscapePriors::c_tree_r4_role)
        .def_ro("depth_gate_pairs_active", &LandscapePriors::depth_gate_pairs_active)
        .def_prop_ro("pi_pos_tcag", [](const LandscapePriors& l) -> Matrix { return Matrix(l.pi_pos_tcag); })
        .def_ro("pi_cf_tcag", &LandscapePriors::pi_cf_tcag)
        .def_prop_ro("log_potentials", [](const LandscapePriors& l) -> Matrix { return Matrix(l.log_potentials); })
        .def_prop_ro("w_esm", [](const LandscapePriors& l) -> Matrix { return Matrix(l.w_esm); })
        .def_prop_ro("w_r3", [](const LandscapePriors& l) -> Matrix { return Matrix(l.w_r3); })
        .def_prop_ro("w_r4_unary", [](const LandscapePriors& l) -> Matrix { return Matrix(l.w_r4_unary); })
        .def_prop_ro("w_eff_medoid", [](const LandscapePriors& l) -> Matrix { return Matrix(l.w_eff_medoid); })
        .def_prop_ro("pi_site_20", [](const LandscapePriors& l) -> Matrix { return Matrix(l.pi_site_20); })
        .def_ro("rho_i", &LandscapePriors::rho_i)
        .def_ro("alpha_r3", &LandscapePriors::alpha_r3)
        .def_ro("omega_r3", &LandscapePriors::omega_r3)
        .def_ro("gamma_prior_weight", &LandscapePriors::gamma_prior_weight)
        .def_ro("eta_evidence_gate", &LandscapePriors::eta_evidence_gate)
        .def_ro("num_active_undir_edges", &LandscapePriors::num_active_undir_edges)
        .def_ro("active_edges", &LandscapePriors::active_edges);

    nb::class_<EpistaticConfig>(m, "EpistaticConfig")
        .def(nb::init<>())
        .def_rw("run_fel", &EpistaticConfig::run_fel)
        .def_rw("include_eb_baseline", &EpistaticConfig::include_eb_baseline)
        .def_rw("n_bridges", &EpistaticConfig::n_bridges)
        .def_rw("simulate_replicates", &EpistaticConfig::simulate_replicates)
        .def_rw("sample_denovo", &EpistaticConfig::sample_denovo)
        .def_rw("mh_steps_per_site", &EpistaticConfig::mh_steps_per_site)
        .def_rw("allow_imputed_ref", &EpistaticConfig::allow_imputed_ref)
        .def_rw("allow_unconverged", &EpistaticConfig::allow_unconverged)
        .def_rw("use_landscape_cf3x4", &EpistaticConfig::use_landscape_cf3x4)
        .def_rw("run_asr", &EpistaticConfig::run_asr)
        .def_rw("asr_gibbs_sweeps", &EpistaticConfig::asr_gibbs_sweeps)
        .def_rw("asr_order_bridges", &EpistaticConfig::asr_order_bridges)
        .def_rw("seed", &EpistaticConfig::seed)
        .def_rw("field_for_downstream", &EpistaticConfig::field_for_downstream)
        .def_rw("mutation_specs", &EpistaticConfig::mutation_specs);

    nb::class_<HobolthStoneStratumDiag>(m, "HobolthStoneStratumDiag")
        .def_ro("n_pairs", &HobolthStoneStratumDiag::n_pairs)
        .def_ro("mean_ess", &HobolthStoneStratumDiag::mean_ess)
        .def_ro("min_ess", &HobolthStoneStratumDiag::min_ess)
        .def_ro("delta_nats", &HobolthStoneStratumDiag::delta_nats)
        .def_ro("pure_dynamic_delta_nats", &HobolthStoneStratumDiag::pure_dynamic_delta_nats);

    nb::class_<HobolthStoneResult>(m, "HobolthStoneResult")
        .def_ro("status", &HobolthStoneResult::status)
        .def_ro("sampling_protocol", &HobolthStoneResult::sampling_protocol)
        .def_ro("n_cherries", &HobolthStoneResult::n_cherries)
        .def_ro("n_pairs_selected", &HobolthStoneResult::n_pairs_selected)
        .def_ro("n_pairs_contributing", &HobolthStoneResult::n_pairs_contributing)
        .def_ro("n_unique_tips", &HobolthStoneResult::n_unique_tips)
        .def_ro("n_true_sister_pairs", &HobolthStoneResult::n_true_sister_pairs)
        .def_ro("n_bridges", &HobolthStoneResult::n_bridges)
        .def_ro("n_cherry_codon_obs", &HobolthStoneResult::n_cherry_codon_obs)
        .def_ro("r3_cherry_cond_ll_per_codon", &HobolthStoneResult::r3_cherry_cond_ll_per_codon)
        .def_ro("r4_hobolth_stone_delta_total_nats", &HobolthStoneResult::r4_hobolth_stone_delta_total_nats)
        .def_ro("r4_hobolth_stone_delta_se_nats", &HobolthStoneResult::r4_hobolth_stone_delta_se_nats)
        .def_ro("r4_hobolth_stone_delta_per_codon", &HobolthStoneResult::r4_hobolth_stone_delta_per_codon)
        .def_ro("r4_cherry_cond_ll_per_codon", &HobolthStoneResult::r4_cherry_cond_ll_per_codon)
        .def_ro("mean_ESS", &HobolthStoneResult::mean_ESS)
        .def_ro("min_ESS", &HobolthStoneResult::min_ESS)
        .def_ro("median_ESS", &HobolthStoneResult::median_ESS)
        .def_ro("max_dlam_drift", &HobolthStoneResult::max_dlam_drift)
        .def_ro("onebody_mf_rho_delta_nats", &HobolthStoneResult::onebody_mf_rho_delta_nats)
        .def_ro("onebody_medoid_delta_nats", &HobolthStoneResult::onebody_medoid_delta_nats)
        .def_ro("pure_dynamic_epistasis_delta_nats", &HobolthStoneResult::pure_dynamic_epistasis_delta_nats)
        .def_ro("pure_dynamic_over_medoid_delta_nats", &HobolthStoneResult::pure_dynamic_over_medoid_delta_nats)
        .def_ro("shallow", &HobolthStoneResult::shallow)
        .def_ro("medium", &HobolthStoneResult::medium)
        .def_ro("deep", &HobolthStoneResult::deep)
        .def_ro("n_double_var_coupled_cherry_events", &HobolthStoneResult::n_double_var_coupled_cherry_events)
        .def_ro("mean_cherry_chimera_work_W", &HobolthStoneResult::mean_cherry_chimera_work_W)
        .def_ro("n_true_sister_double_var_events", &HobolthStoneResult::n_true_sister_double_var_events)
        .def_ro("true_sister_cherry_chimera_work_W", &HobolthStoneResult::true_sister_cherry_chimera_work_W);

    nb::class_<FELSitewiseResult>(m, "FELSitewiseResult")
        .def_ro("alpha", &FELSitewiseResult::alpha)
        .def_ro("omega", &FELSitewiseResult::omega)
        .def_ro("lls", &FELSitewiseResult::lls)
        .def_ro("pvals", &FELSitewiseResult::pvals)
        .def_ro("total_ll", &FELSitewiseResult::total_ll)
        .def_ro("n_diversifying_p010", &FELSitewiseResult::n_diversifying_p010)
        .def_ro("n_purifying_p010", &FELSitewiseResult::n_purifying_p010);

    nb::class_<LadderResult>(m, "LadderResult")
        .def_ro("L", &LadderResult::L)
        .def_ro("N", &LadderResult::N)
        .def_ro("n_obs", &LadderResult::n_obs)
        .def_ro("r0_status", &LadderResult::r0_status)
        .def_ro("c_r0", &LadderResult::c_r0)
        .def_ro("omega_r0", &LadderResult::omega_r0)
        .def_ro("ll_r0", &LadderResult::ll_r0)
        .def_ro("has_fel", &LadderResult::has_fel)
        .def_ro("fel", &LadderResult::fel)
        .def_ro("r2a_status", &LadderResult::r2a_status)
        .def_ro("c_r2a", &LadderResult::c_r2a)
        .def_ro("beta_r2a", &LadderResult::beta_r2a)
        .def_ro("omega_r2a", &LadderResult::omega_r2a)
        .def_ro("ll_r2a", &LadderResult::ll_r2a)
        .def_ro("has_efel", &LadderResult::has_efel)
        .def_ro("efel", &LadderResult::efel)
        .def_ro("has_eb_dirichlet", &LadderResult::has_eb_dirichlet)
        .def_ro("r2c_status", &LadderResult::r2c_status)
        .def_ro("r2c_at_bounds", &LadderResult::r2c_at_bounds)
        .def_ro("c_r2c", &LadderResult::c_r2c)
        .def_ro("ll_r2c", &LadderResult::ll_r2c)
        .def_ro("r3_status", &LadderResult::r3_status)
        .def_ro("c_r3", &LadderResult::c_r3)
        .def_ro("ll_r3", &LadderResult::ll_r3)
        .def_ro("site_lls_r3", &LadderResult::site_lls_r3)
        .def_ro("n_sites_omega_e_gt_1_05", &LadderResult::n_sites_omega_e_gt_1_05)
        .def_ro("r4_proxy_status", &LadderResult::r4_proxy_status)
        .def_ro("c_r4", &LadderResult::c_r4)
        .def_ro("hobolth_stone", &LadderResult::hobolth_stone);

    nb::class_<EpistaticPairRow>(m, "EpistaticPairRow")
        .def_ro("rank", &EpistaticPairRow::rank)
        .def_ro("idx_i_0based", &EpistaticPairRow::idx_i_0based)
        .def_ro("idx_j_0based", &EpistaticPairRow::idx_j_0based)
        .def_ro("codon_i_1based", &EpistaticPairRow::codon_i_1based)
        .def_ro("codon_j_1based", &EpistaticPairRow::codon_j_1based)
        .def_prop_ro("ref_aa_i", [](const EpistaticPairRow& r) { return std::string(1, r.ref_aa_i); })
        .def_prop_ro("ref_aa_j", [](const EpistaticPairRow& r) { return std::string(1, r.ref_aa_j); })
        .def_ro("seq_sep", &EpistaticPairRow::seq_sep)
        .def_ro("idx_sep_compact", &EpistaticPairRow::idx_sep_compact)
        .def_ro("J_frobenius", &EpistaticPairRow::J_frobenius)
        .def_ro("J_ref_pair", &EpistaticPairRow::J_ref_pair)
        .def_ro("esm2_contact_prob", &EpistaticPairRow::esm2_contact_prob)
        .def_ro("aeon_coevo_z", &EpistaticPairRow::aeon_coevo_z)
        .def_ro("phylo_coevo_z", &EpistaticPairRow::phylo_coevo_z)
        .def_ro("n_branches_total", &EpistaticPairRow::n_branches_total)
        .def_ro("n_branches_mut_i", &EpistaticPairRow::n_branches_mut_i)
        .def_ro("n_branches_mut_j", &EpistaticPairRow::n_branches_mut_j)
        .def_ro("n_same_branch_co_mut", &EpistaticPairRow::n_same_branch_co_mut)
        .def_ro("n_same_or_parent_child_co_mut", &EpistaticPairRow::n_same_or_parent_child_co_mut)
        .def_ro("branch_co_mut_fisher_p", &EpistaticPairRow::branch_co_mut_fisher_p)
        .def_ro("top_favorable_pairs", &EpistaticPairRow::top_favorable_pairs)
        .def_ro("top_clash_pairs", &EpistaticPairRow::top_clash_pairs)
        .def_ro("n_cherry_events", &EpistaticPairRow::n_cherry_events)
        .def_ro("mean_cherry_chimera_work_W", &EpistaticPairRow::mean_cherry_chimera_work_W);

    nb::class_<ScoredVariantRow>(m, "ScoredVariantRow")
        .def_ro("mutation", &ScoredVariantRow::mutation)
        .def_ro("depth", &ScoredVariantRow::depth)
        .def_ro("delta_E_rung3", &ScoredVariantRow::delta_E_rung3)
        .def_ro("delta_E_rung4_sparsej", &ScoredVariantRow::delta_E_rung4_sparsej)
        .def_ro("sum_single_delta_E_rung4", &ScoredVariantRow::sum_single_delta_E_rung4)
        .def_ro("epistatic_ddE_rung4", &ScoredVariantRow::epistatic_ddE_rung4)
        .def_ro("predicted_damage_score", &ScoredVariantRow::predicted_damage_score)
        .def_ro("ref_sites_imputed", &ScoredVariantRow::ref_sites_imputed);

    nb::class_<CoupledTreeSimResult>(m, "CoupledTreeSimResult")
        .def_ro("jsd_status", &CoupledTreeSimResult::jsd_status)
        .def_ro("n_jsd_eligible_sites", &CoupledTreeSimResult::n_jsd_eligible_sites)
        .def_ro("mean_site_jsd", &CoupledTreeSimResult::mean_site_jsd)
        .def_ro("median_site_jsd", &CoupledTreeSimResult::median_site_jsd)
        .def_ro("n_synonymous_jumps", &CoupledTreeSimResult::n_synonymous_jumps)
        .def_ro("n_nonsynonymous_jumps", &CoupledTreeSimResult::n_nonsynonymous_jumps)
        .def_ro("nsyn_to_syn_jump_ratio", &CoupledTreeSimResult::nsyn_to_syn_jump_ratio)
        .def_ro("root_mh_acc_rate", &CoupledTreeSimResult::root_mh_acc_rate);

    nb::class_<DeNovoSampleRow>(m, "DeNovoSampleRow")
        .def_ro("sample_id", &DeNovoSampleRow::sample_id)
        .def_ro("nt_seq", &DeNovoSampleRow::nt_seq)
        .def_ro("aa_seq", &DeNovoSampleRow::aa_seq)
        .def_ro("aa_identity_vs_ref", &DeNovoSampleRow::aa_identity_vs_ref)
        .def_ro("n_steps", &DeNovoSampleRow::n_steps)
        .def_ro("acc_rate", &DeNovoSampleRow::acc_rate)
        .def_ro("e_init", &DeNovoSampleRow::e_init)
        .def_ro("e_final", &DeNovoSampleRow::e_final)
        .def_ro("delta_e_relaxation", &DeNovoSampleRow::delta_e_relaxation)
        .def_ro("incremental_energy_drift", &DeNovoSampleRow::incremental_energy_drift);

    nb::class_<EpistaticASRNodeRow>(m, "EpistaticASRNodeRow")
        .def_ro("node_id", &EpistaticASRNodeRow::node_id)
        .def_ro("node_name", &EpistaticASRNodeRow::node_name)
        .def_ro("mean_aa_entropy_r3", &EpistaticASRNodeRow::mean_aa_entropy_r3)
        .def_ro("n_r4_icm_diffs_vs_r3_marg", &EpistaticASRNodeRow::n_r4_icm_diffs_vs_r3_marg)
        .def_ro("r3_marg_nt_seq", &EpistaticASRNodeRow::r3_marg_nt_seq)
        .def_ro("r3_marg_aa_seq", &EpistaticASRNodeRow::r3_marg_aa_seq)
        .def_ro("r3_joint_nt_seq", &EpistaticASRNodeRow::r3_joint_nt_seq)
        .def_ro("r3_joint_aa_seq", &EpistaticASRNodeRow::r3_joint_aa_seq)
        .def_ro("r4_map_nt_seq", &EpistaticASRNodeRow::r4_map_nt_seq)
        .def_ro("r4_map_aa_seq", &EpistaticASRNodeRow::r4_map_aa_seq)
        .def_ro("p_r3_aa", &EpistaticASRNodeRow::p_r3_aa)
        .def_ro("p_r4_aa", &EpistaticASRNodeRow::p_r4_aa)
        .def_ro("max_r3_codon_norm_err", &EpistaticASRNodeRow::max_r3_codon_norm_err);

    nb::class_<EpistaticClashRow>(m, "EpistaticClashRow")
        .def_ro("node_id", &EpistaticClashRow::node_id)
        .def_ro("node_name", &EpistaticClashRow::node_name)
        .def_ro("idx_i_0based", &EpistaticClashRow::idx_i_0based)
        .def_ro("idx_j_0based", &EpistaticClashRow::idx_j_0based)
        .def_ro("codon_i_1based", &EpistaticClashRow::codon_i_1based)
        .def_ro("codon_j_1based", &EpistaticClashRow::codon_j_1based)
        .def_ro("r3_marg_pair_aa", &EpistaticClashRow::r3_marg_pair_aa)
        .def_ro("alt_pair_aa", &EpistaticClashRow::alt_pair_aa)
        .def_ro("h_i", &EpistaticClashRow::h_i)
        .def_ro("h_j", &EpistaticClashRow::h_j)
        .def_ro("min_alt_p_r3", &EpistaticClashRow::min_alt_p_r3)
        .def_ro("delta_surrogate_nats", &EpistaticClashRow::delta_surrogate_nats);

    nb::class_<BranchMutationOrderRow>(m, "BranchMutationOrderRow")
        .def_ro("parent_node_id", &BranchMutationOrderRow::parent_node_id)
        .def_ro("child_node_id", &BranchMutationOrderRow::child_node_id)
        .def_ro("parent_name", &BranchMutationOrderRow::parent_name)
        .def_ro("child_name", &BranchMutationOrderRow::child_name)
        .def_ro("branch_length_r3", &BranchMutationOrderRow::branch_length_r3)
        .def_ro("idx_i_0based", &BranchMutationOrderRow::idx_i_0based)
        .def_ro("idx_j_0based", &BranchMutationOrderRow::idx_j_0based)
        .def_ro("codon_i_1based", &BranchMutationOrderRow::codon_i_1based)
        .def_ro("codon_j_1based", &BranchMutationOrderRow::codon_j_1based)
        .def_prop_ro("parent_aa_i", [](const BranchMutationOrderRow& r) { return std::string(1, r.parent_aa_i); })
        .def_prop_ro("child_aa_i", [](const BranchMutationOrderRow& r) { return std::string(1, r.child_aa_i); })
        .def_prop_ro("parent_aa_j", [](const BranchMutationOrderRow& r) { return std::string(1, r.parent_aa_j); })
        .def_prop_ro("child_aa_j", [](const BranchMutationOrderRow& r) { return std::string(1, r.child_aa_j); })
        .def_ro("n_bridges", &BranchMutationOrderRow::n_bridges)
        .def_ro("prob_i_before_j_r4", &BranchMutationOrderRow::prob_i_before_j_r4)
        .def_ro("prob_j_before_i_r4", &BranchMutationOrderRow::prob_j_before_i_r4)
        .def_ro("prob_tie_r4", &BranchMutationOrderRow::prob_tie_r4)
        .def_ro("prob_i_before_j_r3_proposal", &BranchMutationOrderRow::prob_i_before_j_r3_proposal)
        .def_ro("branch_ess", &BranchMutationOrderRow::branch_ess)
        .def_ro("delta_E_int_i_first_minus_j_first", &BranchMutationOrderRow::delta_E_int_i_first_minus_j_first);

    nb::class_<EpistaticASRResult>(m, "EpistaticASRResult")
        .def_ro("L", &EpistaticASRResult::L)
        .def_ro("N", &EpistaticASRResult::N)
        .def_ro("c_tree_used", &EpistaticASRResult::c_tree_used)
        .def_ro("gibbs_sweeps", &EpistaticASRResult::gibbs_sweeps)
        .def_ro("n_order_bridges", &EpistaticASRResult::n_order_bridges)
        .def_ro("max_r3_codon_norm_err", &EpistaticASRResult::max_r3_codon_norm_err)
        .def_ro("n_total_icm_codon_diffs", &EpistaticASRResult::n_total_icm_codon_diffs)
        .def_ro("nodes", &EpistaticASRResult::nodes)
        .def_ro("clash_sites", &EpistaticASRResult::clash_sites)
        .def_ro("branch_orders", &EpistaticASRResult::branch_orders)
        .def_ro("orig_codon_pos_1based", &EpistaticASRResult::orig_codon_pos_1based)
        .def("to_json_str", [](const EpistaticASRResult& r) { return r.to_json().dump(2); }, nb::call_guard<nb::gil_scoped_release>())
        .def("to_fasta", static_cast<std::string (EpistaticASRResult::*)() const>(&EpistaticASRResult::to_fasta));

    nb::class_<EpistaticAnalysisResult>(m, "EpistaticAnalysisResult")
        .def_ro("gene_id", &EpistaticAnalysisResult::gene_id)
        .def_ro("L", &EpistaticAnalysisResult::L)
        .def_ro("N", &EpistaticAnalysisResult::N)
        .def_ro("n_obs", &EpistaticAnalysisResult::n_obs)
        .def_ro("db_61L_max_error", &EpistaticAnalysisResult::db_61L_max_error)
        .def_ro("e_wt_ref", &EpistaticAnalysisResult::e_wt_ref)
        .def_ro("n_active_undir_edges", &EpistaticAnalysisResult::n_active_undir_edges)
        .def_ro("active_partners_per_site", &EpistaticAnalysisResult::active_partners_per_site)
        .def_ro("mean_rho_all", &EpistaticAnalysisResult::mean_rho_all)
        .def_ro("mean_rho_coupled", &EpistaticAnalysisResult::mean_rho_coupled)
        .def_ro("global_k4_acl_weights", &EpistaticAnalysisResult::global_k4_acl_weights)
        .def_ro("medoid_taxon_names", &EpistaticAnalysisResult::medoid_taxon_names)
        .def_ro("ladder", &EpistaticAnalysisResult::ladder)
        .def_ro("epistatic_pairs", &EpistaticAnalysisResult::epistatic_pairs)
        .def_ro("scored_variants", &EpistaticAnalysisResult::scored_variants)
        .def_ro("simulations", &EpistaticAnalysisResult::simulations)
        .def_ro("denovo_samples", &EpistaticAnalysisResult::denovo_samples)
        .def_ro("asr_result", &EpistaticAnalysisResult::asr_result);

    m.def("run_hyphaeon_gen",
          [](const Tree& tree, const Alignment& alignment, const LandscapePriors& landscape, const EpistaticConfig& config) {
              const LandscapePriors sliced = landscape.slice_for_alignment(alignment);
              const EpistaticBundle bundle = EpistaticBundle::prepare(alignment, tree, &sliced);
              return EpistaticLandscape::run(bundle, sliced, config);
          },
          "tree"_a, "alignment"_a, "landscape"_a, "config"_a = EpistaticConfig{},
          nb::call_guard<nb::gil_scoped_release>());

    m.def("run_hyphaeon_asr",
          [](const Tree& tree, const Alignment& alignment, const LandscapePriors& landscape,
             Scalar c_tree, int gibbs_sweeps, int n_order_bridges, bool use_landscape_cf3x4, uint64_t seed) {
              const LandscapePriors sliced = landscape.slice_for_alignment(alignment);
              const EpistaticBundle bundle = EpistaticBundle::prepare(alignment, tree, &sliced);
              const Scalar use_c = (c_tree > 0.0)
                  ? c_tree
                  : ((sliced.c_tree_bridge_eval > 0.0) ? sliced.c_tree_bridge_eval : sliced.c_tree_r3);
              return EpistaticLandscape::run_epistatic_asr(
                  bundle, sliced, use_c, gibbs_sweeps, n_order_bridges, use_landscape_cf3x4, seed
              );
          },
          "tree"_a, "alignment"_a, "landscape"_a,
          "c_tree"_a = 0.0, "gibbs_sweeps"_a = 12, "n_order_bridges"_a = 128,
          "use_landscape_cf3x4"_a = false, "seed"_a = 42ULL,
          nb::call_guard<nb::gil_scoped_release>());

    m.def("score_hyphaeon_mutations",
          [](const Tree& tree, const Alignment& alignment, const LandscapePriors& landscape,
             const std::vector<std::string>& mutation_specs, bool allow_imputed_ref) {
              const LandscapePriors sliced = landscape.slice_for_alignment(alignment);
              const EpistaticBundle bundle = EpistaticBundle::prepare(alignment, tree, &sliced);
              const EpistaticAdjacency adj = build_epistatic_adjacency(sliced);
              const std::vector<int8_t> ref_aa = EpistaticLandscape::resolve_reference_aa_indices(bundle, sliced);
              return EpistaticLandscape::score_mutation_specs(
                  bundle, sliced, adj, ref_aa, mutation_specs, allow_imputed_ref
              );
          },
          "tree"_a, "alignment"_a, "landscape"_a, "mutation_specs"_a, "allow_imputed_ref"_a = false,
          nb::call_guard<nb::gil_scoped_release>());

    m.def("epistatic_result_to_json",
          [](const EpistaticAnalysisResult& result, const LandscapePriors& landscape,
             const Tree& tree, const Alignment& alignment) {
              const LandscapePriors sliced = landscape.slice_for_alignment(alignment);
              const EpistaticBundle bundle = EpistaticBundle::prepare(alignment, tree, &sliced);
              return result.to_v3_json(sliced, bundle).dump(2);
          },
          "result"_a, "landscape"_a, "tree"_a, "alignment"_a,
          nb::call_guard<nb::gil_scoped_release>());

    // Branch-heterogeneous 64-codon code-scan engine
    nb::class_<CodeScanTerminalBoundaryAudit>(m, "CodeScanTerminalBoundaryAudit")
        .def(nb::init<>())
        .def_ro("enabled", &CodeScanTerminalBoundaryAudit::enabled)
        .def_ro("spec", &CodeScanTerminalBoundaryAudit::spec)
        .def_ro("boundary_start_1based", &CodeScanTerminalBoundaryAudit::boundary_start_1based)
        .def_ro("boundary_end_1based", &CodeScanTerminalBoundaryAudit::boundary_end_1based)
        .def_ro("core_codons", &CodeScanTerminalBoundaryAudit::core_codons)
        .def_ro("boundary_codons", &CodeScanTerminalBoundaryAudit::boundary_codons)
        .def_ro("post_tail_codons", &CodeScanTerminalBoundaryAudit::post_tail_codons)
        .def_ro("fg_terminal_candidate_fraction", &CodeScanTerminalBoundaryAudit::fg_terminal_candidate_fraction)
        .def_ro("bg_canonical_stop_fraction", &CodeScanTerminalBoundaryAudit::bg_canonical_stop_fraction)
        .def_ro("plus1_atg_overlap_count", &CodeScanTerminalBoundaryAudit::plus1_atg_overlap_count)
        .def_ro("plus2_atg_overlap_count", &CodeScanTerminalBoundaryAudit::plus2_atg_overlap_count)
        .def_ro("fg_evaluated_termini", &CodeScanTerminalBoundaryAudit::fg_evaluated_termini)
        .def_ro("atg_overlap_fraction", &CodeScanTerminalBoundaryAudit::atg_overlap_fraction)
        .def_ro("atg_overlap_confounder_warning", &CodeScanTerminalBoundaryAudit::atg_overlap_confounder_warning)
        .def_ro("post_tail_gap_or_stop_fraction_fg", &CodeScanTerminalBoundaryAudit::post_tail_gap_or_stop_fraction_fg)
        .def_ro("post_tail_gap_or_stop_fraction_bg", &CodeScanTerminalBoundaryAudit::post_tail_gap_or_stop_fraction_bg);

    nb::class_<GeneticCodeStage0Audit>(m, "GeneticCodeStage0Audit")
        .def(nb::init<>())
        .def_ro("evaluated", &GeneticCodeStage0Audit::evaluated)
        .def_ro("conflict_detected", &GeneticCodeStage0Audit::conflict_detected)
        .def_ro("auto_switched", &GeneticCodeStage0Audit::auto_switched)
        .def_ro("requested_code", &GeneticCodeStage0Audit::requested_code)
        .def_ro("active_code", &GeneticCodeStage0Audit::active_code)
        .def_ro("recommended_code", &GeneticCodeStage0Audit::recommended_code)
        .def_ro("internal_base_stops", &GeneticCodeStage0Audit::internal_base_stops)
        .def_ro("taxa_with_internal_base_stops", &GeneticCodeStage0Audit::taxa_with_internal_base_stops)
        .def_ro("base_m0_log_l", &GeneticCodeStage0Audit::base_m0_log_l)
        .def_ro("best_m0_log_l", &GeneticCodeStage0Audit::best_m0_log_l)
        .def_ro("delta_log_l", &GeneticCodeStage0Audit::delta_log_l)
        .def_ro("delta_bic", &GeneticCodeStage0Audit::delta_bic)
        .def_ro("warning", &GeneticCodeStage0Audit::warning);

    nb::class_<CodeScanSettings>(m, "CodeScanSettings")
        .def(nb::init<>())
        .def_rw("base_code", &CodeScanSettings::base_code)
        .def_rw("branches_spec", &CodeScanSettings::branches_spec)
        .def_rw("branch_code_spec", &CodeScanSettings::branch_code_spec)
        .def_rw("scan_mode", &CodeScanSettings::scan_mode)
        .def_rw("focal_codons_csv", &CodeScanSettings::focal_codons_csv)
        .def_rw("terminal_boundary_spec", &CodeScanSettings::terminal_boundary_spec)
        .def_rw("internal_nodes_mode", &CodeScanSettings::internal_nodes_mode)
        .def_rw("multi_hit", &CodeScanSettings::multi_hit)
        .def_rw("auto_promote_m3", &CodeScanSettings::auto_promote_m3)
        .def_rw("stop_penalty", &CodeScanSettings::stop_penalty)
        .def_rw("null_controls", &CodeScanSettings::null_controls)
        .def_rw("quiet", &CodeScanSettings::quiet);

    nb::class_<CodeScanCandidateAA>(m, "CodeScanCandidateAA")
        .def_prop_ro("aa", [](const CodeScanCandidateAA& r) { return std::string(1, r.aa); })
        .def_ro("log_l", &CodeScanCandidateAA::log_l)
        .def_ro("delta_ll_vs_base", &CodeScanCandidateAA::delta_ll_vs_base)
        .def_ro("akaike_weight", &CodeScanCandidateAA::akaike_weight)
        .def_ro("delta_ll_multihit", &CodeScanCandidateAA::delta_ll_multihit);

    nb::class_<CodeScanFocalCodonResult>(m, "CodeScanFocalCodonResult")
        .def_ro("codon", &CodeScanFocalCodonResult::codon)
        .def_prop_ro("base_aa", [](const CodeScanFocalCodonResult& r) { return std::string(1, r.base_aa); })
        .def_prop_ro("best_aa", [](const CodeScanFocalCodonResult& r) { return std::string(1, r.best_aa); })
        .def_ro("best_delta_ll_vs_base", &CodeScanFocalCodonResult::best_delta_ll_vs_base)
        .def_ro("best_delta_ll_multihit", &CodeScanFocalCodonResult::best_delta_ll_multihit)
        .def_prop_ro("best_aa_multihit", [](const CodeScanFocalCodonResult& r) { return std::string(1, r.best_aa_multihit); })
        .def_ro("best_akaike_weight", &CodeScanFocalCodonResult::best_akaike_weight)
        .def_ro("foreground_count", &CodeScanFocalCodonResult::foreground_count)
        .def_ro("background_count", &CodeScanFocalCodonResult::background_count)
        .def_ro("min_hamming_to_bg_consensus", &CodeScanFocalCodonResult::min_hamming_to_bg_consensus)
        .def_prop_ro("consensus_bg_aa", [](const CodeScanFocalCodonResult& r) { return std::string(1, r.consensus_bg_aa); })
        .def_ro("consensus_bg_frac", &CodeScanFocalCodonResult::consensus_bg_frac)
        .def_ro("mean_blosum62_vs_bg", &CodeScanFocalCodonResult::mean_blosum62_vs_bg)
        .def_ro("binomial_p_value", &CodeScanFocalCodonResult::binomial_p_value)
        .def_ro("two_step_or_contamination_warning", &CodeScanFocalCodonResult::two_step_or_contamination_warning)
        .def_ro("warning_reason", &CodeScanFocalCodonResult::warning_reason)
        .def_ro("candidates", &CodeScanFocalCodonResult::candidates);

    nb::class_<CodeScanModelRow>(m, "CodeScanModelRow")
        .def_ro("name", &CodeScanModelRow::name)
        .def_ro("log_l", &CodeScanModelRow::log_l)
        .def_ro("parameters", &CodeScanModelRow::parameters)
        .def_ro("aicc", &CodeScanModelRow::aicc)
        .def_ro("delta_ll_vs_m1", &CodeScanModelRow::delta_ll_vs_m1);

    nb::class_<CodeScanNullControlRow>(m, "CodeScanNullControlRow")
        .def_ro("codon", &CodeScanNullControlRow::codon)
        .def_prop_ro("original_aa", [](const CodeScanNullControlRow& r) { return std::string(1, r.original_aa); })
        .def_ro("foreground_count", &CodeScanNullControlRow::foreground_count)
        .def_ro("log_l_broken", &CodeScanNullControlRow::log_l_broken)
        .def_ro("delta_ll_vs_base", &CodeScanNullControlRow::delta_ll_vs_base);

    nb::class_<CodeScanSiteAuditRow>(m, "CodeScanSiteAuditRow")
        .def_ro("site_1based", &CodeScanSiteAuditRow::site_1based)
        .def_ro("codon", &CodeScanSiteAuditRow::codon)
        .def_ro("node_name", &CodeScanSiteAuditRow::node_name)
        .def_ro("is_foreground_mrca", &CodeScanSiteAuditRow::is_foreground_mrca)
        .def_ro("map_codon", &CodeScanSiteAuditRow::map_codon)
        .def_prop_ro("map_aa_base", [](const CodeScanSiteAuditRow& r) { return std::string(1, r.map_aa_base); })
        .def_prop_ro("map_aa_alt", [](const CodeScanSiteAuditRow& r) { return std::string(1, r.map_aa_alt); })
        .def_ro("posterior", &CodeScanSiteAuditRow::posterior);

    nb::class_<CodeScanResult>(m, "CodeScanResult")
        .def_ro("num_taxa", &CodeScanResult::num_taxa)
        .def_ro("num_codons", &CodeScanResult::num_codons)
        .def_ro("num_patterns", &CodeScanResult::num_patterns)
        .def_ro("foreground_branches", &CodeScanResult::foreground_branches)
        .def_ro("background_branches", &CodeScanResult::background_branches)
        .def_ro("dll_m3_minus_m1", &CodeScanResult::dll_m3_minus_m1)
        .def_ro("dll_m3_minus_m2", &CodeScanResult::dll_m3_minus_m2)
        .def_ro("m3_vs_m1_p_value", &CodeScanResult::m3_vs_m1_p_value)
        .def_ro("exceeds_all_null_controls", &CodeScanResult::exceeds_all_null_controls)
        .def_ro("any_two_step_warning", &CodeScanResult::any_two_step_warning)
        .def_ro("auto_promoted_m3", &CodeScanResult::auto_promoted_m3)
        .def_ro("promoted_branch_code", &CodeScanResult::promoted_branch_code)
        .def_ro("model_ladder", &CodeScanResult::model_ladder)
        .def_ro("focal_codons", &CodeScanResult::focal_codons)
        .def_ro("null_controls", &CodeScanResult::null_controls)
        .def_ro("site_audits", &CodeScanResult::site_audits)
        .def_ro("terminal_boundary_audit", &CodeScanResult::terminal_boundary_audit)
        .def("to_v3_json_str", [](const CodeScanResult& r) { return r.to_v3_json().dump(2); }, nb::call_guard<nb::gil_scoped_release>());

    m.def("run_code_scan",
          [](const std::string& alignment_path, const Tree& tree, const CodeScanSettings& settings) {
              auto aln = Codon64Alignment::from_file(alignment_path);
              return CodeScanAnalyzer::run(aln, tree, settings, alignment_path);
          },
          "alignment_path"_a, "tree"_a, "settings"_a = CodeScanSettings{},
          nb::call_guard<nb::gil_scoped_release>());

    // Dual-Frame vs Cis-RNA 64-codon adjudicator
    nb::class_<DualFrameSettings>(m, "DualFrameSettings")
        .def(nb::init<>())
        .def_rw("base_code", &DualFrameSettings::base_code)
        .def_rw("window_spec", &DualFrameSettings::window_spec)
        .def_rw("frames", &DualFrameSettings::frames)
        .def_rw("include_antisense", &DualFrameSettings::include_antisense)
        .def_rw("min_orf_codons", &DualFrameSettings::min_orf_codons)
        .def_rw("min_island_codons", &DualFrameSettings::min_island_codons)
        .def_rw("stop_penalty", &DualFrameSettings::stop_penalty)
        .def_rw("auto_discover_windows", &DualFrameSettings::auto_discover_windows)
        .def_rw("quiet", &DualFrameSettings::quiet);

    nb::class_<DualFrameFrameFit>(m, "DualFrameFrameFit")
        .def(nb::init<>())
        .def_ro("frame", &DualFrameFrameFit::frame)
        .def_ro("alt_stop_free_fraction", &DualFrameFrameFit::alt_stop_free_fraction)
        .def_ro("ll_stopfree", &DualFrameFrameFit::ll_stopfree)
        .def_ro("ll_dual", &DualFrameFrameFit::ll_dual)
        .def_ro("omega_alt", &DualFrameFrameFit::omega_alt)
        .def_ro("lrt_dual_vs_stopfree", &DualFrameFrameFit::lrt_dual_vs_stopfree)
        .def_ro("p_dual_vs_stopfree", &DualFrameFrameFit::p_dual_vs_stopfree)
        .def_ro("lrt_dual_vs_f0", &DualFrameFrameFit::lrt_dual_vs_f0)
        .def_ro("delta_ll_dual_minus_rna", &DualFrameFrameFit::delta_ll_dual_minus_rna)
        .def_ro("delta_aicc_rna_minus_dual", &DualFrameFrameFit::delta_aicc_rna_minus_dual)
        .def_ro("dll_odd_dual_minus_rna", &DualFrameFrameFit::dll_odd_dual_minus_rna)
        .def_ro("dll_even_dual_minus_rna", &DualFrameFrameFit::dll_even_dual_minus_rna)
        .def_ro("db_max_error", &DualFrameFrameFit::db_max_error);

    nb::class_<DualFrameWindowResult>(m, "DualFrameWindowResult")
        .def(nb::init<>())
        .def_ro("start_codon_1based", &DualFrameWindowResult::start_codon_1based)
        .def_ro("end_codon_1based", &DualFrameWindowResult::end_codon_1based)
        .def_ro("num_codons", &DualFrameWindowResult::num_codons)
        .def_ro("source", &DualFrameWindowResult::source)
        .def_ro("ll_f0", &DualFrameWindowResult::ll_f0)
        .def_ro("ll_rna", &DualFrameWindowResult::ll_rna)
        .def_ro("rho_rna", &DualFrameWindowResult::rho_rna)
        .def_ro("lrt_rna_vs_f0", &DualFrameWindowResult::lrt_rna_vs_f0)
        .def_ro("p_rna_vs_f0", &DualFrameWindowResult::p_rna_vs_f0)
        .def_ro("best_alt_frame", &DualFrameWindowResult::best_alt_frame)
        .def_ro("omega_alt", &DualFrameWindowResult::omega_alt)
        .def_ro("alt_stop_free_fraction", &DualFrameWindowResult::alt_stop_free_fraction)
        .def_ro("ll_stopfree", &DualFrameWindowResult::ll_stopfree)
        .def_ro("ll_dual", &DualFrameWindowResult::ll_dual)
        .def_ro("lrt_dual_vs_stopfree", &DualFrameWindowResult::lrt_dual_vs_stopfree)
        .def_ro("p_dual_vs_stopfree", &DualFrameWindowResult::p_dual_vs_stopfree)
        .def_ro("dll_dual_minus_rna", &DualFrameWindowResult::dll_dual_minus_rna)
        .def_ro("delta_aicc_rna_minus_dual", &DualFrameWindowResult::delta_aicc_rna_minus_dual)
        .def_ro("dll_odd_dual_minus_rna", &DualFrameWindowResult::dll_odd_dual_minus_rna)
        .def_ro("dll_even_dual_minus_rna", &DualFrameWindowResult::dll_even_dual_minus_rna)
        .def_ro("call", &DualFrameWindowResult::call)
        .def_ro("frame_fits", &DualFrameWindowResult::frame_fits);

    nb::class_<DualFrameResult>(m, "DualFrameResult")
        .def(nb::init<>())
        .def_ro("num_taxa", &DualFrameResult::num_taxa)
        .def_ro("num_codons", &DualFrameResult::num_codons)
        .def_ro("frame0_global_omega", &DualFrameResult::frame0_global_omega)
        .def_ro("frame0_omega_classes", &DualFrameResult::frame0_omega_classes)
        .def_ro("frame0_omega_weights", &DualFrameResult::frame0_omega_weights)
        .def_ro("mu_mut_scale", &DualFrameResult::mu_mut_scale)
        .def_ro("max_db_error", &DualFrameResult::max_db_error)
        .def_ro("frames_tested", &DualFrameResult::frames_tested)
        .def_ro("windows", &DualFrameResult::windows)
        .def_ro("runtime_seconds", &DualFrameResult::runtime_seconds)
        .def("to_v3_json_str", [](const DualFrameResult& r) { return r.to_v3_json().dump(2); }, nb::call_guard<nb::gil_scoped_release>());

    m.def("run_dual_frame",
          [](const Alignment& aln, const Tree& tree, const DualFrameSettings& settings) {
              return DualFrameAnalyzer::run_from_alignment(aln, tree, settings);
          },
          "alignment"_a, "tree"_a, "settings"_a = DualFrameSettings{},
          nb::call_guard<nb::gil_scoped_release>());
}
