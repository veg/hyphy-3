#include "hyphy/core/cli_common.hpp"
#include "hyphy/core/hierarchical_alignment.hpp"
#include "hyphy/analyses/characterize.hpp"
#include "hyphy/analyses/code_scan.hpp"
#include "hyphy/analyses/dual_frame.hpp"
#include "hyphy/analyses/epistatic_landscape.hpp"
#include "hyphy/analyses/tree_engine.hpp"
#include "hyphy/analyses/joint_align.hpp"

#include <algorithm>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace hyphy::core {

bool load_codon_dataset(
    const CommonCLIOptions& opts,
    LoadedCodonDataset& out,
    bool capture_ohmic_net,
    bool allow_fallback_code,
    std::shared_ptr<const HierarchicalArchive>* out_archive,
    size_t* out_active_comp_idx
) {
    if (out_archive) *out_archive = nullptr;
    if (out_active_comp_idx) *out_active_comp_idx = 0;

    try {
        out.gcode = GeneticCode::from_name(opts.code_name);
    } catch (const std::exception& e) {
        if (allow_fallback_code) {
            std::cerr << Console::warning("Warning: Unknown genetic code '" + opts.code_name + "', using Universal.\n");
            out.gcode = GeneticCode::universal();
        } else {
            std::cerr << Console::danger("Error resolving genetic code '") << opts.code_name << "': " << e.what() << "\n";
            return false;
        }
    }

    std::vector<std::pair<std::string, std::vector<std::string>>> label_groups;
    try {
        (void)Tree::normalize_internal_label_mode(opts.internal_nodes_mode);
        if (!opts.label_map_file.empty()) {
            label_groups = Tree::parse_label_map_file(opts.label_map_file);
        }
    } catch (const std::exception& e) {
        std::cerr << Console::danger("Error loading branch labels: ") << e.what() << "\n";
        return false;
    }

    bool built_from_unaligned = false;
    bool is_hierarchical = false;
    if (!opts.force_unaligned) {
        try {
            bool is_hdb = is_hierarchical_hdb_filepath(opts.alignment_file);
            bool is_hnex = false;
            std::string preloaded_raw;
            if (!is_hdb) {
                std::ifstream ifs(opts.alignment_file);
                if (ifs.is_open()) {
                    std::ostringstream ss;
                    ss << ifs.rdbuf();
                    preloaded_raw = ss.str();
                    is_hnex = is_hierarchical_hnex_content(preloaded_raw);
                }
            }
            if (is_hdb || is_hnex) {
                is_hierarchical = true;
                auto arch = std::make_shared<HierarchicalArchive>(
                    is_hdb
                        ? HierarchicalArchive::from_hdb_file(opts.alignment_file, opts.component_id, opts.squint_region)
                        : HierarchicalArchive::from_hnex_str(preloaded_raw)
                );
                if (arch->components.empty()) {
                    throw std::runtime_error("Hierarchical archive contains no homologous components.");
                }
                size_t comp_idx = 0;
                if (opts.component_id >= 0) {
                    bool found = false;
                    for (size_t i = 0; i < arch->components.size(); ++i) {
                        if (arch->components[i].comp_id == static_cast<size_t>(opts.component_id)) {
                            comp_idx = i;
                            found = true;
                            break;
                        }
                    }
                    if (!found) {
                        throw std::runtime_error("Requested --component " + std::to_string(opts.component_id) +
                                                 " was not found in hierarchical archive.");
                    }
                } else {
                    for (size_t i = 0; i < arch->components.size(); ++i) {
                        if (arch->components[i].seq_ids.size() >= 3) {
                            comp_idx = i;
                            break;
                        }
                    }
                }

                MaterializeOptions mopts;
                mopts.component_id = opts.component_id;
                mopts.scale_filter = parse_squint_scale_filter(opts.squint_scale);
                mopts.clade_label = opts.squint_clade;
                mopts.region_spec = opts.squint_region;
                mopts.min_posterior = opts.min_posterior;
                mopts.coding_blocks_only = opts.coding_blocks_only;
                mopts.weight_homology = opts.weight_homology;
                mopts.allow_auto_mito_code = !opts.code_explicitly_set;

                out.aln = arch->materialize_component(
                    comp_idx, mopts, opts.code_explicitly_set ? out.gcode : nullptr
                );
                if (out.aln.code) {
                    out.gcode = out.aln.code;
                }
                if (out_archive) *out_archive = arch;
                if (out_active_comp_idx) *out_active_comp_idx = comp_idx;
            } else {
                out.aln = Alignment::load(opts.alignment_file, out.gcode);
                if (opts.weight_homology) {
                    out.aln.apply_homology_weights(true);
                }
            }
        } catch (const std::exception& e) {
            std::string err = e.what();
            if (!is_hierarchical && opts.auto_align &&
                (err.find("unequal lengths") != std::string::npos ||
                 err.find("length mismatch") != std::string::npos ||
                 err.find("multiple of 3") != std::string::npos)) {
                built_from_unaligned = true;
            } else {
                std::cerr << Console::danger("Error loading alignment: ") << err << "\n";
                return false;
            }
        }
    } else {
        built_from_unaligned = true;
    }

    auto finalize_loaded_tree = [&](Tree& tr) {
        if (!label_groups.empty()) {
            tr.apply_label_map(label_groups, opts.internal_nodes_mode, opts.label_map_file);
        }
        if (!opts.out_tree_file.empty()) {
            write_file_or_throw(opts.out_tree_file, tr.to_newick(true) + "\n");
        }
    };

    if (built_from_unaligned) {
        try {
            auto unaligned_seqs = analyses::JointAlignEngine::load_unaligned_fasta(opts.alignment_file, out.gcode);
            if (unaligned_seqs.size() < 2) {
                throw std::runtime_error("Need at least 2 homologous sequences for de novo joint alignment.");
            }
            size_t min_c = 999999, max_c = 0;
            for (const auto& s : unaligned_seqs) {
                size_t cl = s.raw_seq.size() / 3;
                min_c = std::min(min_c, cl);
                max_c = std::max(max_c, cl);
            }
            if (!opts.quiet) {
                std::cout << Console::info("ℹ") << " "
                          << Console::bold("Unaligned homologous CDS detected (")
                          << unaligned_seqs.size() << " taxa, " << min_c << ".." << max_c
                          << " codons) — running De Novo Ohmic Co-Inference (MSA + Phylogeny + POA)...\n";
            }
            analyses::JointAlignSettings js;
            js.quiet = opts.quiet;
            js.keep_pseudogenes = opts.keep_pseudogenes;
            js.max_msa_expansion_ratio = opts.max_msa_expansion_ratio;
            js.min_homology_z = opts.min_homology_z;
            js.min_cohort_median_z = opts.min_cohort_median_z;
            js.min_edge_aa_identity = opts.min_edge_aa_identity;
            js.divergent_homology_mode = opts.divergent_homology_mode;
            js.run_marginalized_fel = false; // Only co-estimate the MAP alignment + coupled-SPR Ohmic tree + POA!
            analyses::JointAlignEngine jengine(js);
            auto [admitted_seqs, adm_report] = analyses::JointAlignEngine::triage_and_admit_unaligned_sequences(
                unaligned_seqs, out.gcode, js
            );
            auto [dn_aln, dn_tree] = analyses::JointAlignEngine::build_de_novo_codon_alignment_and_tree(
                admitted_seqs, out.gcode, js, &adm_report.admitted_dp_similarity
            );
            auto jres = jengine.run(dn_aln, dn_tree);

            if (!opts.out_poa_file.empty()) {
                write_file_or_throw(opts.out_poa_file, jres.poa_gfa);
            }
            if (!opts.out_stk_file.empty()) {
                write_file_or_throw(opts.out_stk_file, jres.stockholm_alignment);
            }
            if (!opts.out_enewick_file.empty()) {
                write_file_or_throw(opts.out_enewick_file, jres.extended_newick + "\n");
            }

            out.aln = std::move(jres.map_alignment);
            if (!opts.out_msa_file.empty()) {
                std::ostringstream msa_ss;
                for (const auto& s : out.aln.sequences) {
                    msa_ss << ">" << s.name << "\n" << s.raw_seq << "\n";
                }
                write_file_or_throw(opts.out_msa_file, msa_ss.str());
            }
            if (opts.tree_file.empty()) {
                out.tree = std::move(jres.optimized_tree);
                out.ohmic_net = std::move(jres.ohmic_network);
                LikelihoodEngine::reconcile_tree_leaf_names(out.tree, out.aln);
                finalize_loaded_tree(out.tree);
                out.tree_source = "De Novo Ohmic Circuit + MG94 Codon Transducer + Coupled SPR (" +
                                  std::to_string(out.aln.num_codons) + " codons, " +
                                  std::to_string(out.ohmic_net.bridges.size()) + " Wheatstone bridges)";
                return true;
            }
        } catch (const std::exception& e) {
            std::cerr << Console::danger("Error building de novo alignment & phylogeny from unaligned sequences: ")
                      << e.what() << "\n";
            return false;
        }
    }

    try {
        out.tree = analyses::TreeEngine::resolve_tree(
            out.aln, opts.tree_file, opts.use_ohmic, opts.use_hyphaeon,
            opts.embeddings_file, capture_ohmic_net ? &out.ohmic_net : nullptr, &out.tree_source
        );
        if (is_hierarchical && out.tree.num_leaves() > out.aln.num_taxa) {
            out.tree = out.tree.prune_to_leaves(out.aln.taxon_names, true);
        }
        LikelihoodEngine::reconcile_tree_leaf_names(out.tree, out.aln);
        finalize_loaded_tree(out.tree);
    } catch (const std::exception& e) {
        std::cerr << Console::danger("Error resolving phylogeny: ") << e.what() << "\n";
        return false;
    }

    return true;
}

Provenance build_cli_provenance(
    const CommonCLIOptions& opts,
    const std::string& cli_cmd,
    const std::string& start_iso,
    double wall_time_seconds,
    const std::map<std::string, std::string>& extra_args
) {
    Provenance prov;
    prov.invocation.cli_command = cli_cmd;
    prov.invocation.working_directory = Provenance::get_cwd();
    prov.invocation.arguments["alignment"] = opts.alignment_file;
    if (!opts.tree_file.empty()) prov.invocation.arguments["tree"] = opts.tree_file;
    prov.invocation.arguments["code"] = opts.code_name;
    if (!opts.branches.empty()) prov.invocation.arguments["branches"] = opts.branches;
    if (!opts.branch_regex.empty()) prov.invocation.arguments["branch_regex"] = opts.branch_regex;
    if (!opts.label_map_file.empty()) {
        prov.invocation.arguments["labels"] = opts.label_map_file;
        prov.invocation.arguments["internal_nodes"] = opts.internal_nodes_mode;
    }
    prov.invocation.arguments["pvalue_threshold"] = std::to_string(opts.pvalue_threshold);
    prov.invocation.arguments["full_model"] = opts.full_model ? "true" : "false";
    prov.invocation.arguments["json_format"] = (opts.json_format == JSONFormat::Legacy) ? "legacy" : "modern_v3";
    if (opts.component_id >= 0) prov.invocation.arguments["component"] = std::to_string(opts.component_id);
    if (opts.squint_scale != "all") prov.invocation.arguments["squint_scale"] = opts.squint_scale;
    if (!opts.squint_clade.empty()) prov.invocation.arguments["clade"] = opts.squint_clade;
    if (!opts.squint_region.empty()) prov.invocation.arguments["region"] = opts.squint_region;
    if (opts.min_posterior > 0.0) prov.invocation.arguments["min_posterior"] = std::to_string(opts.min_posterior);
    if (opts.coding_blocks_only) prov.invocation.arguments["coding_blocks"] = "true";
    if (opts.weight_homology) prov.invocation.arguments["weight_homology"] = "true";
    if (opts.nuisance_sharing != "shared") prov.invocation.arguments["nuisance_sharing"] = opts.nuisance_sharing;
    if (opts.partition_branches != "proportional") prov.invocation.arguments["partition_branches"] = opts.partition_branches;
    if (!opts.include_bubbles) prov.invocation.arguments["include_bubbles"] = "false";
    if (opts.esm_requested()) {
        prov.invocation.arguments["esm"] = "true";
        prov.invocation.arguments["esm_model"] = opts.esm_model;
        prov.invocation.arguments["esm_ref"] = opts.esm_ref_mode;
        prov.invocation.arguments["esm_device"] = opts.esm_device;
        if (!opts.site_priors_file.empty()) prov.invocation.arguments["site_priors"] = opts.site_priors_file;
        if (opts.esm_allow_download) prov.invocation.arguments["esm_download"] = "true";
        if (opts.esm_forbid_download) prov.invocation.arguments["no_esm_download"] = "true";
    }
    for (const auto& [k, v] : extra_args) {
        prov.invocation.arguments[k] = v;
    }

    if (!opts.site_priors_file.empty()) {
        size_t sp_sz = 0;
        std::string sp_hash = crypto::SHA256::hash_file(opts.site_priors_file, &sp_sz);
        if (!sp_hash.empty()) {
            prov.inputs["site_priors"] = {opts.site_priors_file, "hyphy3_site_priors_v1", sp_hash, sp_sz};
        }
    }

    if (!opts.alignment_file.empty()) {
        size_t aln_sz = 0;
        std::string aln_hash = crypto::SHA256::hash_file(opts.alignment_file, &aln_sz);
        if (!aln_hash.empty()) {
            prov.inputs["alignment"] = {opts.alignment_file, "FASTA/NEXUS", aln_hash, aln_sz};
        }
    }

    if (!opts.tree_file.empty() &&
        !analyses::TreeEngine::is_auto_tree_spec(opts.tree_file) &&
        !analyses::TreeEngine::is_ohmic_tree_spec(opts.tree_file)) {
        size_t tree_sz = 0;
        std::string tree_hash = crypto::SHA256::hash_file(opts.tree_file, &tree_sz);
        if (!tree_hash.empty()) {
            prov.inputs["tree"] = {opts.tree_file, "Newick", tree_hash, tree_sz};
        }
    }

    prov.execution.start_time = start_iso;
    prov.execution.end_time = Provenance::current_iso8601();
    prov.execution.wall_time_seconds = wall_time_seconds;
#ifdef _OPENMP
    prov.execution.cpu_threads = (opts.num_threads > 0) ? opts.num_threads : omp_get_max_threads();
#else
    prov.execution.cpu_threads = 1;
#endif
    prov.execution.hostname = Provenance::get_hostname();
    prov.execution.os = Provenance::detect_os();
    prov.execution.compiler = Provenance::detect_compiler();
    return prov;
}

std::string render_any_html_report(const std::string& json_text, const std::string& source_name) {
#ifdef HYPHY3_HAS_HTML_REPORT
    nlohmann::json j;
    try {
        j = nlohmann::json::parse(json_text);
    } catch (const std::exception& e) {
        throw std::runtime_error("Cannot create HTML report: input is not valid JSON (" + std::string(e.what()) + ")");
    }
    const std::string method = hyphy::report::detect_analysis(j);
    if (method == "characterize" || method == "walrus") {
        return hyphy::analyses::CharacterizeEngine::render_standalone_html_from_json_string(
            json_text, hyphy::report::detail::basename(source_name));
    }
    if (method == "hyphaeon-gen" || method == "hyphaeon_gen") {
        return hyphy::analyses::EpistaticLandscape::render_standalone_html_from_json_string(json_text);
    }
    if (method == "code-scan" || method == "code_scan") {
        return hyphy::analyses::CodeScanResult::render_standalone_html_from_json_string(json_text);
    }
    if (method == "dual-frame" || method == "dual_frame") {
        return hyphy::analyses::DualFrameResult::render_standalone_html_from_json_string(json_text);
    }
    return hyphy::report::render_html(json_text, source_name);
#else
    (void)json_text;
    (void)source_name;
    throw std::runtime_error("Cannot create HTML report: HTML reporting was not compiled into this binary.");
#endif
}

bool write_cli_json_and_html(
    const CommonCLIOptions& opts,
    const std::string& json_str
) {
    try {
        write_file_or_throw(
            opts.output_file,
            json_str + ((json_str.empty() || json_str.back() != '\n') ? "\n" : "")
        );
        if (!opts.quiet) {
            std::string fmt_desc = (opts.json_format == JSONFormat::Legacy)
                ? "Legacy Datamonkey JSON" : "Modern HyPhy v3.0 JSON";
            std::cout << Console::success("✔") << " " << Console::bold("Saved " + fmt_desc + " report to: ")
                      << Console::brand(opts.output_file) << "\n\n";
        }
    } catch (const std::exception& e) {
        std::cerr << Console::danger("Error writing JSON: ") << e.what() << "\n";
        return false;
    }

#ifdef HYPHY3_HAS_HTML_REPORT
    if (!opts.html_file.empty()) {
        try {
            const std::string html = render_any_html_report(json_str, opts.output_file);
            write_file_or_throw(opts.html_file, html);
            if (!opts.quiet) {
                std::cout << Console::success("✔") << " " << Console::bold("Saved HTML report to: ")
                          << Console::brand(opts.html_file) << "\n\n";
            }
        } catch (const std::exception& e) {
            std::cerr << Console::danger("Error writing HTML report: ") << e.what() << "\n";
            return false;
        }
    }
#endif
    return true;
}

bool write_cli_json_and_html(
    const CommonCLIOptions& opts,
    const nlohmann::json& j
) {
    return write_cli_json_and_html(opts, j.dump(2));
}

} // namespace hyphy::core
