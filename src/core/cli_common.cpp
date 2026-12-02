#include "hyphy/core/cli_common.hpp"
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
    bool allow_fallback_code
) {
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
    if (!opts.force_unaligned) {
        try {
            out.aln = Alignment::load(opts.alignment_file, out.gcode);
        } catch (const std::exception& e) {
            std::string err = e.what();
            if (opts.auto_align &&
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
    for (const auto& [k, v] : extra_args) {
        prov.invocation.arguments[k] = v;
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
            hyphy::report::write_html_report(opts.output_file, opts.html_file);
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
