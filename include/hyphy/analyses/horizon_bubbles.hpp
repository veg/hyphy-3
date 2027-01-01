#pragma once

#include "hyphy/core/types.hpp"
#include "hyphy/core/genetic_code.hpp"
#include "hyphy/core/hierarchical_alignment.hpp"
#include "hyphy/core/stats.hpp"
#include "hyphy/core/json_output.hpp"
#include "nlohmann/json.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <limits>
#include <map>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace hyphy::analyses {

struct BubbleTaxonFeatures {
    size_t local_seq_idx = 0;
    std::string taxon_name;
    std::string extracted_seq; // translated AA for Protein/Codon; uppercase DNA for DNA/Hybrid

    size_t length_tokens = 0;
    // Protein / translated Codon features
    Scalar net_charge_raw = 0.0;
    Scalar net_charge_per_res = std::numeric_limits<Scalar>::quiet_NaN();
    Scalar mean_hydropathy = std::numeric_limits<Scalar>::quiet_NaN();
    Scalar aromatic_fraction = std::numeric_limits<Scalar>::quiet_NaN();
    Scalar gpc_disorder_fraction = std::numeric_limits<Scalar>::quiet_NaN();
    Scalar polar_fraction = std::numeric_limits<Scalar>::quiet_NaN();
    size_t n_glycan_sequons = 0;

    // DNA / Hybrid nucleotide features
    size_t length_nt = 0;
    Scalar gc_fraction = std::numeric_limits<Scalar>::quiet_NaN();
    Scalar purine_ag_fraction = std::numeric_limits<Scalar>::quiet_NaN();
    Scalar at_fraction = std::numeric_limits<Scalar>::quiet_NaN();
    size_t cpg_count = 0;
};

struct BubbleFeatureComparison {
    std::string feature;
    Scalar left_mean = 0.0;
    Scalar right_mean = 0.0;
    Scalar delta_mean = 0.0; // right_mean - left_mean
    Scalar hedges_g = std::numeric_limits<Scalar>::quiet_NaN();
    Scalar mann_whitney_p = 1.0;
};

struct BubbleComparisonResult {
    size_t bubble_index = 0;
    size_t tree_merge_step = 0;
    size_t split_node_id = 0;
    size_t left_node_id = 0;
    size_t right_node_id = 0;
    std::string split_node_label;
    std::string left_clade_label;
    std::string right_clade_label;
    size_t left_clade_size = 0;
    size_t right_clade_size = 0;
    size_t left_col_span = 0;
    size_t right_col_span = 0;
    bool is_nucleotide = false;
    std::string dominant_biophys_class;
    Scalar macro_biophys_gain_nats = 0.0;
    Scalar squint_delta_hydropathy = 0.0;
    Scalar squint_delta_charge = 0.0;

    std::vector<BubbleTaxonFeatures> left_taxa;
    std::vector<BubbleTaxonFeatures> right_taxa;
    std::vector<BubbleFeatureComparison> feature_tests;
};

class HorizonBubbleAnalyzer {
public:
    static inline Scalar kyte_doolittle(char aa) {
        switch (aa) {
            case 'A': return  1.8;
            case 'C': return  2.5;
            case 'D': return -3.5;
            case 'E': return -3.5;
            case 'F': return  2.8;
            case 'G': return -0.4;
            case 'H': return -3.2;
            case 'I': return  4.5;
            case 'K': return -3.9;
            case 'L': return  3.8;
            case 'M': return  1.9;
            case 'N': return -3.5;
            case 'P': return -1.6;
            case 'Q': return -3.5;
            case 'R': return -4.5;
            case 'S': return -0.8;
            case 'T': return -0.7;
            case 'V': return  4.2;
            case 'W': return -0.9;
            case 'Y': return -1.3;
            default:  return std::numeric_limits<Scalar>::quiet_NaN();
        }
    }

    static std::string translate_codon_slice(
        const std::string& nt_slice,
        const core::GeneticCode& gcode
    ) {
        std::string aa;
        const size_t n_cod = nt_slice.size() / 3;
        aa.reserve(n_cod);
        for (size_t c = 0; c < n_cod; ++c) {
            const char c0 = nt_slice[c * 3];
            const char c1 = nt_slice[c * 3 + 1];
            const char c2 = nt_slice[c * 3 + 2];
            if (c + 1 == n_cod && gcode.is_stop_triplet(c0, c1, c2)) {
                // Stop only on terminal stop ambiguity (Spec §3.5)
                break;
            }
            const int8_t sc = gcode.triplet_to_sense(c0, c1, c2);
            if (sc >= 0 && static_cast<size_t>(sc) < gcode.sense_codon_aa.size()) {
                aa.push_back(gcode.sense_codon_aa[static_cast<size_t>(sc)]);
            } else if (gcode.is_stop_triplet(c0, c1, c2)) {
                aa.push_back('*');
            } else {
                aa.push_back('X');
            }
        }
        return aa;
    }

    static void score_amino_acid_features(const std::string& aa_raw, BubbleTaxonFeatures& out) {
        std::string aa;
        aa.reserve(aa_raw.size());
        for (char c : aa_raw) {
            char uc = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
            if (uc != '-' && uc != '.' && uc != '*') {
                aa.push_back(uc);
            }
        }
        out.extracted_seq = aa;
        out.length_tokens = aa.size();

        Scalar charge = 0.0;
        Scalar kd_sum = 0.0;
        size_t kd_cnt = 0;
        size_t arom_cnt = 0;
        size_t gpc_cnt = 0;
        size_t polar_cnt = 0;
        size_t valid_res = 0;

        for (char c : aa) {
            const Scalar kd = kyte_doolittle(c);
            if (!std::isfinite(kd)) {
                continue; // Exclude 'X' / unknown residues from biophysical denominators
            }
            ++valid_res;
            kd_sum += kd;
            ++kd_cnt;
            if (c == 'K' || c == 'R') charge += 1.0;
            else if (c == 'D' || c == 'E') charge -= 1.0;
            if (c == 'F' || c == 'W' || c == 'Y') ++arom_cnt;
            if (c == 'G' || c == 'P' || c == 'C') ++gpc_cnt;
            if (c == 'S' || c == 'T' || c == 'N' || c == 'Q') ++polar_cnt;
        }

        out.net_charge_raw = charge;
        if (valid_res > 0) {
            const Scalar denom = static_cast<Scalar>(valid_res);
            out.net_charge_per_res = charge / denom;
            out.mean_hydropathy = kd_sum / static_cast<Scalar>(kd_cnt);
            out.aromatic_fraction = static_cast<Scalar>(arom_cnt) / denom;
            out.gpc_disorder_fraction = static_cast<Scalar>(gpc_cnt) / denom;
            out.polar_fraction = static_cast<Scalar>(polar_cnt) / denom;
        } else {
            const Scalar nan_v = std::numeric_limits<Scalar>::quiet_NaN();
            out.net_charge_per_res = nan_v;
            out.mean_hydropathy = nan_v;
            out.aromatic_fraction = nan_v;
            out.gpc_disorder_fraction = nan_v;
            out.polar_fraction = nan_v;
        }

        size_t seq_cnt = 0;
        if (aa.size() >= 3) {
            for (size_t i = 0; i + 2 < aa.size(); ++i) {
                if (aa[i] == 'N' && aa[i + 1] != 'P' && aa[i + 1] != 'X' &&
                    (aa[i + 2] == 'S' || aa[i + 2] == 'T')) {
                    ++seq_cnt;
                }
            }
        }
        out.n_glycan_sequons = seq_cnt;
    }

    static void score_nucleotide_features(const std::string& nt_raw, BubbleTaxonFeatures& out) {
        std::string nt;
        nt.reserve(nt_raw.size());
        for (char c : nt_raw) {
            char uc = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
            if (uc == 'U') uc = 'T';
            if (uc != '-' && uc != '.') {
                nt.push_back(uc);
            }
        }
        out.extracted_seq = nt;
        out.length_tokens = nt.size();
        out.length_nt = nt.size();

        size_t acgt = 0, gc = 0, ag = 0, at = 0, cpg = 0;
        for (size_t i = 0; i < nt.size(); ++i) {
            char c = nt[i];
            if (c == 'A' || c == 'C' || c == 'G' || c == 'T') {
                ++acgt;
                if (c == 'G' || c == 'C') ++gc;
                if (c == 'A' || c == 'G') ++ag;
                if (c == 'A' || c == 'T') ++at;
            }
            if (i + 1 < nt.size() && c == 'C' && nt[i + 1] == 'G') {
                ++cpg;
            }
        }
        if (acgt > 0) {
            const Scalar denom = static_cast<Scalar>(acgt);
            out.gc_fraction = static_cast<Scalar>(gc) / denom;
            out.purine_ag_fraction = static_cast<Scalar>(ag) / denom;
            out.at_fraction = static_cast<Scalar>(at) / denom;
        } else {
            const Scalar nan_v = std::numeric_limits<Scalar>::quiet_NaN();
            out.gc_fraction = nan_v;
            out.purine_ag_fraction = nan_v;
            out.at_fraction = nan_v;
        }
        out.cpg_count = cpg;
    }

    static std::vector<BubbleComparisonResult> analyze(
        const std::vector<core::HorizonBubbleRecord>& bubbles,
        const std::vector<core::HierarchicalSeq>& component_seqs,
        const std::vector<core::SquintTreeNode>& tree_nodes,
        core::SquintMode mode,
        bool mito_tga_trp = false,
        const core::GeneticCode* custom_gcode = nullptr
    ) {
        std::vector<BubbleComparisonResult> results;
        if (bubbles.empty() || component_seqs.empty()) {
            return results;
        }

        std::shared_ptr<const core::GeneticCode> owned_gcode;
        const core::GeneticCode* eff_gcode = custom_gcode;
        if (!eff_gcode) {
            owned_gcode = mito_tga_trp
                ? core::GeneticCodeRegistry::instance().get("Mold-Protozoan-mtDNA")
                : core::GeneticCode::universal();
            eff_gcode = owned_gcode.get();
        }

        std::unordered_map<size_t, const core::HierarchicalSeq*> seq_by_local;
        seq_by_local.reserve(component_seqs.size());
        for (const auto& s : component_seqs) {
            seq_by_local[s.local_seq_idx] = &s;
        }

        std::unordered_map<size_t, std::string> node_labels;
        node_labels.reserve(tree_nodes.size());
        for (const auto& nd : tree_nodes) {
            node_labels[nd.node_id] = nd.label;
        }
        auto get_node_label = [&](size_t nid) -> std::string {
            auto it = node_labels.find(nid);
            if (it != node_labels.end() && !it->second.empty()) return it->second;
            return "node_" + std::to_string(nid);
        };

        const size_t step = core::squint_token_step(mode);
        const bool is_nt_mode = (mode == core::SquintMode::Dna || mode == core::SquintMode::Hybrid);

        auto extract_clade_taxa = [&](const std::vector<core::SeqTokenInterval>& ivs) {
            // Preserve first-appearance order of local_seq_idx, concatenating multiple intervals if any
            std::vector<size_t> order;
            std::unordered_map<size_t, std::string> raw_by_local;
            for (const auto& iv : ivs) {
                auto sit = seq_by_local.find(iv.local_seq_idx);
                if (sit == seq_by_local.end()) continue;
                const auto* sq = sit->second;
                if (raw_by_local.find(iv.local_seq_idx) == raw_by_local.end()) {
                    order.push_back(iv.local_seq_idx);
                }
                const size_t b0 = std::min(iv.start_token * step, sq->raw_seq.size());
                const size_t blen = std::min(iv.len_tokens * step, sq->raw_seq.size() - b0);
                raw_by_local[iv.local_seq_idx].append(sq->raw_seq, b0, blen);
            }

            std::vector<BubbleTaxonFeatures> out;
            out.reserve(order.size());
            for (size_t loc : order) {
                BubbleTaxonFeatures feat;
                feat.local_seq_idx = loc;
                feat.taxon_name = seq_by_local[loc]->name;
                const std::string& raw_slice = raw_by_local[loc];
                if (is_nt_mode) {
                    score_nucleotide_features(raw_slice, feat);
                } else if (mode == core::SquintMode::Codon) {
                    std::string aa = translate_codon_slice(raw_slice, *eff_gcode);
                    score_amino_acid_features(aa, feat);
                } else {
                    score_amino_acid_features(raw_slice, feat);
                }
                out.push_back(std::move(feat));
            }
            return out;
        };

        auto mean_of = [](const std::vector<Scalar>& v) -> Scalar {
            if (v.empty()) return std::numeric_limits<Scalar>::quiet_NaN();
            Scalar s = 0.0;
            for (Scalar x : v) s += x;
            return s / static_cast<Scalar>(v.size());
        };

        auto compare_feature = [&](
            const std::string& name,
            const std::vector<Scalar>& left_vals,
            const std::vector<Scalar>& right_vals
        ) -> BubbleFeatureComparison {
            BubbleFeatureComparison cmp;
            cmp.feature = name;
            cmp.left_mean = mean_of(left_vals);
            cmp.right_mean = mean_of(right_vals);
            cmp.delta_mean = cmp.right_mean - cmp.left_mean;
            cmp.hedges_g = core::stats::hedges_g(right_vals, left_vals);
            cmp.mann_whitney_p = core::stats::mann_whitney_u_two_sided_p(left_vals, right_vals);
            return cmp;
        };

        results.reserve(bubbles.size());
        for (size_t bi = 0; bi < bubbles.size(); ++bi) {
            const auto& hb = bubbles[bi];
            BubbleComparisonResult r;
            r.bubble_index = bi;
            r.tree_merge_step = hb.tree_merge_step;
            r.split_node_id = hb.split_node_id;
            r.left_node_id = hb.left_node_id;
            r.right_node_id = hb.right_node_id;
            r.split_node_label = get_node_label(hb.split_node_id);
            r.left_clade_label = get_node_label(hb.left_node_id);
            r.right_clade_label = get_node_label(hb.right_node_id);
            r.left_clade_size = hb.left_clade_size;
            r.right_clade_size = hb.right_clade_size;
            r.left_col_span = hb.left_col_span;
            r.right_col_span = hb.right_col_span;
            r.is_nucleotide = is_nt_mode;
            r.dominant_biophys_class = hb.dominant_biophys_class;
            r.macro_biophys_gain_nats = hb.macro_biophys_gain_nats;
            r.squint_delta_hydropathy = hb.delta_hydropathy;
            r.squint_delta_charge = hb.delta_charge;

            r.left_taxa = extract_clade_taxa(hb.left_intervals);
            r.right_taxa = extract_clade_taxa(hb.right_intervals);

            auto extract_vec = [&](auto fn) {
                std::vector<Scalar> lv, rv;
                lv.reserve(r.left_taxa.size());
                rv.reserve(r.right_taxa.size());
                for (const auto& t : r.left_taxa) {
                    const Scalar v = fn(t);
                    if (std::isfinite(v)) lv.push_back(v);
                }
                for (const auto& t : r.right_taxa) {
                    const Scalar v = fn(t);
                    if (std::isfinite(v)) rv.push_back(v);
                }
                return std::make_pair(std::move(lv), std::move(rv));
            };

            if (is_nt_mode) {
                auto [l_len, r_len] = extract_vec([](const auto& t) { return static_cast<Scalar>(t.length_nt); });
                auto [l_gc, r_gc] = extract_vec([](const auto& t) { return t.gc_fraction; });
                auto [l_ag, r_ag] = extract_vec([](const auto& t) { return t.purine_ag_fraction; });
                auto [l_at, r_at] = extract_vec([](const auto& t) { return t.at_fraction; });
                auto [l_cpg, r_cpg] = extract_vec([](const auto& t) { return static_cast<Scalar>(t.cpg_count); });
                r.feature_tests.push_back(compare_feature("length_nt", l_len, r_len));
                r.feature_tests.push_back(compare_feature("gc_fraction", l_gc, r_gc));
                r.feature_tests.push_back(compare_feature("purine_ag_fraction", l_ag, r_ag));
                r.feature_tests.push_back(compare_feature("at_fraction", l_at, r_at));
                r.feature_tests.push_back(compare_feature("cpg_count", l_cpg, r_cpg));
            } else {
                auto [l_len, r_len] = extract_vec([](const auto& t) { return static_cast<Scalar>(t.length_tokens); });
                auto [l_chg_raw, r_chg_raw] = extract_vec([](const auto& t) { return t.net_charge_raw; });
                auto [l_chg, r_chg] = extract_vec([](const auto& t) { return t.net_charge_per_res; });
                auto [l_hyd, r_hyd] = extract_vec([](const auto& t) { return t.mean_hydropathy; });
                auto [l_aro, r_aro] = extract_vec([](const auto& t) { return t.aromatic_fraction; });
                auto [l_gpc, r_gpc] = extract_vec([](const auto& t) { return t.gpc_disorder_fraction; });
                auto [l_pol, r_pol] = extract_vec([](const auto& t) { return t.polar_fraction; });
                auto [l_gly, r_gly] = extract_vec([](const auto& t) { return static_cast<Scalar>(t.n_glycan_sequons); });

                r.feature_tests.push_back(compare_feature("length_tokens", l_len, r_len));
                r.feature_tests.push_back(compare_feature("net_charge_raw", l_chg_raw, r_chg_raw));
                r.feature_tests.push_back(compare_feature("net_charge_per_res", l_chg, r_chg));
                r.feature_tests.push_back(compare_feature("mean_hydropathy", l_hyd, r_hyd));
                r.feature_tests.push_back(compare_feature("aromatic_fraction", l_aro, r_aro));
                r.feature_tests.push_back(compare_feature("gpc_disorder_fraction", l_gpc, r_gpc));
                r.feature_tests.push_back(compare_feature("polar_fraction", l_pol, r_pol));
                r.feature_tests.push_back(compare_feature("n_glycan_sequons", l_gly, r_gly));
            }

            results.push_back(std::move(r));
        }
        return results;
    }

    static std::vector<BubbleComparisonResult> analyze(
        const core::HierarchicalComponentMeta& meta,
        const core::GeneticCode* custom_gcode = nullptr
    ) {
        return analyze(meta.horizon_bubbles, meta.component_seqs, meta.tree_nodes,
                       meta.mode, meta.mito_tga_trp, custom_gcode);
    }

    static std::vector<BubbleComparisonResult> analyze(
        const core::HierarchicalArchive& arch,
        size_t comp_idx,
        const core::GeneticCode* custom_gcode = nullptr
    ) {
        if (comp_idx >= arch.components.size()) {
            throw std::runtime_error("Component index out of range in HorizonBubbleAnalyzer.");
        }
        const auto& comp = arch.components[comp_idx];
        auto sid_map = arch.build_seq_id_index_map();
        std::vector<core::HierarchicalSeq> cseqs;
        cseqs.reserve(comp.seq_ids.size());
        for (size_t sid : comp.seq_ids) {
            cseqs.push_back(arch.seqs[sid_map.at(sid)]);
        }
        return analyze(comp.horizon_bubbles, cseqs, comp.tree_nodes,
                       arch.mode, arch.mito_tga_trp, custom_gcode);
    }

    static nlohmann::json to_json(const std::vector<BubbleComparisonResult>& results) {
        nlohmann::json arr = nlohmann::json::array();
        for (const auto& r : results) {
            nlohmann::json tests_j = nlohmann::json::object();
            for (const auto& ft : r.feature_tests) {
                tests_j[ft.feature] = {
                    {"left_mean", core::finite_or_null(ft.left_mean)},
                    {"right_mean", core::finite_or_null(ft.right_mean)},
                    {"delta_mean", core::finite_or_null(ft.delta_mean)},
                    {"hedges_g", core::finite_or_null(ft.hedges_g)},
                    {"mann_whitney_p", core::finite_or_null(ft.mann_whitney_p)}
                };
            }
            auto taxa_to_json = [&](const std::vector<BubbleTaxonFeatures>& vec) {
                nlohmann::json tarr = nlohmann::json::array();
                for (const auto& t : vec) {
                    nlohmann::json tj{
                        {"local_seq_idx", t.local_seq_idx},
                        {"taxon", t.taxon_name},
                        {"sequence", t.extracted_seq},
                        {"length_tokens", t.length_tokens}
                    };
                    if (r.is_nucleotide) {
                        tj["gc_fraction"] = core::finite_or_null(t.gc_fraction);
                        tj["purine_ag_fraction"] = core::finite_or_null(t.purine_ag_fraction);
                        tj["at_fraction"] = core::finite_or_null(t.at_fraction);
                        tj["cpg_count"] = t.cpg_count;
                    } else {
                        tj["net_charge_raw"] = core::finite_or_null(t.net_charge_raw);
                        tj["net_charge_per_res"] = core::finite_or_null(t.net_charge_per_res);
                        tj["mean_hydropathy"] = core::finite_or_null(t.mean_hydropathy);
                        tj["aromatic_fraction"] = core::finite_or_null(t.aromatic_fraction);
                        tj["gpc_disorder_fraction"] = core::finite_or_null(t.gpc_disorder_fraction);
                        tj["polar_fraction"] = core::finite_or_null(t.polar_fraction);
                        tj["n_glycan_sequons"] = t.n_glycan_sequons;
                    }
                    tarr.push_back(std::move(tj));
                }
                return tarr;
            };

            nlohmann::json obj{
                {"bubble_index", r.bubble_index},
                {"tree_merge_step", r.tree_merge_step},
                {"split_node_id", r.split_node_id},
                {"split_node_label", r.split_node_label},
                {"left_node_id", r.left_node_id},
                {"left_clade_label", r.left_clade_label},
                {"left_clade_size", r.left_clade_size},
                {"left_col_span", r.left_col_span},
                {"right_node_id", r.right_node_id},
                {"right_clade_label", r.right_clade_label},
                {"right_clade_size", r.right_clade_size},
                {"right_col_span", r.right_col_span},
                {"dominant_biophys_class", r.dominant_biophys_class},
                {"macro_biophys_gain_nats", core::finite_or_null(r.macro_biophys_gain_nats)},
                {"squint_delta_hydropathy", core::finite_or_null(r.squint_delta_hydropathy)},
                {"squint_delta_charge", core::finite_or_null(r.squint_delta_charge)},
                {"feature_tests", std::move(tests_j)},
                {"left_taxa", taxa_to_json(r.left_taxa)},
                {"right_taxa", taxa_to_json(r.right_taxa)}
            };
            arr.push_back(std::move(obj));
        }
        return arr;
    }

    static nlohmann::json build_hierarchical_json_block(
        const core::HierarchicalComponentMeta& meta,
        bool include_bubbles,
        const core::GeneticCode* gcode,
        const nlohmann::json* precomputed_bubbles = nullptr,
        const nlohmann::json* clade_partition_results = nullptr
    ) {
        nlohmann::json parts_arr = nlohmann::json::array();
        for (const auto& pr : meta.partitions_summary) {
            parts_arr.push_back(core::partition_record_to_json(pr));
        }
        nlohmann::json bub_arr = nlohmann::json::array();
        if (include_bubbles) {
            if (precomputed_bubbles != nullptr && precomputed_bubbles->is_array()) {
                bub_arr = *precomputed_bubbles;
            } else if (!meta.bubble_analyses.empty() && meta.bubble_analyses.is_array()) {
                bub_arr = meta.bubble_analyses;
            } else if (!meta.horizon_bubbles.empty()) {
                bub_arr = to_json(analyze(meta, gcode));
            }
        }
        nlohmann::json hblock{
            {"format_version", static_cast<int>(meta.format_version)},
            {"mode", core::squint_mode_to_str(meta.mode)},
            {"mito_tga_trp", meta.mito_tga_trp},
            {"components_total", static_cast<int>(meta.components_total)},
            {"active_component_id", static_cast<int>(meta.component_id)},
            {"num_columns", static_cast<int>(meta.num_columns)},
            {"num_global_fine_cols", static_cast<int>(meta.num_global_fine_cols)},
            {"num_clade_local_cols", static_cast<int>(meta.num_clade_local_cols)},
            {"num_lineage_private_cols", static_cast<int>(meta.num_lineage_private_cols)},
            {"mean_core_posterior", core::finite_or_null(meta.mean_core_posterior)},
            {"frameshifts_repaired", core::frameshifts_to_json(meta.frameshifts_repaired)},
            {"partitions_summary", std::move(parts_arr)},
            {"horizon_bubbles", std::move(bub_arr)}
        };
        if (clade_partition_results != nullptr && !clade_partition_results->empty()) {
            hblock["clade_partition_results"] = *clade_partition_results;
        }
        return hblock;
    }
};

} // namespace hyphy::analyses
