#pragma once

#include "hyphy/core/types.hpp"
#include "hyphy/core/genetic_code.hpp"
#include "hyphy/core/nexus_utils.hpp"
#include <string>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <iostream>
#include <algorithm>
#include <cctype>
#include <memory>
#include <string_view>

namespace hyphy::core {

struct HierarchicalComponentMeta;

bool is_hierarchical_hdb_filepath(const std::string& filepath);
bool is_hierarchical_hnex_content(std::string_view raw);
class Alignment;
Alignment load_hierarchical_alignment_dispatch(
    const std::string& filepath,
    const std::string* preloaded_raw,
    std::shared_ptr<const GeneticCode> gcode,
    bool as_nucleotide,
    bool do_finalize
);

struct Sequence {
    std::string name;
    std::string raw_seq;
    std::vector<int8_t> codons; // sense codon indices (or -1 for gap/stop/ambiguous)
    std::vector<uint64_t> codon_masks; // resolved sense-codon bitmask for each codon site
};

struct SitePattern {
    std::vector<int8_t> states; // State per taxon (size = num_taxa)
    std::vector<uint64_t> ambiguous_masks; // Bitmask of compatible states when states[t] < 0
    size_t weight = 0;          // Number of alignment sites matching this pattern
    Scalar effective_weight = 0.0; // Optional homology-posterior-weighted pattern weight
    bool has_custom_weight = false;
    std::vector<size_t> sites;  // Original site indices
};

class Alignment {
public:
    std::vector<std::string> taxon_names;
    std::unordered_map<std::string, size_t> taxon_to_index;
    std::unordered_map<std::string, size_t> lower_taxon_to_index;
    std::unordered_map<std::string, std::string> header_branch_tags;
    std::vector<Sequence> sequences;

    // Parse trailing "{TAG}" or "_{TAG}" branch annotation from a FASTA sequence identifier.
    // Strips one trailing '_' before "{TAG}" when present and returns true iff a valid tag was found.
    static bool split_trailing_branch_tag(const std::string& raw_name, std::string& clean_name, std::string& tag) {
        if (raw_name.size() < 4 || raw_name.back() != '}') return false;
        size_t open = raw_name.rfind('{');
        if (open == std::string::npos || open == 0 || open + 2 >= raw_name.size()) return false;
        std::string cand_tag = raw_name.substr(open + 1, raw_name.size() - open - 2);
        for (char ch : cand_tag) {
            unsigned char uc = static_cast<unsigned char>(ch);
            if (!std::isalnum(uc) && ch != '_' && ch != '.' && ch != '-') return false;
        }
        std::string cand_clean = raw_name.substr(0, open);
        if (cand_clean.size() >= 2 && cand_clean.back() == '_') {
            cand_clean.pop_back();
        }
        if (cand_clean.empty()) return false;
        clean_name = std::move(cand_clean);
        tag = std::move(cand_tag);
        return true;
    }

    // Collision-safe normalization of trailing branch tags across a sequence vector.
    template <typename SeqVec>
    static bool normalize_trailing_branch_tags(
        SeqVec& seqs,
        std::unordered_map<std::string, std::string>& out_tags
    ) {
        bool any_tag = false;
        std::vector<std::string> new_names(seqs.size());
        std::vector<std::string> tags(seqs.size());
        for (size_t i = 0; i < seqs.size(); ++i) {
            std::string clean, tg;
            if (split_trailing_branch_tag(seqs[i].name, clean, tg)) {
                new_names[i] = std::move(clean);
                tags[i] = std::move(tg);
                any_tag = true;
            } else {
                new_names[i] = seqs[i].name;
            }
        }
        if (!any_tag) return false;
        std::unordered_set<std::string> seen;
        seen.reserve(seqs.size() * 2);
        for (const auto& nm : new_names) {
            if (!seen.insert(nm).second) return false;
        }
        for (size_t i = 0; i < seqs.size(); ++i) {
            if (!tags[i].empty()) {
                seqs[i].name = new_names[i];
                out_tags[new_names[i]] = tags[i];
                std::string low = new_names[i];
                std::transform(low.begin(), low.end(), low.begin(),
                               [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
                out_tags[low] = tags[i];
            }
        }
        return true;
    }
    size_t num_taxa = 0;
    size_t num_codons = 0;
    size_t num_nucleotides = 0;

    // Genetic code
    std::shared_ptr<const GeneticCode> code;

    // Embedded Newick tree if parsed from NEXUS
    std::string embedded_tree_newick;

    // Pattern compression
    std::vector<SitePattern> patterns;
    std::vector<size_t> site_to_pattern;

    // Base frequencies
    Vector4 nuc_frequencies = Vector4::Zero();

    // Positional base frequencies (for F3x4: 3 positions x 4 bases)
    Eigen::Matrix<Scalar, 3, 4> pos_nuc_frequencies = Eigen::Matrix<Scalar, 3, 4>::Zero();

    // Codon frequencies (sense codons)
    Vector codon_frequencies_f1x4;
    Vector codon_frequencies_f3x4;

    // Optional alignment quality & Partial Order Alignment (POA) metadata from JointAlignEngine / SQUINT
    std::vector<Scalar> site_homology_posteriors; // Posterior column confidence in [0, 1] per codon site
    std::vector<std::vector<Scalar>> taxon_site_posteriors; // [num_taxa][num_codons] per-residue homology posterior
    std::vector<size_t> site_partition_ids;       // Optional partition tag per site (empty => single partition)
    std::shared_ptr<const HierarchicalComponentMeta> hierarchical_meta;
    std::string poa_gfa;                          // GFAv1 Partial Order Alignment codon DAG representation

    bool has_soft_leaves_at_site(size_t c, Scalar thresh = 0.999999) const {
        if (taxon_site_posteriors.size() != num_taxa) return false;
        const int S_dim = code ? code->num_sense_codons : 61;
        const uint64_t all_sense = (S_dim >= 64) ? ~uint64_t(0) : ((uint64_t(1) << S_dim) - 1);
        for (size_t t = 0; t < num_taxa; ++t) {
            if (c >= taxon_site_posteriors[t].size() || c >= sequences[t].codons.size()) continue;
            const bool is_obs = (sequences[t].codons[c] >= 0) ||
                                (c < sequences[t].codon_masks.size() &&
                                 sequences[t].codon_masks[c] != 0 &&
                                 (sequences[t].codon_masks[c] & all_sense) != all_sense);
            if (is_obs && taxon_site_posteriors[t][c] < thresh) return true;
        }
        return false;
    }

    void extract_site_leaf_posteriors(size_t c, std::vector<Scalar>& out_pp) const {
        out_pp.assign(num_taxa, 1.0);
        if (taxon_site_posteriors.size() != num_taxa) return;
        for (size_t t = 0; t < num_taxa; ++t) {
            if (c < taxon_site_posteriors[t].size()) {
                Scalar p = taxon_site_posteriors[t][c];
                out_pp[t] = std::isfinite(p) ? std::clamp<Scalar>(p, 0.0, 1.0) : Scalar(1.0);
            }
        }
    }

    void apply_homology_weights(bool enabled) {
        if (!enabled || site_homology_posteriors.empty()) {
            for (auto& p : patterns) {
                p.effective_weight = static_cast<Scalar>(p.weight);
                p.has_custom_weight = false;
            }
            return;
        }
        for (auto& p : patterns) {
            if (p.sites.empty()) {
                p.effective_weight = static_cast<Scalar>(p.weight);
                p.has_custom_weight = false;
                continue;
            }
            Scalar w = 0.0;
            for (size_t s : p.sites) {
                Scalar ps = (s < site_homology_posteriors.size()) ? site_homology_posteriors[s] : 1.0;
                if (!std::isfinite(ps)) ps = 1.0;
                w += std::clamp<Scalar>(ps, 0.0, 1.0);
            }
            p.effective_weight = w;
            p.has_custom_weight = true;
        }
    }

    void set_custom_pos_nuc_frequencies(const Eigen::Matrix<Scalar, 3, 4>& raw_pos_freqs) {
        std::shared_ptr<const GeneticCode> gcode = code ? code : GeneticCode::universal();
        code = gcode;
        pos_nuc_frequencies = raw_pos_freqs;
        for (int pos = 0; pos < 3; ++pos) {
            for (int b = 0; b < 4; ++b) {
                if (!std::isfinite(pos_nuc_frequencies(pos, b)) || pos_nuc_frequencies(pos, b) < 1e-8) {
                    pos_nuc_frequencies(pos, b) = 1e-8;
                }
            }
            Scalar s = pos_nuc_frequencies.row(pos).sum();
            if (s > 0.0) pos_nuc_frequencies.row(pos) /= s;
        }
        nuc_frequencies = pos_nuc_frequencies.colwise().mean().transpose();
        Scalar ns = nuc_frequencies.sum();
        if (ns > 0.0) nuc_frequencies /= ns;

        const int S = gcode->num_sense_codons;
        codon_frequencies_f1x4.resize(S);
        codon_frequencies_f3x4.resize(S);
        Scalar sum_f1x4 = 0.0;
        for (int idx = 0; idx < S; ++idx) {
            const auto& codon = gcode->sense_codons[idx];
            int8_t n1 = char_to_nuc(codon[0]);
            int8_t n2 = char_to_nuc(codon[1]);
            int8_t n3 = char_to_nuc(codon[2]);
            codon_frequencies_f1x4(idx) = nuc_frequencies(n1) * nuc_frequencies(n2) * nuc_frequencies(n3);
            sum_f1x4 += codon_frequencies_f1x4(idx);
        }
        if (sum_f1x4 > 0.0) codon_frequencies_f1x4 /= sum_f1x4;

        Eigen::Matrix<Scalar, 3, 4> p_cur = pos_nuc_frequencies;
        for (int it = 0; it < 200; ++it) {
            Eigen::Matrix<Scalar, 3, 4> p_prev = p_cur;
            Scalar sum_cf3x4 = 0.0;
            for (int idx = 0; idx < S; ++idx) {
                const auto& codon = gcode->sense_codons[idx];
                int8_t n1 = char_to_nuc(codon[0]);
                int8_t n2 = char_to_nuc(codon[1]);
                int8_t n3 = char_to_nuc(codon[2]);
                codon_frequencies_f3x4(idx) = p_cur(0, n1) * p_cur(1, n2) * p_cur(2, n3);
                sum_cf3x4 += codon_frequencies_f3x4(idx);
            }
            if (sum_cf3x4 > 0.0) codon_frequencies_f3x4 /= sum_cf3x4;
            Eigen::Matrix<Scalar, 3, 4> q = Eigen::Matrix<Scalar, 3, 4>::Zero();
            for (int idx = 0; idx < S; ++idx) {
                const auto& codon = gcode->sense_codons[idx];
                int8_t n1 = char_to_nuc(codon[0]);
                int8_t n2 = char_to_nuc(codon[1]);
                int8_t n3 = char_to_nuc(codon[2]);
                q(0, n1) += codon_frequencies_f3x4(idx);
                q(1, n2) += codon_frequencies_f3x4(idx);
                q(2, n3) += codon_frequencies_f3x4(idx);
            }
            for (int pos = 0; pos < 3; ++pos) {
                for (int b = 0; b < 4; ++b) {
                    p_cur(pos, b) *= (pos_nuc_frequencies(pos, b) / std::max(q(pos, b), 1e-12));
                }
                Scalar s = p_cur.row(pos).sum();
                if (s > 0.0) p_cur.row(pos) /= s;
            }
            if ((p_cur - p_prev).cwiseAbs().maxCoeff() < 1e-14) break;
        }
        Scalar sum_cf3x4 = 0.0;
        for (int idx = 0; idx < S; ++idx) {
            const auto& codon = gcode->sense_codons[idx];
            int8_t n1 = char_to_nuc(codon[0]);
            int8_t n2 = char_to_nuc(codon[1]);
            int8_t n3 = char_to_nuc(codon[2]);
            codon_frequencies_f3x4(idx) = p_cur(0, n1) * p_cur(1, n2) * p_cur(2, n3);
            sum_cf3x4 += codon_frequencies_f3x4(idx);
        }
        if (sum_cf3x4 > 0.0) codon_frequencies_f3x4 /= sum_cf3x4;
        pos_nuc_frequencies = p_cur;
    }

    static std::string read_file_or_gzip(const std::string& filepath) {
        std::ifstream test_f(filepath, std::ios::binary);
        if (!test_f.is_open()) {
            throw std::runtime_error("Could not open alignment file: " + filepath);
        }
        unsigned char magic[2] = {0, 0};
        test_f.read(reinterpret_cast<char*>(magic), 2);
        bool is_gz = (magic[0] == 0x1f && magic[1] == 0x8b) ||
                     (filepath.size() >= 3 && filepath.substr(filepath.size() - 3) == ".gz");
        test_f.close();

        if (is_gz) {
#ifdef __EMSCRIPTEN__
            throw std::runtime_error("Gzipped alignment files (.gz) must be decompressed in the browser via DecompressionStream before passing to the WASM engine: " + filepath);
#else
            std::string escaped_path = "'";
            for (char c : filepath) {
                if (c == '\'') {
                    escaped_path += "'\\''";
                } else {
                    escaped_path += c;
                }
            }
            escaped_path += "'";
            std::string cmd = "gzip -dc " + escaped_path;
            FILE* pipe = popen(cmd.c_str(), "r");
            if (!pipe) {
                throw std::runtime_error("Failed to decompress gzip file: " + filepath);
            }
            std::string out;
            char buf[65536];
            size_t nread = 0;
            while ((nread = std::fread(buf, 1, sizeof(buf), pipe)) > 0) {
                out.append(buf, nread);
            }
            int pclose_status = pclose(pipe);
            if (pclose_status != 0) {
                throw std::runtime_error("Failed to decompress gzip file: " + filepath);
            }
            if (out.empty()) {
                throw std::runtime_error("Decompressed gzip alignment is empty: " + filepath);
            }
            return out;
#endif
        }

        std::ifstream file(filepath);
        std::stringstream buffer;
        buffer << file.rdbuf();
        return buffer.str();
    }

    static Alignment from_fasta(const std::string& filepath, std::shared_ptr<const GeneticCode> gcode = nullptr, bool as_nucleotide = false, bool do_finalize = true) {
        Alignment aln;
        std::string raw = normalize_line_endings(read_file_or_gzip(filepath));
        std::istringstream file(raw);

        std::string line;
        std::string current_name;
        std::string current_seq;

        while (std::getline(file, line)) {
            // Trim trailing \r or whitespace
            while (!line.empty() && (line.back() == '\r' || line.back() == ' ' || line.back() == '\t')) {
                line.pop_back();
            }
            if (line.empty()) continue;
            if (line[0] == '#' && current_name.empty() && current_seq.empty()) continue;

            if (line[0] == '>') {
                if (!current_name.empty()) {
                    aln.add_sequence(current_name, current_seq);
                    current_seq.clear();
                }
                current_name = line.substr(1);
                // Strip leading spaces, then parse quoted taxon name or first whitespace-delimited token
                auto first_non_ws = current_name.find_first_not_of(" \t");
                if (first_non_ws == std::string::npos) {
                    current_name = "unnamed";
                } else {
                    current_name = current_name.substr(first_non_ws);
                    if (current_name[0] == '\'' || current_name[0] == '"') {
                        size_t next_pos = 0;
                        current_name = detail::decode_quoted_token(current_name, 0, next_pos);
                        if (current_name.empty()) {
                            current_name = "unnamed";
                        }
                    } else {
                        auto first_space = current_name.find_first_of(" \t");
                        if (first_space != std::string::npos) {
                            current_name = current_name.substr(0, first_space);
                        }
                    }
                }
            } else if (line[0] == '(') {
                aln.embedded_tree_newick = line;
                while (aln.embedded_tree_newick.find(';') == std::string::npos && std::getline(file, line)) {
                    while (!line.empty() && (line.back() == '\r' || line.back() == ' ' || line.back() == '\t')) {
                        line.pop_back();
                    }
                    size_t first_non_ws = 0;
                    while (first_non_ws < line.size() && (line[first_non_ws] == ' ' || line[first_non_ws] == '\t')) {
                        ++first_non_ws;
                    }
                    if (first_non_ws < line.size()) {
                        aln.embedded_tree_newick += line.substr(first_non_ws);
                    }
                }
                auto semi_pos = aln.embedded_tree_newick.find(';');
                if (semi_pos != std::string::npos) {
                    aln.embedded_tree_newick.resize(semi_pos + 1);
                } else if (!aln.embedded_tree_newick.empty() && aln.embedded_tree_newick.back() != ';') {
                    aln.embedded_tree_newick += ";";
                }
                break;
            } else {
                current_seq += line;
            }
        }
        if (!current_name.empty()) {
            aln.add_sequence(current_name, current_seq);
        }

        if (do_finalize) {
            if (as_nucleotide) {
                aln.finalize_nucleotide();
            } else {
                aln.finalize(gcode);
            }
        }
        return aln;
    }

    static Alignment from_nexus(const std::string& filepath, std::shared_ptr<const GeneticCode> gcode = nullptr, bool as_nucleotide = false, bool do_finalize = true) {
        if (is_hierarchical_hdb_filepath(filepath)) {
            return load_hierarchical_alignment_dispatch(filepath, nullptr, gcode, as_nucleotide, do_finalize);
        }
        Alignment aln;
        std::string raw = normalize_line_endings(read_file_or_gzip(filepath));
        if (is_hierarchical_hnex_content(raw)) {
            return load_hierarchical_alignment_dispatch(filepath, &raw, gcode, as_nucleotide, do_finalize);
        }

        // 1. Remove NEXUS comments [ ... ], preserving '[' and ']' inside quoted labels ('...' or "...")
        std::string text = strip_nexus_comments(raw);

        // Case-insensitive search helper (used inside individual sub-clauses like DIMENSIONS/FORMAT)
        auto find_case_insensitive = [](const std::string& haystack, const std::string& needle, size_t start_pos = 0) -> size_t {
            auto it = std::search(
                haystack.begin() + start_pos, haystack.end(),
                needle.begin(), needle.end(),
                [](char ch1, char ch2) { return std::toupper(static_cast<unsigned char>(ch1)) == std::toupper(static_cast<unsigned char>(ch2)); }
            );
            return (it != haystack.end()) ? std::distance(haystack.begin(), it) : std::string::npos;
        };

        // 2. Find MATRIX block (quote-aware, word-boundary)
        size_t mat_pos = detail::find_nexus_keyword_ci(text, "MATRIX", 0, text.size());
        if (mat_pos == std::string::npos) {
            size_t trees_stmt_end = 0;
            if (detail::find_nexus_begin_trees(text, 0, text.size(), trees_stmt_end) != std::string::npos ||
                detail::find_nexus_keyword_ci(text, "TREE", 0, text.size()) != std::string::npos ||
                detail::find_nexus_keyword_ci(text, "UTREE", 0, text.size()) != std::string::npos) {
                throw std::runtime_error(
                    "NEXUS file contains a TREES block but no sequence MATRIX block. "
                    "Load your sequence alignment first, then supply this tree file separately."
                );
            }
            throw std::runtime_error("NEXUS file does not contain a MATRIX block: " + filepath);
        }

        // Parse optional DIMENSIONS NCHAR=<N> before MATRIX
        size_t expected_nchar = 0;
        size_t dim_pos = detail::find_nexus_keyword_ci(text, "DIMENSIONS", 0, mat_pos);
        while (dim_pos != std::string::npos && dim_pos < mat_pos) {
            size_t dim_end = text.find(';', dim_pos);
            if (dim_end != std::string::npos && dim_end <= mat_pos) {
                std::string dim_block = text.substr(dim_pos, dim_end - dim_pos);
                size_t nc_pos = find_case_insensitive(dim_block, "NCHAR");
                if (nc_pos != std::string::npos) {
                    size_t eq = dim_block.find('=', nc_pos + 5);
                    if (eq != std::string::npos) {
                        size_t di = eq + 1;
                        while (di < dim_block.size() && std::isspace(static_cast<unsigned char>(dim_block[di]))) di++;
                        size_t val = 0;
                        bool any_digit = false;
                        while (di < dim_block.size() && std::isdigit(static_cast<unsigned char>(dim_block[di]))) {
                            val = val * 10 + static_cast<size_t>(dim_block[di] - '0');
                            any_digit = true;
                            di++;
                        }
                        if (any_digit && val > 0) expected_nchar = val;
                    }
                }
            }
            dim_pos = detail::find_nexus_keyword_ci(text, "DIMENSIONS", dim_pos + 10, mat_pos);
        }

        // Parse optional TAXLABELS block and FORMAT NOLABELS / INTERLEAVE before MATRIX
        std::vector<std::string> taxlabels;
        size_t tl_pos = detail::find_nexus_keyword_ci(text, "TAXLABELS", 0, mat_pos);
        if (tl_pos != std::string::npos && tl_pos < mat_pos) {
            size_t tl_end = text.find(';', tl_pos + 9);
            if (tl_end != std::string::npos && tl_end < mat_pos) {
                std::string tl_body = text.substr(tl_pos + 9, tl_end - (tl_pos + 9));
                size_t ti = 0, tn = tl_body.size();
                while (ti < tn) {
                    while (ti < tn && std::isspace(static_cast<unsigned char>(tl_body[ti]))) ti++;
                    if (ti >= tn) break;
                    std::string name;
                    if (tl_body[ti] == '\'' || tl_body[ti] == '"') {
                        char q = tl_body[ti++];
                        while (ti < tn) {
                            if (tl_body[ti] == q) {
                                if (q == '\'' && ti + 1 < tn && tl_body[ti + 1] == '\'') {
                                    name += '\'';
                                    ti += 2;
                                    continue;
                                }
                                ti++;
                                break;
                            }
                            name += tl_body[ti++];
                        }
                    } else {
                        while (ti < tn && !std::isspace(static_cast<unsigned char>(tl_body[ti]))) {
                            name += tl_body[ti++];
                        }
                    }
                    if (!name.empty()) taxlabels.push_back(name);
                }
            }
        }

        bool nolabels = false;
        bool is_interleaved = false;
        size_t fmt_pos = detail::find_nexus_keyword_ci(text, "FORMAT", 0, mat_pos);
        while (fmt_pos != std::string::npos && fmt_pos < mat_pos) {
            size_t fmt_end = text.find(';', fmt_pos);
            if (fmt_end != std::string::npos && fmt_end <= mat_pos) {
                std::string fmt_block = text.substr(fmt_pos, fmt_end - fmt_pos);
                if (find_case_insensitive(fmt_block, "NOLABELS") != std::string::npos) {
                    nolabels = true;
                }
                if (find_case_insensitive(fmt_block, "INTERLEAVE") != std::string::npos) {
                    // Check it is not INTERLEAVE=NO
                    size_t il_pos = find_case_insensitive(fmt_block, "INTERLEAVE");
                    size_t eq_il = fmt_block.find('=', il_pos + 10);
                    bool explicitly_no = false;
                    if (eq_il != std::string::npos && eq_il - il_pos <= 14) {
                        size_t vi = eq_il + 1;
                        while (vi < fmt_block.size() && std::isspace(static_cast<unsigned char>(fmt_block[vi]))) vi++;
                        if (vi < fmt_block.size() && (fmt_block[vi] == 'N' || fmt_block[vi] == 'n' || fmt_block[vi] == 'F' || fmt_block[vi] == 'f' || fmt_block[vi] == '0')) {
                            explicitly_no = true;
                        }
                    }
                    if (!explicitly_no) is_interleaved = true;
                }
            }
            fmt_pos = detail::find_nexus_keyword_ci(text, "FORMAT", fmt_pos + 6, mat_pos);
        }

        mat_pos += 6; // skip "MATRIX"

        // Find terminating ';' outside single/double quotes in MATRIX
        size_t mat_end = std::string::npos;
        {
            char mq = '\0';
            for (size_t mi = mat_pos; mi < text.size(); ++mi) {
                char c = text[mi];
                if (mq != '\0') {
                    if (c == mq) {
                        if (c == '\'' && mi + 1 < text.size() && text[mi + 1] == '\'') {
                            ++mi;
                        } else {
                            mq = '\0';
                        }
                    } else if (c == '\n' || c == '\r') {
                        mq = '\0';
                    }
                } else {
                    if (c == '\'' || c == '"') {
                        mq = c;
                    } else if (c == ';') {
                        mat_end = mi;
                        break;
                    }
                }
            }
            // Fallback if unclosed MATRIX lacks ';' before END;
            if (mat_end == std::string::npos) {
                size_t end_kw = find_case_insensitive(text, "\nEND;", mat_pos);
                if (end_kw == std::string::npos) end_kw = find_case_insensitive(text, "\nEND ", mat_pos);
                if (end_kw == std::string::npos) end_kw = find_case_insensitive(text, "\rEND;", mat_pos);
                if (end_kw != std::string::npos) {
                    mat_end = end_kw;
                }
            }
        }
        if (mat_end == std::string::npos) {
            throw std::runtime_error("NEXUS MATRIX block is not terminated with a semicolon: " + filepath);
        }

        std::string mat_content = text.substr(mat_pos, mat_end - mat_pos);

        // Parse sequences in MATRIX
        size_t idx = 0;
        size_t n = mat_content.size();
        size_t nolabel_row_idx = 0;
        while (idx < n) {
            // skip whitespace
            while (idx < n && std::isspace(static_cast<unsigned char>(mat_content[idx]))) {
                idx++;
            }
            if (idx >= n) break;

            std::string taxon;
            if (nolabels) {
                if (taxlabels.empty()) {
                    throw std::runtime_error("NEXUS FORMAT specifies NOLABELS, but no TAXLABELS were found: " + filepath);
                }
                taxon = taxlabels[nolabel_row_idx % taxlabels.size()];
                nolabel_row_idx++;
            } else {
                if (mat_content[idx] == '\'' || mat_content[idx] == '"') {
                    char quote = mat_content[idx++];
                    while (idx < n) {
                        if (mat_content[idx] == quote) {
                            if (quote == '\'' && idx + 1 < n && mat_content[idx + 1] == '\'') {
                                taxon += '\'';
                                idx += 2;
                                continue;
                            }
                            idx++; // skip closing quote
                            break;
                        }
                        taxon += mat_content[idx++];
                    }
                } else {
                    while (idx < n && !std::isspace(static_cast<unsigned char>(mat_content[idx]))) {
                        taxon += mat_content[idx++];
                    }
                }

                // skip horizontal/vertical whitespace to sequence
                while (idx < n && std::isspace(static_cast<unsigned char>(mat_content[idx]))) {
                    idx++;
                }
                if (idx >= n) break;
            }

            size_t existing_len = 0;
            auto existing_it = aln.taxon_to_index.find(taxon);
            if (existing_it != aln.taxon_to_index.end() && is_interleaved) {
                existing_len = aln.sequences[existing_it->second].raw_seq.size();
            }

            // read sequence characters across the current row (supporting space-grouped blocks like "ATG CGT TAC")
            std::string seq;
            while (idx < n) {
                char c = mat_content[idx];
                if (std::isalpha(static_cast<unsigned char>(c)) || c == '-' || c == '?' || c == '.' || c == '!' || c == '*') {
                    seq += (c == '.' ? '-' : c);
                    idx++;
                } else if (c == '\n' || c == '\r') {
                    idx++;
                    break;
                } else if (std::isspace(static_cast<unsigned char>(c))) {
                    if (nolabels) {
                        idx++;
                        continue;
                    }
                    // If single-line NEXUS has multiple taxa on one line, break once expected_nchar is reached
                    // or if a quoted taxon name immediately follows
                    size_t lookahead = idx;
                    while (lookahead < n && (mat_content[lookahead] == ' ' || mat_content[lookahead] == '\t')) lookahead++;
                    if (lookahead < n && (mat_content[lookahead] == '\'' || mat_content[lookahead] == '"')) {
                        break;
                    }
                    if (expected_nchar > 0 && (existing_len + seq.size()) >= expected_nchar) {
                        break;
                    }
                    // Otherwise horizontal spaces separate sequence blocks on the same line (e.g. 10-bp blocks)
                    idx = lookahead;
                    continue;
                } else {
                    idx++;
                }
            }

            if (!taxon.empty() && !seq.empty()) {
                auto it = aln.taxon_to_index.find(taxon);
                bool can_append_interleaved =
                    (it != aln.taxon_to_index.end()) &&
                    (is_interleaved || (expected_nchar > 0 && aln.sequences[it->second].raw_seq.size() + seq.size() <= expected_nchar));
                if (it == aln.taxon_to_index.end() || !can_append_interleaved) {
                    aln.add_sequence(taxon, seq);
                } else {
                    aln.sequences[it->second].raw_seq += seq;
                }
            }
        }

        // 3. Find embedded tree in BEGIN TREES (applying TRANSLATE leaf mappings if present)
        aln.embedded_tree_newick = extract_nexus_tree_newick(text, mat_pos);

        if (do_finalize) {
            if (as_nucleotide) {
                aln.finalize_nucleotide();
            } else {
                aln.finalize(gcode);
            }
        }
        return aln;
    }

    static bool is_phylip_header_line(const std::string& line, size_t& out_ntax, size_t& out_nchar) {
        std::istringstream iss(line);
        long long ntax = 0, nchar = 0;
        if (!(iss >> ntax >> nchar)) return false;
        if (ntax <= 0 || nchar <= 0) return false;
        std::string rem;
        if (iss >> rem) {
            if (rem.size() > 2) return false;
        }
        out_ntax = static_cast<size_t>(ntax);
        out_nchar = static_cast<size_t>(nchar);
        return true;
    }

    static Alignment from_phylip(const std::string& filepath, std::shared_ptr<const GeneticCode> gcode = nullptr, bool as_nucleotide = false, bool do_finalize = true) {
        Alignment aln;
        std::string raw = normalize_line_endings(read_file_or_gzip(filepath));
        std::istringstream file(raw);
        std::string line;
        size_t ntax = 0, nchar = 0;
        while (std::getline(file, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            while (!line.empty() && std::isspace(static_cast<unsigned char>(line.front()))) line.erase(line.begin());
            if (line.empty()) continue;
            if (is_phylip_header_line(line, ntax, nchar)) break;
        }
        if (ntax == 0 || nchar == 0) {
            throw std::runtime_error("Invalid PHYLIP header in: " + filepath);
        }

        bool paml_sequential = false;
        size_t interleaved_idx = 0;
        while (std::getline(file, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            while (!line.empty() && std::isspace(static_cast<unsigned char>(line.front()))) line.erase(line.begin());
            while (!line.empty() && std::isspace(static_cast<unsigned char>(line.back()))) line.pop_back();
            if (line.empty()) continue;

            if (aln.sequences.size() == ntax) {
                auto lparen = line.find('(');
                if (lparen != std::string::npos) {
                    aln.embedded_tree_newick = line.substr(lparen);
                    break;
                }
                bool only_digits_or_space = true;
                for (char c : line) {
                    if (!std::isdigit(static_cast<unsigned char>(c)) && !std::isspace(static_cast<unsigned char>(c))) {
                        only_digits_or_space = false;
                        break;
                    }
                }
                if (only_digits_or_space) continue;
            }

            // Check if all sequences are complete
            bool all_complete = (aln.sequences.size() == ntax);
            if (all_complete) {
                for (const auto& s : aln.sequences) {
                    if (s.raw_seq.size() < nchar) { all_complete = false; break; }
                }
            }
            if (all_complete) {
                continue;
            }

            // In PAML sequential PHYLIP format, taxon names appear on their own line followed by 1+ sequence lines
            if (paml_sequential && !aln.sequences.empty() && aln.sequences.back().raw_seq.size() < nchar) {
                std::string seq;
                for (char c : line) {
                    if (std::isalpha(static_cast<unsigned char>(c)) || c == '-' || c == '?' || c == '.' || c == '!' || c == '*') {
                        seq += (c == '.' ? '-' : c);
                    }
                }
                aln.sequences.back().raw_seq += seq;
                continue;
            }

            if (aln.sequences.size() < ntax) {
                // Parse "<name> <seq>" or PAML sequential "<name>" alone on a line
                size_t sp = 0;
                while (sp < line.size() && !std::isspace(static_cast<unsigned char>(line[sp]))) sp++;
                std::string name = line.substr(0, sp);
                std::string seq;
                for (size_t i = sp; i < line.size(); ++i) {
                    char c = line[i];
                    if (std::isalpha(static_cast<unsigned char>(c)) || c == '-' || c == '?' || c == '.' || c == '!' || c == '*') {
                        seq += (c == '.' ? '-' : c);
                    }
                }
                if (!name.empty() && seq.empty()) {
                    paml_sequential = true;
                    aln.add_sequence(name, "");
                } else if (!name.empty() && !seq.empty()) {
                    aln.add_sequence(name, seq);
                }
            } else {
                // Continuation line (interleaved or sequential)
                std::string seq;
                for (char c : line) {
                    if (std::isalpha(static_cast<unsigned char>(c)) || c == '-' || c == '?' || c == '.' || c == '!' || c == '*') {
                        seq += (c == '.' ? '-' : c);
                    }
                }
                if (!seq.empty()) {
                    while (interleaved_idx < ntax && aln.sequences[interleaved_idx].raw_seq.size() >= nchar) {
                        interleaved_idx = (interleaved_idx + 1) % ntax;
                    }
                    aln.sequences[interleaved_idx].raw_seq += seq;
                    interleaved_idx = (interleaved_idx + 1) % ntax;
                }
            }
        }

        if (do_finalize) {
            if (as_nucleotide) {
                aln.finalize_nucleotide();
            } else {
                aln.finalize(gcode);
            }
        }
        return aln;
    }

    static Alignment from_fasta_nucleotide(const std::string& filepath) {
        return from_fasta(filepath, nullptr, true);
    }

    static Alignment from_nexus_nucleotide(const std::string& filepath) {
        return from_nexus(filepath, nullptr, true);
    }

    static Alignment dispatch_load(const std::string& filepath, std::shared_ptr<const GeneticCode> gcode, bool as_nucleotide, bool do_finalize) {
        if (is_hierarchical_hdb_filepath(filepath)) {
            return load_hierarchical_alignment_dispatch(filepath, nullptr, gcode, as_nucleotide, do_finalize);
        }
        std::string raw = normalize_line_endings(read_file_or_gzip(filepath));
        if (is_hierarchical_hnex_content(raw)) {
            return load_hierarchical_alignment_dispatch(filepath, &raw, gcode, as_nucleotide, do_finalize);
        }
        std::istringstream file(raw);
        std::string line;
        while (std::getline(file, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            while (!line.empty() && std::isspace(static_cast<unsigned char>(line.front()))) line.erase(line.begin());
            if (line.empty()) continue;

            std::string upper = line;
            for (auto& c : upper) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));

            if (line[0] == '#') {
                if (upper.rfind("#NEXUS", 0) == 0) {
                    return from_nexus(filepath, gcode, as_nucleotide, do_finalize);
                }
                if (upper.rfind("# STOCKHOLM", 0) == 0 || upper.rfind("#STOCKHOLM", 0) == 0) {
                    throw std::runtime_error("Stockholm (.sto) format is not directly supported; please convert to FASTA, NEXUS, or PHYLIP.");
                }
                // Leading '# comment' line before FASTA / NEXUS / PHYLIP: continue scanning
                continue;
            }
            if (line[0] == '>') {
                return from_fasta(filepath, gcode, as_nucleotide, do_finalize);
            }
            size_t ntax = 0, nchar = 0;
            if (is_phylip_header_line(line, ntax, nchar)) {
                return from_phylip(filepath, gcode, as_nucleotide, do_finalize);
            }
            if (upper.rfind("BEGIN ", 0) == 0 || upper.rfind("BEGIN\t", 0) == 0 || upper == "BEGIN") {
                return from_nexus(filepath, gcode, as_nucleotide, do_finalize);
            }
            if (line[0] == '(' && line.find(':') != std::string::npos) {
                throw std::runtime_error(
                    "Input appears to be a Newick phylogenetic tree rather than a nucleotide sequence file. "
                    "Load your sequence alignment first, then supply the tree separately."
                );
            }
        }
        return from_fasta(filepath, gcode, as_nucleotide, do_finalize);
    }

    static Alignment load(const std::string& filepath, std::shared_ptr<const GeneticCode> gcode = nullptr) {
        return dispatch_load(filepath, gcode, false, true);
    }

    static Alignment load_nucleotide(const std::string& filepath) {
        return dispatch_load(filepath, nullptr, true, true);
    }

    static Alignment load_unfinalized(const std::string& filepath) {
        return dispatch_load(filepath, nullptr, false, false);
    }

    void add_sequence(const std::string& name, const std::string& seq) {
        Sequence s;
        s.name = name;
        s.raw_seq = seq;
        taxon_to_index[name] = taxon_names.size();
        std::string lower = name;
        std::transform(lower.begin(), lower.end(), lower.begin(), [](unsigned char c) { return std::tolower(c); });
        lower_taxon_to_index[lower] = taxon_names.size();
        taxon_names.push_back(name);
        sequences.push_back(std::move(s));
    }

    void finalize(std::shared_ptr<const GeneticCode> gcode = nullptr) {
        if (gcode) {
            code = gcode;
        } else if (!code) {
            code = GeneticCode::universal();
        }

        if (sequences.empty()) {
            throw std::runtime_error("Empty alignment");
        }
        num_taxa = sequences.size();
        num_nucleotides = sequences[0].raw_seq.size();
        if (num_nucleotides == 0) {
            throw std::runtime_error("Alignment contains zero sites (0 nt)");
        }

        if (normalize_trailing_branch_tags(sequences, header_branch_tags)) {
            taxon_to_index.clear();
            lower_taxon_to_index.clear();
            taxon_names.clear();
        }
        {
            std::unordered_set<std::string> seen_exact;
            std::unordered_set<std::string> seen_lower;
            seen_exact.reserve(num_taxa * 2);
            seen_lower.reserve(num_taxa * 2);
            for (const auto& s : sequences) {
                if (!seen_exact.insert(s.name).second) {
                    throw std::runtime_error("Duplicate sequence name in alignment: '" + s.name + "'");
                }
                std::string lower = s.name;
                std::transform(lower.begin(), lower.end(), lower.begin(),
                               [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
                if (!seen_lower.insert(lower).second) {
                    throw std::runtime_error("Duplicate sequence name in alignment (case-insensitive collision): '" + s.name + "'");
                }
            }
        }
        if (taxon_to_index.size() != num_taxa || lower_taxon_to_index.size() != num_taxa || taxon_names.size() != num_taxa) {
            taxon_names.resize(num_taxa);
            taxon_to_index.clear();
            lower_taxon_to_index.clear();
            for (size_t i = 0; i < num_taxa; ++i) {
                taxon_names[i] = sequences[i].name;
                taxon_to_index[sequences[i].name] = i;
                std::string lower = sequences[i].name;
                std::transform(lower.begin(), lower.end(), lower.begin(),
                               [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
                lower_taxon_to_index[lower] = i;
            }
        }

        for (const auto& s : sequences) {
            if (s.raw_seq.size() != num_nucleotides) {
                throw std::runtime_error(
                    "Sequences have unequal lengths in alignment ('" + sequences[0].name + "' has " +
                    std::to_string(num_nucleotides) + " sites vs '" + s.name + "' with " +
                    std::to_string(s.raw_seq.size()) + " sites)");
            }
        }

        if (num_nucleotides % 3 != 0) {
            throw std::runtime_error(
                "Nucleotide alignment length (" + std::to_string(num_nucleotides) +
                " nt; remainder " + std::to_string(num_nucleotides % 3) +
                " mod 3) is not a multiple of 3 (in-frame codons required)");
        }
        num_codons = num_nucleotides / 3;

        // Convert raw sequence to codons using genetic code
        for (auto& s : sequences) {
            s.codons.resize(num_codons, -1);
            s.codon_masks.resize(num_codons, 0);
            for (size_t c = 0; c < num_codons; ++c) {
                char c1 = s.raw_seq[c * 3];
                char c2 = s.raw_seq[c * 3 + 1];
                char c3 = s.raw_seq[c * 3 + 2];
                int8_t st = code->triplet_to_sense(c1, c2, c3);
                s.codons[c] = st;
                if (st >= 0) {
                    s.codon_masks[c] = (uint64_t(1) << st);
                } else {
                    s.codon_masks[c] = code->resolve_triplet_mask(c1, c2, c3);
                }
            }
        }

        compute_frequencies(code);
        compress_patterns();
    }

    void finalize_nucleotide() {
        if (sequences.empty()) {
            throw std::runtime_error("Empty alignment");
        }
        num_taxa = sequences.size();
        num_nucleotides = sequences[0].raw_seq.size();
        if (num_nucleotides == 0) {
            throw std::runtime_error("Alignment contains zero sites (0 nt)");
        }

        if (normalize_trailing_branch_tags(sequences, header_branch_tags)) {
            taxon_to_index.clear();
            lower_taxon_to_index.clear();
            taxon_names.clear();
        }
        {
            std::unordered_set<std::string> seen_exact;
            std::unordered_set<std::string> seen_lower;
            seen_exact.reserve(num_taxa * 2);
            seen_lower.reserve(num_taxa * 2);
            for (const auto& s : sequences) {
                if (!seen_exact.insert(s.name).second) {
                    throw std::runtime_error("Duplicate sequence name in alignment: '" + s.name + "'");
                }
                std::string lower = s.name;
                std::transform(lower.begin(), lower.end(), lower.begin(),
                               [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
                if (!seen_lower.insert(lower).second) {
                    throw std::runtime_error("Duplicate sequence name in alignment (case-insensitive collision): '" + s.name + "'");
                }
            }
        }
        if (taxon_to_index.size() != num_taxa || lower_taxon_to_index.size() != num_taxa || taxon_names.size() != num_taxa) {
            taxon_names.resize(num_taxa);
            taxon_to_index.clear();
            lower_taxon_to_index.clear();
            for (size_t i = 0; i < num_taxa; ++i) {
                taxon_names[i] = sequences[i].name;
                taxon_to_index[sequences[i].name] = i;
                std::string lower = sequences[i].name;
                std::transform(lower.begin(), lower.end(), lower.begin(),
                               [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
                lower_taxon_to_index[lower] = i;
            }
        }

        for (const auto& s : sequences) {
            if (s.raw_seq.size() != num_nucleotides) {
                throw std::runtime_error(
                    "Sequences have unequal lengths in alignment ('" + sequences[0].name + "' has " +
                    std::to_string(num_nucleotides) + " sites vs '" + s.name + "' with " +
                    std::to_string(s.raw_seq.size()) + " sites)");
            }
        }
        num_codons = 0;

        Vector4 nuc_counts = Vector4::Zero();
        for (const auto& s : sequences) {
            for (size_t i = 0; i < num_nucleotides; ++i) {
                int8_t n = char_to_nuc(s.raw_seq[i]);
                if (n >= 0 && n < 4) {
                    nuc_counts(n) += 1.0;
                }
            }
        }
        Scalar total_nucs = nuc_counts.sum();
        if (total_nucs > 0.0) {
            nuc_frequencies = nuc_counts / total_nucs;
        } else {
            nuc_frequencies.setConstant(0.25);
        }

        patterns.clear();
        site_to_pattern.resize(num_nucleotides);
        std::unordered_map<std::string, size_t> pattern_map;

        for (size_t site = 0; site < num_nucleotides; ++site) {
            std::string col(num_taxa, 'N');
            std::vector<int8_t> states(num_taxa, -1);
            std::vector<uint64_t> masks(num_taxa, 0);

            for (size_t t = 0; t < num_taxa; ++t) {
                char nuc = sequences[t].raw_seq[site];
                uint8_t m = char_to_iupac_mask(nuc);
                col[t] = static_cast<char>('A' + m);
                states[t] = char_to_nuc(nuc);
                masks[t] = static_cast<uint64_t>(m);
            }

            auto it = pattern_map.find(col);
            if (it != pattern_map.end()) {
                size_t p_idx = it->second;
                patterns[p_idx].weight++;
                patterns[p_idx].effective_weight = static_cast<Scalar>(patterns[p_idx].weight);
                patterns[p_idx].sites.push_back(site);
                site_to_pattern[site] = p_idx;
            } else {
                size_t p_idx = patterns.size();
                pattern_map[col] = p_idx;

                SitePattern p;
                p.states = std::move(states);
                p.ambiguous_masks = std::move(masks);
                p.weight = 1;
                p.effective_weight = 1.0;
                p.sites.push_back(site);
                patterns.push_back(std::move(p));
                site_to_pattern[site] = p_idx;
            }
        }
    }

    Alignment slice_nucleotide(size_t start, size_t end) const {
        if (start >= end || end > num_nucleotides) {
            throw std::runtime_error("Invalid nucleotide slice range: [" +
                                     std::to_string(start) + ", " + std::to_string(end) +
                                     ") for alignment of length " + std::to_string(num_nucleotides));
        }

        Alignment slice;
        slice.taxon_names = taxon_names;
        slice.taxon_to_index = taxon_to_index;
        slice.lower_taxon_to_index = lower_taxon_to_index;
        slice.embedded_tree_newick = embedded_tree_newick;
        slice.code = code;

        size_t len = end - start;
        slice.sequences.resize(num_taxa);
        for (size_t t = 0; t < num_taxa; ++t) {
            slice.sequences[t].name = sequences[t].name;
            slice.sequences[t].raw_seq = sequences[t].raw_seq.substr(start, len);
        }

        slice.finalize_nucleotide();
        return slice;
    }

    Alignment to_nucleotide_alignment() const {
        if (num_codons == 0 && !patterns.empty()) {
            return *this;
        }
        Alignment nuc_aln;
        nuc_aln.taxon_names = taxon_names;
        nuc_aln.taxon_to_index = taxon_to_index;
        nuc_aln.lower_taxon_to_index = lower_taxon_to_index;
        nuc_aln.num_taxa = num_taxa;
        nuc_aln.num_nucleotides = num_nucleotides;
        nuc_aln.num_codons = 0;
        nuc_aln.code = code;
        nuc_aln.embedded_tree_newick = embedded_tree_newick;
        nuc_aln.nuc_frequencies = nuc_frequencies;

        nuc_aln.sequences.resize(num_taxa);
        for (size_t t = 0; t < num_taxa; ++t) {
            nuc_aln.sequences[t].name = sequences[t].name;
            nuc_aln.sequences[t].raw_seq = sequences[t].raw_seq;
        }

        std::unordered_map<std::string, size_t> pattern_map;
        nuc_aln.site_to_pattern.resize(num_nucleotides);

        for (size_t site = 0; site < num_nucleotides; ++site) {
            std::string col(num_taxa, 'N');
            std::vector<int8_t> states(num_taxa, -1);
            std::vector<uint64_t> masks(num_taxa, 0);

            for (size_t t = 0; t < num_taxa; ++t) {
                char nuc = sequences[t].raw_seq[site];
                uint8_t m = char_to_iupac_mask(nuc);
                col[t] = static_cast<char>('A' + m);
                states[t] = char_to_nuc(nuc);
                masks[t] = static_cast<uint64_t>(m);
            }

            auto it = pattern_map.find(col);
            if (it != pattern_map.end()) {
                size_t p_idx = it->second;
                nuc_aln.patterns[p_idx].weight++;
                nuc_aln.patterns[p_idx].effective_weight = static_cast<Scalar>(nuc_aln.patterns[p_idx].weight);
                nuc_aln.patterns[p_idx].sites.push_back(site);
                nuc_aln.site_to_pattern[site] = p_idx;
            } else {
                size_t p_idx = nuc_aln.patterns.size();
                pattern_map[col] = p_idx;

                SitePattern p;
                p.states = std::move(states);
                p.ambiguous_masks = std::move(masks);
                p.weight = 1;
                p.effective_weight = 1.0;
                p.sites.push_back(site);
                nuc_aln.patterns.push_back(std::move(p));
                nuc_aln.site_to_pattern[site] = p_idx;
            }
        }

        return nuc_aln;
    }

private:
    void compute_frequencies(std::shared_ptr<const GeneticCode> gcode = nullptr) {
        if (!gcode) gcode = code ? code : GeneticCode::universal();
        code = gcode;

        Vector4 nuc_counts = Vector4::Zero();
        Eigen::Matrix<Scalar, 3, 4> pos_counts = Eigen::Matrix<Scalar, 3, 4>::Zero();

        for (const auto& s : sequences) {
            for (size_t c = 0; c < num_codons; ++c) {
                for (int pos = 0; pos < 3; ++pos) {
                    int8_t n = char_to_nuc(s.raw_seq[c * 3 + pos]);
                    if (n >= 0) {
                        nuc_counts(n) += 1.0;
                        pos_counts(pos, n) += 1.0;
                    }
                }
            }
        }

        Scalar total_nucs = nuc_counts.sum();
        if (total_nucs > 0.0) {
            nuc_frequencies = nuc_counts / total_nucs;
        }
        bool padded_nuc = false;
        for (int b = 0; b < 4; ++b) {
            if (nuc_frequencies(b) < 1e-8) {
                nuc_frequencies(b) = 1e-8;
                padded_nuc = true;
            }
        }
        if (padded_nuc) {
            nuc_frequencies /= nuc_frequencies.sum();
        }

        for (int pos = 0; pos < 3; ++pos) {
            Scalar pos_total = pos_counts.row(pos).sum();
            if (pos_total > 0.0) {
                pos_nuc_frequencies.row(pos) = pos_counts.row(pos) / pos_total;
            }
            bool padded_pos = false;
            for (int b = 0; b < 4; ++b) {
                if (pos_nuc_frequencies(pos, b) < 1e-8) {
                    pos_nuc_frequencies(pos, b) = 1e-8;
                    padded_pos = true;
                }
            }
            if (padded_pos) {
                pos_nuc_frequencies.row(pos) /= pos_nuc_frequencies.row(pos).sum();
            }
        }

        int S = code->num_sense_codons;
        codon_frequencies_f1x4.resize(S);
        codon_frequencies_f3x4.resize(S);

        // Compute F1x4
        Scalar sum_f1x4 = 0.0;
        for (int idx = 0; idx < S; ++idx) {
            const auto& codon = code->sense_codons[idx];
            int8_t n1 = char_to_nuc(codon[0]);
            int8_t n2 = char_to_nuc(codon[1]);
            int8_t n3 = char_to_nuc(codon[2]);
            codon_frequencies_f1x4(idx) = nuc_frequencies(n1) * nuc_frequencies(n2) * nuc_frequencies(n3);
            sum_f1x4 += codon_frequencies_f1x4(idx);
        }
        if (sum_f1x4 > 0.0) {
            codon_frequencies_f1x4 /= sum_f1x4;
        }

        // Compute Corrected F3x4 (CF3x4) using fixed-point iteration matching HyPhy
        Eigen::Matrix<Scalar, 3, 4> p_cur = pos_nuc_frequencies;
        for (int it = 0; it < 200; ++it) {
            Eigen::Matrix<Scalar, 3, 4> p_prev = p_cur;
            Scalar sum_cf3x4 = 0.0;
            for (int idx = 0; idx < S; ++idx) {
                const auto& codon = code->sense_codons[idx];
                int8_t n1 = char_to_nuc(codon[0]);
                int8_t n2 = char_to_nuc(codon[1]);
                int8_t n3 = char_to_nuc(codon[2]);
                codon_frequencies_f3x4(idx) = p_cur(0, n1) * p_cur(1, n2) * p_cur(2, n3);
                sum_cf3x4 += codon_frequencies_f3x4(idx);
            }
            if (sum_cf3x4 > 0.0) {
                codon_frequencies_f3x4 /= sum_cf3x4;
            }

            Eigen::Matrix<Scalar, 3, 4> q = Eigen::Matrix<Scalar, 3, 4>::Zero();
            for (int idx = 0; idx < S; ++idx) {
                const auto& codon = code->sense_codons[idx];
                int8_t n1 = char_to_nuc(codon[0]);
                int8_t n2 = char_to_nuc(codon[1]);
                int8_t n3 = char_to_nuc(codon[2]);
                q(0, n1) += codon_frequencies_f3x4(idx);
                q(1, n2) += codon_frequencies_f3x4(idx);
                q(2, n3) += codon_frequencies_f3x4(idx);
            }

            for (int pos = 0; pos < 3; ++pos) {
                for (int b = 0; b < 4; ++b) {
                    p_cur(pos, b) *= (pos_nuc_frequencies(pos, b) / std::max(q(pos, b), 1e-12));
                }
                Scalar s = p_cur.row(pos).sum();
                if (s > 0.0) {
                    p_cur.row(pos) /= s;
                }
            }

            if ((p_cur - p_prev).cwiseAbs().maxCoeff() < 1e-14) {
                break;
            }
        }

        // Final CF3x4 normalize
        Scalar sum_cf3x4 = 0.0;
        for (int idx = 0; idx < S; ++idx) {
            const auto& codon = code->sense_codons[idx];
            int8_t n1 = char_to_nuc(codon[0]);
            int8_t n2 = char_to_nuc(codon[1]);
            int8_t n3 = char_to_nuc(codon[2]);
            codon_frequencies_f3x4(idx) = p_cur(0, n1) * p_cur(1, n2) * p_cur(2, n3);
            sum_cf3x4 += codon_frequencies_f3x4(idx);
        }
        if (sum_cf3x4 > 0.0) {
            codon_frequencies_f3x4 /= sum_cf3x4;
        }
        pos_nuc_frequencies = p_cur;
    }

    void compress_patterns() {
        patterns.clear();
        site_to_pattern.resize(num_codons);

        struct PatternKey {
            size_t part_id = 0;
            std::vector<int8_t> states;
            std::vector<uint64_t> masks;
            bool operator==(const PatternKey& o) const {
                return part_id == o.part_id && states == o.states && masks == o.masks;
            }
        };

        struct PatternHash {
            size_t operator()(const PatternKey& k) const {
                size_t h = k.states.size() ^ (k.part_id * 0x9e3779b97f4a7c15ULL);
                for (size_t i = 0; i < k.states.size(); ++i) {
                    size_t v = (k.states[i] >= 0)
                        ? static_cast<size_t>(k.states[i] + 1)
                        : static_cast<size_t>(k.masks[i] ^ (k.masks[i] >> 32));
                    h ^= v + 0x9e3779b9 + (h << 6) + (h >> 2);
                }
                return h;
            }
        };

        std::unordered_map<PatternKey, size_t, PatternHash> pattern_map;

        PatternKey key;
        key.states.resize(num_taxa);
        key.masks.resize(num_taxa);

        for (size_t c = 0; c < num_codons; ++c) {
            key.part_id = (c < site_partition_ids.size()) ? site_partition_ids[c] : 0;
            for (size_t t = 0; t < num_taxa; ++t) {
                key.states[t] = sequences[t].codons[c];
                key.masks[t] = (sequences[t].codon_masks.size() > c)
                    ? sequences[t].codon_masks[c]
                    : ((key.states[t] >= 0) ? (uint64_t(1) << key.states[t]) : ~uint64_t(0));
            }

            auto it = pattern_map.find(key);
            if (it == pattern_map.end()) {
                size_t new_idx = patterns.size();
                pattern_map[key] = new_idx;
                SitePattern p;
                p.states = key.states;
                p.ambiguous_masks = key.masks;
                p.weight = 1;
                p.effective_weight = 1.0;
                p.sites.push_back(c);
                patterns.push_back(std::move(p));
                site_to_pattern[c] = new_idx;
            } else {
                size_t p_idx = it->second;
                patterns[p_idx].weight += 1;
                patterns[p_idx].effective_weight = static_cast<Scalar>(patterns[p_idx].weight);
                patterns[p_idx].sites.push_back(c);
                site_to_pattern[c] = p_idx;
            }
        }
    }
};

} // namespace hyphy::core
