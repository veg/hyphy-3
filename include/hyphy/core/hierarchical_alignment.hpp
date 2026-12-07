#pragma once

#include "hyphy/core/types.hpp"
#include "hyphy/core/genetic_code.hpp"
#include "hyphy/core/nexus_utils.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/core/likelihood.hpp"
#include "hyphy/core/json_output.hpp"
#include "nlohmann/json.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace hyphy::core {

enum class ColumnScale : uint8_t {
    GlobalFine = 0,
    CladeLocalFine = 1,
    LineagePrivate = 2
};

inline const char* column_scale_to_str(ColumnScale s) {
    switch (s) {
        case ColumnScale::GlobalFine: return "GlobalFine";
        case ColumnScale::CladeLocalFine: return "CladeLocalFine";
        case ColumnScale::LineagePrivate: return "LineagePrivate";
    }
    return "GlobalFine";
}

inline ColumnScale parse_column_scale(const std::string& s) {
    if (s == "GlobalFine") return ColumnScale::GlobalFine;
    if (s == "CladeLocalFine") return ColumnScale::CladeLocalFine;
    if (s == "LineagePrivate") return ColumnScale::LineagePrivate;
    throw std::runtime_error("Unknown SQUINT ColumnScale: '" + s + "'");
}

enum class SquintMode : uint8_t {
    Codon = 0,
    Protein = 1,
    Dna = 2,
    Hybrid = 3
};

inline const char* squint_mode_to_str(SquintMode m) {
    switch (m) {
        case SquintMode::Codon: return "codon";
        case SquintMode::Protein: return "protein";
        case SquintMode::Dna: return "dna";
        case SquintMode::Hybrid: return "hybrid";
    }
    return "codon";
}

inline SquintMode parse_squint_mode(const std::string& s) {
    std::string low = s;
    std::transform(low.begin(), low.end(), low.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    if (low == "codon") return SquintMode::Codon;
    if (low == "protein" || low == "aa") return SquintMode::Protein;
    if (low == "dna" || low == "nt") return SquintMode::Dna;
    if (low == "hybrid" || low == "exon-intron" || low == "codon+dna") return SquintMode::Hybrid;
    throw std::runtime_error("Unknown SQUINT sequence mode: '" + s + "'");
}

inline size_t squint_token_step(SquintMode m) {
    return (m == SquintMode::Codon) ? 3 : 1;
}

enum class SquintScaleFilter : uint8_t {
    All = 0,
    GlobalCoreOnly = 1,
    CladeLocalOnly = 2
};

inline const char* squint_scale_filter_to_str(SquintScaleFilter f) {
    switch (f) {
        case SquintScaleFilter::All: return "all";
        case SquintScaleFilter::GlobalCoreOnly: return "global-core";
        case SquintScaleFilter::CladeLocalOnly: return "clade-local";
    }
    return "all";
}

inline SquintScaleFilter parse_squint_scale_filter(const std::string& s) {
    std::string low = s;
    std::transform(low.begin(), low.end(), low.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    if (low.empty() || low == "all") return SquintScaleFilter::All;
    if (low == "global-core" || low == "global_core" || low == "global" || low == "core") {
        return SquintScaleFilter::GlobalCoreOnly;
    }
    if (low == "clade-local" || low == "clade_local" || low == "clade") {
        return SquintScaleFilter::CladeLocalOnly;
    }
    throw std::runtime_error("Unknown --squint-scale value '" + s + "'. Expected 'all', 'global-core', or 'clade-local'.");
}

struct HierarchicalSeq {
    size_t seq_id = 0;
    std::string name;
    size_t comp_id = 0;
    size_t local_seq_idx = 0;
    size_t orig_offset = 0;
    size_t seq_len = 0; // in tokens (codons for codon mode; residues/nt otherwise)
    std::string raw_seq;
};

struct BlockSegment {
    size_t local_seq_idx = 0;
    size_t seq_id = 0;
    size_t start_pos = 0;
    size_t end_pos = 0;
};

struct HierarchicalBlock {
    size_t block_id = 0;
    size_t col_start = 0;
    size_t col_len = 0;
    ColumnScale scale = ColumnScale::GlobalFine;
    size_t owner_node_id = 0;
    std::vector<BlockSegment> segments;
    std::vector<Scalar> fine_posteriors;
    std::vector<Scalar> bubble_posteriors;
    std::vector<Scalar> coding_posteriors; // optional (from p_coding / p_coding_csv)
};

struct SquintTreeNode {
    size_t node_id = 0;
    bool is_leaf = false;
    std::string label;
    int64_t left_node_id = -1;
    int64_t right_node_id = -1;
    Scalar len_left = 0.0;
    Scalar len_right = 0.0;
    int64_t local_seq_idx = -1;
};

struct SeqTokenInterval {
    size_t local_seq_idx = 0;
    size_t start_token = 0;
    size_t len_tokens = 0;
};

struct HorizonBubbleRecord {
    size_t tree_merge_step = 0;
    size_t split_node_id = 0;
    size_t left_node_id = 0;
    size_t right_node_id = 0;
    size_t left_clade_size = 0;
    size_t right_clade_size = 0;
    size_t left_col_span = 0;
    size_t right_col_span = 0;
    std::vector<SeqTokenInterval> left_intervals;
    std::vector<SeqTokenInterval> right_intervals;
    std::string dominant_biophys_class; // empty if "-" / NULL
    Scalar macro_biophys_gain_nats = 0.0;
    Scalar delta_hydropathy = 0.0;
    Scalar delta_charge = 0.0;
};

struct FrameshiftRecord {
    std::string seq_name; // matches SQUINT FS seq="<name>" / SQLite frameshifts.seq_id TEXT
    size_t approx_codon_pos = 0;
    size_t nt_pos = 0;
    size_t phase_shift = 0;
    Scalar mdl_gain_nats = 0.0;
};

struct PartitionRecordMeta {
    std::string id;
    ColumnScale scale = ColumnScale::GlobalFine;
    std::string owner_clade;
    size_t taxa_count = 0;
    size_t sites_count = 0;
    size_t patterns_count = 0;
    std::string freq_source = "clade_pooled_f3x4";
    Scalar branch_scale = 1.0;
    Scalar delta_aicc_f3x4 = 0.0;
    std::string skipped_reason;
    std::vector<std::pair<size_t, size_t>> span; // 1-based inclusive component column spans
};

struct HierarchicalComponentMeta {
    uint32_t format_version = 1;
    SquintMode mode = SquintMode::Codon;
    bool mito_tga_trp = false;
    size_t components_total = 1;
    size_t component_id = 0;
    size_t root_node_id = 0;
    size_t num_columns = 0;
    size_t num_global_fine_cols = 0;
    size_t num_clade_local_cols = 0;
    size_t num_lineage_private_cols = 0;
    Scalar mean_core_posterior = 1.0;
    std::vector<size_t> orig_col_map; // aligned site_idx -> 0-based component col
    std::vector<ColumnScale> site_scales;
    std::vector<size_t> site_owner_nodes;
    std::vector<std::string> site_owner_labels;
    std::vector<std::vector<std::string>> site_owner_leaves;
    std::vector<HierarchicalSeq> component_seqs; // gap-free local sequences for bubble slicing
    std::vector<SquintTreeNode> tree_nodes;
    std::vector<PartitionRecordMeta> partitions_summary;
    std::vector<HorizonBubbleRecord> horizon_bubbles;
    std::vector<FrameshiftRecord> frameshifts_repaired;
    nlohmann::json bubble_analyses = nlohmann::json::array();
};

struct HierarchicalComponent {
    size_t comp_id = 0;
    size_t root_node_id = 0;
    size_t num_columns = 0;
    size_t num_global_fine_cols = 0;
    size_t num_clade_local_cols = 0;
    size_t num_lineage_private_cols = 0;
    Scalar mean_core_posterior = 1.0;
    std::vector<size_t> seq_ids;
    std::string newick_tree;
    std::vector<SquintTreeNode> tree_nodes;
    std::vector<HierarchicalBlock> blocks;
    std::vector<HorizonBubbleRecord> horizon_bubbles;
    std::vector<FrameshiftRecord> frameshifts_repaired;
};

struct MaterializeOptions {
    int component_id = -1; // -1 => component index passed directly (default 0)
    SquintScaleFilter scale_filter = SquintScaleFilter::All;
    std::string clade_label;
    std::vector<std::string> taxa_filter;
    std::string region_spec; // "seq:start-end" (1-based tokens) or "nt:seq:start-end"
    Scalar min_posterior = 0.0;
    bool coding_blocks_only = false;
    bool weight_homology = false;
    bool as_nucleotide = false;
    bool allow_non_codon = false; // allows unfinalized materialization for Protein / bubble testing
    bool allow_auto_mito_code = true;
    bool do_finalize = true;
};

struct StratifiedOptions {
    Scalar min_posterior = 0.0;
    bool coding_blocks_only = false;
    bool weight_homology = false;
    bool include_global_core = true;
    bool include_clade_local = true;
    size_t min_clade_taxa = 3;
    size_t aicc_min_codons = 80;
    Scalar aicc_promo_threshold = 10.0;
};

struct StratifiedPartition {
    std::string partition_id; // "global_core" or "clade_<label>"
    ColumnScale scale = ColumnScale::GlobalFine;
    size_t owner_node_id = 0;
    std::string owner_clade_label; // empty / root label for GlobalFine
    std::vector<std::string> leaf_names;
    std::vector<size_t> component_col_indices; // 0-based cols in parent component
    Alignment alignment;
    Tree tree; // Pruned & unrooted for this clade
    std::string freq_source = "clade_pooled_f3x4";
    Scalar branch_scale = 1.0;
    Scalar delta_aicc_f3x4 = 0.0;
};

struct StratifiedCohort {
    std::vector<StratifiedPartition> partitions; // Index 0 is GlobalFine when present
    std::vector<PartitionRecordMeta> skipped_partitions;
    bool has_global_core = false;
};

namespace detail {

inline int hnex_hex_nibble(char c) {
    if (c >= '0' && c <= '9') return c - '0';
    if (c >= 'a' && c <= 'f') return c - 'a' + 10;
    if (c >= 'A' && c <= 'F') return c - 'A' + 10;
    return -1;
}

inline std::string hnex_unescape(std::string_view s) {
    std::string out;
    out.reserve(s.size());
    for (size_t i = 0; i < s.size();) {
        if (s[i] == '%' && i + 2 < s.size()) {
            int hi = hnex_hex_nibble(s[i + 1]);
            int lo = hnex_hex_nibble(s[i + 2]);
            if (hi >= 0 && lo >= 0) {
                out.push_back(static_cast<char>((hi << 4) | lo));
                i += 3;
                continue;
            }
        }
        out.push_back(s[i]);
        ++i;
    }
    return out;
}

inline std::string trim_copy(std::string_view sv) {
    size_t a = 0;
    while (a < sv.size() && std::isspace(static_cast<unsigned char>(sv[a]))) ++a;
    size_t b = sv.size();
    while (b > a && std::isspace(static_cast<unsigned char>(sv[b - 1]))) --b;
    return std::string(sv.substr(a, b - a));
}

inline std::vector<Scalar> parse_f64_csv(const std::string& s) {
    std::vector<Scalar> out;
    if (s.empty()) return out;
    size_t start = 0;
    while (start <= s.size()) {
        size_t comma = s.find(',', start);
        size_t end = (comma == std::string::npos) ? s.size() : comma;
        std::string tok = trim_copy(std::string_view(s).substr(start, end - start));
        if (!tok.empty()) {
            size_t pos = 0;
            Scalar v = std::stod(tok, &pos);
            if (pos != tok.size() || !std::isfinite(v)) {
                throw std::runtime_error("Invalid floating-point entry in SQUINT CSV: '" + tok + "'");
            }
            out.push_back(v);
        }
        if (comma == std::string::npos) break;
        start = comma + 1;
    }
    return out;
}

inline std::vector<size_t> parse_usize_csv(const std::string& s) {
    std::vector<size_t> out;
    if (s.empty()) return out;
    size_t start = 0;
    while (start <= s.size()) {
        size_t comma = s.find(',', start);
        size_t end = (comma == std::string::npos) ? s.size() : comma;
        std::string tok = trim_copy(std::string_view(s).substr(start, end - start));
        if (!tok.empty()) {
            size_t pos = 0;
            unsigned long long v = std::stoull(tok, &pos);
            if (pos != tok.size()) {
                throw std::runtime_error("Invalid unsigned integer in SQUINT CSV: '" + tok + "'");
            }
            out.push_back(static_cast<size_t>(v));
        }
        if (comma == std::string::npos) break;
        start = comma + 1;
    }
    return out;
}

inline std::vector<BlockSegment> parse_segments_str(const std::string& s) {
    std::vector<BlockSegment> out;
    if (s.empty()) return out;
    size_t start = 0;
    while (start <= s.size()) {
        size_t comma = s.find(',', start);
        size_t end = (comma == std::string::npos) ? s.size() : comma;
        std::string_view tok = std::string_view(s).substr(start, end - start);
        if (!tok.empty()) {
            std::array<size_t, 4> vals{};
            size_t p = 0;
            int idx = 0;
            while (idx < 4) {
                size_t col = tok.find(':', p);
                if ((idx < 3 && col == std::string_view::npos) ||
                    (idx == 3 && col != std::string_view::npos)) {
                    throw std::runtime_error("Malformed SQUINT segment token: '" + std::string(tok) + "'");
                }
                size_t e = (col == std::string_view::npos) ? tok.size() : col;
                std::string num_s(tok.substr(p, e - p));
                size_t parsed = 0;
                vals[idx] = static_cast<size_t>(std::stoull(num_s, &parsed));
                if (num_s.empty() || parsed != num_s.size()) {
                    throw std::runtime_error("Malformed SQUINT segment integer: '" + num_s + "'");
                }
                p = e + 1;
                ++idx;
            }
            out.push_back({vals[0], vals[1], vals[2], vals[3]});
        }
        if (comma == std::string::npos) break;
        start = comma + 1;
    }
    return out;
}

inline std::vector<SeqTokenInterval> parse_intervals_str(const std::string& s) {
    std::vector<SeqTokenInterval> out;
    if (s.empty()) return out;
    size_t start = 0;
    while (start <= s.size()) {
        size_t comma = s.find(',', start);
        size_t end = (comma == std::string::npos) ? s.size() : comma;
        std::string_view tok = std::string_view(s).substr(start, end - start);
        if (!tok.empty()) {
            std::array<size_t, 3> vals{};
            size_t p = 0;
            int idx = 0;
            while (idx < 3) {
                size_t col = tok.find(':', p);
                if ((idx < 2 && col == std::string_view::npos) ||
                    (idx == 2 && col != std::string_view::npos)) {
                    throw std::runtime_error("Malformed SQUINT interval token: '" + std::string(tok) + "'");
                }
                size_t e = (col == std::string_view::npos) ? tok.size() : col;
                std::string num_s(tok.substr(p, e - p));
                size_t parsed = 0;
                vals[idx] = static_cast<size_t>(std::stoull(num_s, &parsed));
                if (num_s.empty() || parsed != num_s.size()) {
                    throw std::runtime_error("Malformed SQUINT interval integer: '" + num_s + "'");
                }
                p = e + 1;
                ++idx;
            }
            out.push_back({vals[0], vals[1], vals[2]});
        }
        if (comma == std::string::npos) break;
        start = comma + 1;
    }
    return out;
}

inline size_t parse_usize_strict(const std::string& key, const std::string& val) {
    if (val.empty()) {
        throw std::runtime_error("Empty integer value for key '" + key + "'");
    }
    if (val.front() == '-') {
        throw std::runtime_error("Negative integer for unsigned key '" + key + "': '" + val + "'");
    }
    size_t pos = 0;
    unsigned long long v = std::stoull(val, &pos);
    if (pos != val.size()) {
        throw std::runtime_error("Invalid integer for key '" + key + "': '" + val + "'");
    }
    return static_cast<size_t>(v);
}

inline int64_t parse_opt_usize_strict(const std::string& key, const std::string& val) {
    if (val == "-" || val.empty()) return -1;
    return static_cast<int64_t>(parse_usize_strict(key, val));
}

inline Scalar parse_scalar_strict(const std::string& key, const std::string& val) {
    if (val.empty()) {
        throw std::runtime_error("Empty floating-point value for key '" + key + "'");
    }
    size_t pos = 0;
    Scalar v = std::stod(val, &pos);
    if (pos != val.size() || !std::isfinite(v)) {
        throw std::runtime_error("Invalid float for key '" + key + "': '" + val + "'");
    }
    return v;
}

inline bool parse_bool_strict(const std::string& key, const std::string& val) {
    std::string low = val;
    std::transform(low.begin(), low.end(), low.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    if (low == "true" || low == "1" || low == "yes") return true;
    if (low == "false" || low == "0" || low == "no") return false;
    throw std::runtime_error("Invalid boolean for key '" + key + "': '" + val + "'");
}

inline std::vector<std::pair<size_t, size_t>> coalesce_1based_spans(const std::vector<size_t>& zero_based_cols) {
    std::vector<std::pair<size_t, size_t>> spans;
    if (zero_based_cols.empty()) return spans;
    size_t start1 = zero_based_cols[0] + 1;
    size_t end1 = start1;
    for (size_t i = 1; i < zero_based_cols.size(); ++i) {
        size_t c1 = zero_based_cols[i] + 1;
        if (c1 == end1 + 1) {
            end1 = c1;
        } else {
            spans.emplace_back(start1, end1);
            start1 = c1;
            end1 = c1;
        }
    }
    spans.emplace_back(start1, end1);
    return spans;
}

} // namespace detail

class HierarchicalArchive {
public:
    uint32_t format_version = 1;
    SquintMode mode = SquintMode::Codon;
    bool mito_tga_trp = false;
    Scalar raw_null_cohort_nats = 0.0;
    Scalar provenance_cohort_nats = 0.0;
    Scalar net_cohort_gain_nats = 0.0;
    std::vector<HierarchicalSeq> seqs;
    std::vector<HierarchicalComponent> components;

    static bool is_hnex_text(std::string_view raw) {
        int comment_depth = 0;
        char active_quote = '\0';
        auto ci_eq = [](char a, char b) {
            return std::toupper(static_cast<unsigned char>(a)) ==
                   std::toupper(static_cast<unsigned char>(b));
        };
        auto match_ci_at = [&](size_t pos, std::string_view word) -> bool {
            if (pos + word.size() > raw.size()) return false;
            for (size_t j = 0; j < word.size(); ++j) {
                if (!ci_eq(raw[pos + j], word[j])) return false;
            }
            return true;
        };

        for (size_t i = 0; i < raw.size(); ++i) {
            char c = raw[i];
            if (comment_depth > 0) {
                if (c == '[') ++comment_depth;
                else if (c == ']') --comment_depth;
                continue;
            }
            if (active_quote != '\0') {
                if (c == active_quote) {
                    if (c == '\'' && i + 1 < raw.size() && raw[i + 1] == '\'') {
                        ++i;
                    } else {
                        active_quote = '\0';
                    }
                }
                continue;
            }
            if (c == '[') {
                ++comment_depth;
                continue;
            }
            if (c == '\'' || c == '"') {
                active_quote = c;
                continue;
            }
            bool boundary_before = (i == 0 || std::isspace(static_cast<unsigned char>(raw[i - 1])) || raw[i - 1] == ';');
            if (boundary_before && match_ci_at(i, "BEGIN")) {
                size_t p = i + 5;
                if (p < raw.size() && std::isspace(static_cast<unsigned char>(raw[p]))) {
                    while (p < raw.size() && std::isspace(static_cast<unsigned char>(raw[p]))) ++p;
                    if (match_ci_at(p, "HOMOLOGY")) {
                        size_t after = p + 8;
                        if (after == raw.size() || raw[after] == ';' ||
                            std::isspace(static_cast<unsigned char>(raw[after]))) {
                            return true;
                        }
                    }
                }
            }
        }
        return false;
    }

    static bool is_hdb_file(const std::string& path) {
        auto dot = path.find_last_of('.');
        if (dot != std::string::npos) {
            std::string ext = path.substr(dot + 1);
            std::transform(ext.begin(), ext.end(), ext.begin(),
                           [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
            if (ext == "hdb" || ext == "sdb" || ext == "sqlite" || ext == "db") {
                return true;
            }
        }
        std::ifstream f(path, std::ios::binary);
        if (!f.is_open()) return false;
        char hdr[16] = {};
        f.read(hdr, 16);
        if (f.gcount() == 16) {
            static const char sqlite_magic[16] = {
                'S','Q','L','i','t','e',' ','f','o','r','m','a','t',' ','3','\0'
            };
            if (std::equal(std::begin(hdr), std::end(hdr), std::begin(sqlite_magic))) {
                return true;
            }
        }
        return false;
    }

    static HierarchicalArchive from_hnex_str(const std::string& text) {
        // Locate BEGIN HOMOLOGY; outside comments and quotes, then read statements up to matching END;
        int comment_depth = 0;
        char active_quote = '\0';
        size_t hom_start = std::string::npos;
        auto ci_eq = [](char a, char b) {
            return std::toupper(static_cast<unsigned char>(a)) ==
                   std::toupper(static_cast<unsigned char>(b));
        };
        auto match_ci_at = [&](size_t pos, std::string_view word) -> bool {
            if (pos + word.size() > text.size()) return false;
            for (size_t j = 0; j < word.size(); ++j) {
                if (!ci_eq(text[pos + j], word[j])) return false;
            }
            return true;
        };

        for (size_t i = 0; i < text.size(); ++i) {
            char c = text[i];
            if (comment_depth > 0) {
                if (c == '[') ++comment_depth;
                else if (c == ']') --comment_depth;
                continue;
            }
            if (active_quote != '\0') {
                if (c == active_quote) {
                    if (c == '\'' && i + 1 < text.size() && text[i + 1] == '\'') {
                        ++i;
                    } else {
                        active_quote = '\0';
                    }
                }
                continue;
            }
            if (c == '[') {
                ++comment_depth;
                continue;
            }
            if (c == '\'' || c == '"') {
                active_quote = c;
                continue;
            }
            bool boundary_before = (i == 0 || std::isspace(static_cast<unsigned char>(text[i - 1])) || text[i - 1] == ';');
            if (boundary_before && match_ci_at(i, "BEGIN")) {
                size_t p = i + 5;
                if (p < text.size() && std::isspace(static_cast<unsigned char>(text[p]))) {
                    while (p < text.size() && std::isspace(static_cast<unsigned char>(text[p]))) ++p;
                    if (match_ci_at(p, "HOMOLOGY")) {
                        size_t after = p + 8;
                        while (after < text.size() && std::isspace(static_cast<unsigned char>(text[after]))) ++after;
                        if (after < text.size() && text[after] == ';') {
                            hom_start = after + 1;
                            break;
                        }
                    }
                }
            }
        }

        if (hom_start == std::string::npos) {
            throw std::runtime_error("Missing 'BEGIN HOMOLOGY;' block in .hnex input.");
        }

        HierarchicalArchive arch;
        bool saw_meta = false;
        std::map<size_t, HierarchicalComponent> comp_map;

        auto parse_statement = [&](std::string_view stmt) {
            std::string trimmed = detail::trim_copy(stmt);
            if (trimmed.empty()) return true; // continue
            std::string up_check = trimmed;
            std::transform(up_check.begin(), up_check.end(), up_check.begin(),
                           [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
            if (up_check == "END" || up_check == "ENDBLOCK") {
                return false; // stop
            }

            size_t i = 0;
            while (i < trimmed.size() && !std::isspace(static_cast<unsigned char>(trimmed[i]))) ++i;
            std::string tag = trimmed.substr(0, i);
            std::unordered_map<std::string, std::string> kv;

            while (i < trimmed.size()) {
                while (i < trimmed.size() && std::isspace(static_cast<unsigned char>(trimmed[i]))) ++i;
                if (i >= trimmed.size()) break;
                size_t k_start = i;
                while (i < trimmed.size() && trimmed[i] != '=') ++i;
                if (i >= trimmed.size()) {
                    throw std::runtime_error("Expected '=' in HOMOLOGY statement: " + trimmed.substr(0, 120));
                }
                std::string key = trimmed.substr(k_start, i - k_start);
                ++i; // skip '='
                if (i < trimmed.size() && trimmed[i] == '"') {
                    ++i;
                    size_t v_start = i;
                    while (i < trimmed.size() && trimmed[i] != '"') ++i;
                    if (i >= trimmed.size()) {
                        throw std::runtime_error("Unterminated quote in HOMOLOGY statement: " + tag);
                    }
                    kv[key] = detail::hnex_unescape(std::string_view(trimmed).substr(v_start, i - v_start));
                    ++i;
                } else {
                    size_t v_start = i;
                    while (i < trimmed.size() && !std::isspace(static_cast<unsigned char>(trimmed[i]))) ++i;
                    kv[key] = trimmed.substr(v_start, i - v_start);
                }
            }

            auto req_str = [&](const char* k) -> const std::string& {
                auto it = kv.find(k);
                if (it == kv.end()) {
                    throw std::runtime_error(std::string("Missing key '") + k + "' in HOMOLOGY " + tag + " statement");
                }
                return it->second;
            };

            if (tag == "META") {
                saw_meta = true;
                arch.format_version = static_cast<uint32_t>(detail::parse_usize_strict("version", req_str("version")));
                arch.mode = parse_squint_mode(req_str("mode"));
                arch.mito_tga_trp = detail::parse_bool_strict("mito_tga_trp", req_str("mito_tga_trp"));
                arch.raw_null_cohort_nats = detail::parse_scalar_strict("raw_null_nats", req_str("raw_null_nats"));
                arch.provenance_cohort_nats = detail::parse_scalar_strict("prov_nats", req_str("prov_nats"));
                arch.net_cohort_gain_nats = detail::parse_scalar_strict("net_gain_nats", req_str("net_gain_nats"));
            } else if (tag == "SEQ") {
                HierarchicalSeq s;
                s.seq_id = detail::parse_usize_strict("id", req_str("id"));
                s.name = req_str("name");
                s.comp_id = detail::parse_usize_strict("comp", req_str("comp"));
                s.local_seq_idx = detail::parse_usize_strict("local", req_str("local"));
                s.orig_offset = detail::parse_usize_strict("orig_offset", req_str("orig_offset"));
                s.seq_len = detail::parse_usize_strict("len", req_str("len"));
                s.raw_seq = req_str("raw");
                arch.seqs.push_back(std::move(s));
            } else if (tag == "COMP") {
                HierarchicalComponent c;
                c.comp_id = detail::parse_usize_strict("id", req_str("id"));
                c.root_node_id = detail::parse_usize_strict("root", req_str("root"));
                c.num_columns = detail::parse_usize_strict("n_cols", req_str("n_cols"));
                c.num_global_fine_cols = detail::parse_usize_strict("n_global", req_str("n_global"));
                c.num_clade_local_cols = detail::parse_usize_strict("n_clade", req_str("n_clade"));
                c.num_lineage_private_cols = detail::parse_usize_strict("n_priv", req_str("n_priv"));
                c.mean_core_posterior = detail::parse_scalar_strict("mean_p_core", req_str("mean_p_core"));
                c.seq_ids = detail::parse_usize_csv(req_str("seq_ids"));
                c.newick_tree = req_str("newick");
                comp_map[c.comp_id] = std::move(c);
            } else if (tag == "NODE") {
                size_t cid = detail::parse_usize_strict("comp", req_str("comp"));
                auto it = comp_map.find(cid);
                if (it == comp_map.end()) {
                    throw std::runtime_error("NODE record before COMP " + std::to_string(cid));
                }
                SquintTreeNode n;
                n.node_id = detail::parse_usize_strict("id", req_str("id"));
                n.is_leaf = detail::parse_bool_strict("leaf", req_str("leaf"));
                n.label = req_str("label");
                n.left_node_id = detail::parse_opt_usize_strict("left", req_str("left"));
                n.right_node_id = detail::parse_opt_usize_strict("right", req_str("right"));
                n.len_left = detail::parse_scalar_strict("len_l", req_str("len_l"));
                n.len_right = detail::parse_scalar_strict("len_r", req_str("len_r"));
                n.local_seq_idx = detail::parse_opt_usize_strict("seq", req_str("seq"));
                it->second.tree_nodes.push_back(std::move(n));
            } else if (tag == "BLOCK") {
                size_t cid = detail::parse_usize_strict("comp", req_str("comp"));
                auto it = comp_map.find(cid);
                if (it == comp_map.end()) {
                    throw std::runtime_error("BLOCK record before COMP " + std::to_string(cid));
                }
                HierarchicalBlock blk;
                blk.block_id = detail::parse_usize_strict("id", req_str("id"));
                blk.col_start = detail::parse_usize_strict("col_start", req_str("col_start"));
                blk.col_len = detail::parse_usize_strict("col_len", req_str("col_len"));
                blk.scale = parse_column_scale(req_str("scale"));
                blk.owner_node_id = detail::parse_usize_strict("owner", req_str("owner"));
                blk.segments = detail::parse_segments_str(req_str("segs"));
                blk.fine_posteriors = detail::parse_f64_csv(req_str("p_fine"));
                blk.bubble_posteriors = detail::parse_f64_csv(req_str("p_bub"));
                if (auto pc_it = kv.find("p_coding"); pc_it != kv.end() && !pc_it->second.empty()) {
                    blk.coding_posteriors = detail::parse_f64_csv(pc_it->second);
                }
                it->second.blocks.push_back(std::move(blk));
            } else if (tag == "BUBBLE") {
                size_t cid = detail::parse_usize_strict("comp", req_str("comp"));
                auto it = comp_map.find(cid);
                if (it == comp_map.end()) {
                    throw std::runtime_error("BUBBLE record before COMP " + std::to_string(cid));
                }
                HorizonBubbleRecord hb;
                hb.tree_merge_step = detail::parse_usize_strict("step", req_str("step"));
                hb.split_node_id = detail::parse_usize_strict("split", req_str("split"));
                hb.left_node_id = detail::parse_usize_strict("left_node", req_str("left_node"));
                hb.right_node_id = detail::parse_usize_strict("right_node", req_str("right_node"));
                hb.left_clade_size = detail::parse_usize_strict("l_size", req_str("l_size"));
                hb.right_clade_size = detail::parse_usize_strict("r_size", req_str("r_size"));
                hb.left_col_span = detail::parse_usize_strict("l_span", req_str("l_span"));
                hb.right_col_span = detail::parse_usize_strict("r_span", req_str("r_span"));
                hb.left_intervals = detail::parse_intervals_str(req_str("l_iv"));
                hb.right_intervals = detail::parse_intervals_str(req_str("r_iv"));
                const std::string& cls = req_str("class");
                hb.dominant_biophys_class = (cls == "-") ? std::string() : cls;
                hb.macro_biophys_gain_nats = detail::parse_scalar_strict("gain", req_str("gain"));
                hb.delta_hydropathy = detail::parse_scalar_strict("d_hydro", req_str("d_hydro"));
                hb.delta_charge = detail::parse_scalar_strict("d_chg", req_str("d_chg"));
                it->second.horizon_bubbles.push_back(std::move(hb));
            } else if (tag == "FS") {
                size_t cid = detail::parse_usize_strict("comp", req_str("comp"));
                auto it = comp_map.find(cid);
                if (it == comp_map.end()) {
                    throw std::runtime_error("FS record before COMP " + std::to_string(cid));
                }
                FrameshiftRecord fs;
                fs.seq_name = req_str("seq");
                fs.approx_codon_pos = detail::parse_usize_strict("codon_pos", req_str("codon_pos"));
                fs.nt_pos = detail::parse_usize_strict("nt_pos", req_str("nt_pos"));
                fs.phase_shift = detail::parse_usize_strict("shift", req_str("shift"));
                fs.mdl_gain_nats = detail::parse_scalar_strict("gain", req_str("gain"));
                it->second.frameshifts_repaired.push_back(std::move(fs));
            }
            // Forward compatibility: unknown statement tags are ignored cleanly.
            return true;
        };

        // Scan `;`-terminated statements inside BEGIN HOMOLOGY; respecting `"..."` quotes
        bool in_quote = false;
        size_t stmt_start = hom_start;
        for (size_t i = hom_start; i < text.size(); ++i) {
            char c = text[i];
            if (in_quote) {
                if (c == '"') in_quote = false;
                continue;
            }
            if (c == '"') {
                in_quote = true;
            } else if (c == ';') {
                if (!parse_statement(std::string_view(text).substr(stmt_start, i - stmt_start))) {
                    break;
                }
                stmt_start = i + 1;
            }
        }
        if (stmt_start < text.size() && !in_quote) {
            std::string rem = detail::trim_copy(std::string_view(text).substr(stmt_start));
            if (!rem.empty()) {
                (void)parse_statement(rem);
            }
        }

        if (!saw_meta) {
            throw std::runtime_error("Missing META statement inside BEGIN HOMOLOGY block.");
        }

        std::sort(arch.seqs.begin(), arch.seqs.end(),
                  [](const HierarchicalSeq& a, const HierarchicalSeq& b) { return a.seq_id < b.seq_id; });
        arch.components.reserve(comp_map.size());
        for (auto& [cid, comp] : comp_map) {
            (void)cid;
            std::sort(comp.tree_nodes.begin(), comp.tree_nodes.end(),
                      [](const SquintTreeNode& a, const SquintTreeNode& b) { return a.node_id < b.node_id; });
            std::sort(comp.blocks.begin(), comp.blocks.end(),
                      [](const HierarchicalBlock& a, const HierarchicalBlock& b) { return a.col_start < b.col_start; });
            arch.components.push_back(std::move(comp));
        }
        return arch;
    }

    static HierarchicalArchive from_hnex_file(const std::string& path) {
        std::string raw = Alignment::read_file_or_gzip(path);
        return from_hnex_str(raw);
    }

    // Implemented out-of-line in src/core/hierarchical_hdb.cpp so <sqlite3.h> never leaks into headers.
    static HierarchicalArchive from_hdb_file(
        const std::string& path,
        int component_filter = -1,
        const std::string& region_spec = "");

    static HierarchicalArchive load(
        const std::string& path,
        int component_filter = -1,
        const std::string& region_spec = "") {
        if (is_hdb_file(path)) {
            return from_hdb_file(path, component_filter, region_spec);
        }
        return from_hnex_file(path);
    }

    std::unordered_map<size_t, size_t> build_seq_id_index_map() const {
        std::unordered_map<size_t, size_t> mp;
        mp.reserve(seqs.size());
        for (size_t i = 0; i < seqs.size(); ++i) {
            mp[seqs[i].seq_id] = i;
        }
        return mp;
    }

    /// Compute directed leaf descendant bitmask [node_vec_idx][local_seq_idx] for a component's tree.
    static void compute_directed_leaf_descendants(
        const HierarchicalComponent& comp,
        std::unordered_map<size_t, size_t>& out_node_id_to_idx,
        std::vector<std::vector<uint8_t>>& out_desc
    ) {
        const size_t n_nodes = comp.tree_nodes.size();
        const size_t m = comp.seq_ids.size();
        out_node_id_to_idx.clear();
        out_node_id_to_idx.reserve(n_nodes);
        for (size_t i = 0; i < n_nodes; ++i) {
            out_node_id_to_idx[comp.tree_nodes[i].node_id] = i;
        }
        out_desc.assign(n_nodes, std::vector<uint8_t>(m, 0));
        std::vector<uint8_t> done(n_nodes, 0);

        auto fill = [&](auto& self, size_t nid) -> void {
            auto it = out_node_id_to_idx.find(nid);
            if (it == out_node_id_to_idx.end()) return;
            const size_t idx = it->second;
            if (done[idx]) return;
            done[idx] = 1;
            const auto& rec = comp.tree_nodes[idx];
            if (rec.is_leaf) {
                if (rec.local_seq_idx >= 0 && static_cast<size_t>(rec.local_seq_idx) < m) {
                    out_desc[idx][static_cast<size_t>(rec.local_seq_idx)] = 1;
                }
            } else {
                if (rec.left_node_id >= 0) {
                    size_t lid = static_cast<size_t>(rec.left_node_id);
                    self(self, lid);
                    auto lit = out_node_id_to_idx.find(lid);
                    if (lit != out_node_id_to_idx.end()) {
                        for (size_t t = 0; t < m; ++t) out_desc[idx][t] |= out_desc[lit->second][t];
                    }
                }
                if (rec.right_node_id >= 0) {
                    size_t rid = static_cast<size_t>(rec.right_node_id);
                    self(self, rid);
                    auto rit = out_node_id_to_idx.find(rid);
                    if (rit != out_node_id_to_idx.end()) {
                        for (size_t t = 0; t < m; ++t) out_desc[idx][t] |= out_desc[rit->second][t];
                    }
                }
            }
        };

        for (const auto& rec : comp.tree_nodes) {
            fill(fill, rec.node_id);
        }
    }

    /// Reconstruct single-quoted Newick from rooted SQUINT `tree_nodes`, resolving leaves via
    /// `local_seq_idx -> comp.seq_ids[local_seq_idx] -> seqs` (Invariant 3) so exact taxon names
    /// (including spaces, colons, apostrophes) are preserved. Optionally filters/contracts to `keep_leaf`.
    std::string build_quoted_newick_for_component(
        const HierarchicalComponent& comp,
        const std::vector<bool>* keep_leaf = nullptr
    ) const {
        if (comp.tree_nodes.empty()) {
            return comp.newick_tree;
        }
        auto sid_map = build_seq_id_index_map();
        const size_t m = comp.seq_ids.size();
        std::unordered_map<size_t, size_t> node_idx_map;
        node_idx_map.reserve(comp.tree_nodes.size());
        for (size_t i = 0; i < comp.tree_nodes.size(); ++i) {
            node_idx_map[comp.tree_nodes[i].node_id] = i;
        }

        auto leaf_name_for = [&](const SquintTreeNode& nd) -> std::string {
            if (nd.local_seq_idx >= 0 && static_cast<size_t>(nd.local_seq_idx) < m) {
                size_t sid = comp.seq_ids[static_cast<size_t>(nd.local_seq_idx)];
                auto sit = sid_map.find(sid);
                if (sit != sid_map.end()) {
                    return seqs[sit->second].name;
                }
            }
            return nd.label;
        };

        auto walk = [&](auto& self, size_t nid) -> std::pair<bool, std::pair<std::string, Scalar>> {
            auto it = node_idx_map.find(nid);
            if (it == node_idx_map.end()) return {false, {"", 0.0}};
            const auto& rec = comp.tree_nodes[it->second];
            if (rec.is_leaf) {
                if (keep_leaf != nullptr) {
                    if (rec.local_seq_idx < 0 || static_cast<size_t>(rec.local_seq_idx) >= keep_leaf->size() ||
                        !(*keep_leaf)[static_cast<size_t>(rec.local_seq_idx)]) {
                        return {false, {"", 0.0}};
                    }
                }
                return {true, {Tree::quote_newick_label(leaf_name_for(rec)), 0.0}};
            }

            std::vector<std::pair<std::string, Scalar>> kept;
            if (rec.left_node_id >= 0) {
                auto sub = self(self, static_cast<size_t>(rec.left_node_id));
                if (sub.first) {
                    sub.second.second += std::max<Scalar>(0.0, rec.len_left);
                    kept.push_back(std::move(sub.second));
                }
            }
            if (rec.right_node_id >= 0) {
                auto sub = self(self, static_cast<size_t>(rec.right_node_id));
                if (sub.first) {
                    sub.second.second += std::max<Scalar>(0.0, rec.len_right);
                    kept.push_back(std::move(sub.second));
                }
            }
            if (kept.empty()) return {false, {"", 0.0}};
            if (kept.size() == 1) {
                return {true, std::move(kept[0])};
            }
            std::ostringstream oss;
            oss << "(";
            for (size_t i = 0; i < kept.size(); ++i) {
                if (i > 0) oss << ",";
                oss << kept[i].first << ":" << std::setprecision(10) << kept[i].second;
            }
            oss << ")" << Tree::quote_newick_label(rec.label);
            return {true, {oss.str(), 0.0}};
        };

        auto res = walk(walk, comp.root_node_id);
        if (!res.first || res.second.first.empty()) {
            return comp.newick_tree;
        }
        return res.second.first + ";";
    }

    static bool parse_region_spec(
        const std::string& spec,
        SquintMode mode,
        std::string& out_seq_name,
        size_t& out_start1,
        size_t& out_end1
    ) {
        if (spec.empty()) return false;
        std::string work = spec;
        bool nt_coords = false;
        if (work.size() > 3 &&
            (work[0] == 'n' || work[0] == 'N') &&
            (work[1] == 't' || work[1] == 'T') &&
            work[2] == ':') {
            nt_coords = true;
            work = work.substr(3);
        }
        size_t col = work.rfind(':');
        if (col == std::string::npos) {
            throw std::runtime_error("Invalid --region '" + spec + "'. Expected <seq>:<start>-<end> (or nt:<seq>:<start>-<end>).");
        }
        out_seq_name = work.substr(0, col);
        std::string range = work.substr(col + 1);
        size_t dash = range.find('-');
        if (dash == std::string::npos) {
            throw std::runtime_error("Invalid --region range '" + range + "'. Expected <start>-<end>.");
        }
        size_t s1 = detail::parse_usize_strict("region start", range.substr(0, dash));
        size_t e1 = detail::parse_usize_strict("region end", range.substr(dash + 1));
        if (s1 == 0 || e1 < s1) {
            throw std::runtime_error("Region coordinates must be 1-based inclusive with start <= end: '" + spec + "'");
        }
        if (nt_coords && mode == SquintMode::Codon) {
            out_start1 = (s1 - 1) / 3 + 1;
            out_end1 = (e1 - 1) / 3 + 1;
        } else {
            out_start1 = s1;
            out_end1 = e1;
        }
        return true;
    }

    static std::pair<size_t, size_t> compute_region_col_window(
        const HierarchicalComponent& comp,
        const std::vector<HierarchicalSeq>& all_seqs,
        const std::unordered_map<size_t, size_t>& sid_map,
        const std::string& seq_name,
        size_t start1,
        size_t end1
    ) {
        size_t old_loc = std::numeric_limits<size_t>::max();
        const HierarchicalSeq* anchor = nullptr;
        for (size_t t = 0; t < comp.seq_ids.size(); ++t) {
            auto sit = sid_map.find(comp.seq_ids[t]);
            if (sit != sid_map.end() && all_seqs[sit->second].name == seq_name) {
                old_loc = t;
                anchor = &all_seqs[sit->second];
                break;
            }
        }
        if (anchor == nullptr) {
            throw std::runtime_error("Region sequence '" + seq_name + "' not found in component " + std::to_string(comp.comp_id));
        }
        size_t q_lo = (start1 - 1 > anchor->orig_offset) ? (start1 - 1 - anchor->orig_offset) : 0;
        size_t q_hi = (end1 > anchor->orig_offset) ? std::min(end1 - anchor->orig_offset, anchor->seq_len) : 0;
        if (q_lo >= q_hi) {
            throw std::runtime_error("Region " + seq_name + ":" + std::to_string(start1) + "-" + std::to_string(end1) +
                                     " does not overlap stored span.");
        }

        size_t col_min = std::numeric_limits<size_t>::max();
        size_t col_max = 0;
        for (const auto& blk : comp.blocks) {
            for (const auto& seg : blk.segments) {
                if (seg.local_seq_idx == old_loc && seg.end_pos > q_lo && seg.start_pos < q_hi) {
                    size_t off_lo = (q_lo > seg.start_pos) ? (q_lo - seg.start_pos) : 0;
                    size_t off_hi = std::min(q_hi, seg.end_pos) - seg.start_pos;
                    col_min = std::min(col_min, blk.col_start + off_lo);
                    col_max = std::max(col_max, blk.col_start + off_hi);
                }
            }
        }
        if (col_min >= col_max) {
            throw std::runtime_error("No homology blocks overlap region " + seq_name + ":" +
                                     std::to_string(start1) + "-" + std::to_string(end1));
        }

        // Expand window to include full Horizon Bubble partners if anchor interval overlaps a bubble
        for (const auto& hb : comp.horizon_bubbles) {
            bool hits = false;
            auto check_hits = [&](const std::vector<SeqTokenInterval>& ivs) {
                for (const auto& iv : ivs) {
                    if (iv.local_seq_idx == old_loc && iv.start_token + iv.len_tokens > q_lo && iv.start_token < q_hi) {
                        hits = true;
                        break;
                    }
                }
            };
            check_hits(hb.left_intervals);
            if (!hits) check_hits(hb.right_intervals);
            if (hits) {
                auto expand_ivs = [&](const std::vector<SeqTokenInterval>& ivs) {
                    for (const auto& iv : ivs) {
                        size_t iv_end = iv.start_token + iv.len_tokens;
                        for (const auto& blk : comp.blocks) {
                            for (const auto& seg : blk.segments) {
                                if (seg.local_seq_idx == iv.local_seq_idx &&
                                    seg.end_pos > iv.start_token && seg.start_pos < iv_end) {
                                    size_t off_lo = (iv.start_token > seg.start_pos) ? (iv.start_token - seg.start_pos) : 0;
                                    size_t off_hi = std::min(iv_end, seg.end_pos) - seg.start_pos;
                                    col_min = std::min(col_min, blk.col_start + off_lo);
                                    col_max = std::max(col_max, blk.col_start + off_hi);
                                }
                            }
                        }
                    }
                };
                expand_ivs(hb.left_intervals);
                expand_ivs(hb.right_intervals);
            }
        }

        return {col_min, col_max};
    }

    static std::shared_ptr<const GeneticCode> resolve_effective_code(
        const HierarchicalArchive& arch,
        std::shared_ptr<const GeneticCode> gcode,
        bool allow_auto_mito
    ) {
        if (!gcode) {
            if (arch.mito_tga_trp && allow_auto_mito) {
                return GeneticCodeRegistry::instance().get("Mold-Protozoan-mtDNA");
            }
            return GeneticCode::universal();
        }
        if (arch.mito_tga_trp && allow_auto_mito &&
            (gcode->name == "Universal" || gcode->id == 0)) {
            return GeneticCodeRegistry::instance().get("Mold-Protozoan-mtDNA");
        }
        return gcode;
    }

    /// Resolve internal clade node in unrooted `tree` matching directed `leaf_names` using
    /// SplitMix64 Zobrist XOR hashing + exact clade-size verification (handling unrooted complement splits).
    static int32_t find_unrooted_split_node_by_zobrist(
        const Tree& tree,
        const Alignment& aln,
        const std::vector<std::string>& clade_leaf_names
    ) {
        const size_t N = aln.num_taxa;
        if (N == 0 || clade_leaf_names.empty() || clade_leaf_names.size() >= N) {
            return INVALID_INDEX;
        }
        auto splitmix = [](uint64_t x) -> uint64_t {
            uint64_t z = x * 0x9E3779B97F4A7C15ULL;
            z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
            z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
            return z ^ (z >> 31);
        };
        std::vector<uint64_t> tax_z(N, 0ULL);
        uint64_t all_xor = 0ULL;
        for (size_t t = 0; t < N; ++t) {
            tax_z[t] = splitmix(t + 1);
            all_xor ^= tax_z[t];
        }
        uint64_t target_h = 0ULL;
        size_t target_sz = 0;
        for (const auto& nm : clade_leaf_names) {
            size_t t = LikelihoodEngine::find_taxon_index(aln, nm);
            if (t < N) {
                target_h ^= tax_z[t];
                ++target_sz;
            }
        }
        if (target_sz == 0 || target_sz >= N) return INVALID_INDEX;
        uint64_t comp_h = target_h ^ all_xor;
        size_t comp_sz = N - target_sz;

        auto l2t = LikelihoodEngine::build_leaf_to_taxon_map(tree, aln);
        std::vector<uint64_t> node_h(tree.num_nodes(), 0ULL);
        std::vector<size_t> node_sz(tree.num_nodes(), 0);
        for (int32_t nid : tree.post_order) {
            if (nid < 0 || static_cast<size_t>(nid) >= tree.num_nodes()) continue;
            if (tree.nodes[nid].is_leaf) {
                if (static_cast<size_t>(nid) < l2t.size() && l2t[nid] < N) {
                    node_h[nid] = tax_z[l2t[nid]];
                    node_sz[nid] = 1;
                }
            } else {
                for (int32_t ch : tree.nodes[nid].children) {
                    if (ch >= 0 && static_cast<size_t>(ch) < node_h.size()) {
                        node_h[nid] ^= node_h[ch];
                        node_sz[nid] += node_sz[ch];
                    }
                }
            }
            if (nid != tree.root_id) {
                if ((node_sz[nid] == target_sz && node_h[nid] == target_h) ||
                    (node_sz[nid] == comp_sz && node_h[nid] == comp_h)) {
                    return nid;
                }
            }
        }
        return INVALID_INDEX;
    }

    Alignment materialize_component(
        size_t comp_idx,
        const MaterializeOptions& opts = MaterializeOptions{},
        std::shared_ptr<const GeneticCode> gcode = nullptr
    ) const {
        if (components.empty()) {
            throw std::runtime_error("HierarchicalArchive contains zero homology components.");
        }
        size_t chosen_idx = comp_idx;
        if (opts.component_id >= 0) {
            bool found = false;
            for (size_t i = 0; i < components.size(); ++i) {
                if (components[i].comp_id == static_cast<size_t>(opts.component_id)) {
                    chosen_idx = i;
                    found = true;
                    break;
                }
            }
            if (!found) {
                throw std::runtime_error("Requested --component " + std::to_string(opts.component_id) + " not found in archive.");
            }
        } else if (chosen_idx >= components.size()) {
            throw std::runtime_error("Component index " + std::to_string(chosen_idx) + " out of range.");
        }

        const auto& comp = components[chosen_idx];
        const size_t step = squint_token_step(mode);
        const size_t m = comp.seq_ids.size();
        if (m == 0) {
            throw std::runtime_error("Component " + std::to_string(comp.comp_id) + " contains 0 sequences.");
        }

        // Strict biological sequence mode guards before emitting codons
        if (!opts.allow_non_codon && opts.do_finalize && !opts.as_nucleotide) {
            if (mode == SquintMode::Protein) {
                throw std::runtime_error(
                    "Cannot run codon/nucleotide phylogenetic selection on SQUINT 'mode=protein' archive (" +
                    std::to_string(m) + " taxa). Use HorizonBubbleAnalyzer or pass codon CDS input to squint."
                );
            }
            if (mode == SquintMode::Dna) {
                throw std::runtime_error(
                    "Cannot run codon selection model on SQUINT 'mode=dna' archive without codon alignment. "
                    "Re-align coding sequences with 'squint --mode codon' or load via nucleotide loader."
                );
            }
            if (mode == SquintMode::Hybrid && !opts.coding_blocks_only) {
                throw std::runtime_error(
                    "SQUINT 'mode=hybrid' archives have step=1 nucleotide/exon-intron coordinates. "
                    "Pass --coding-blocks (with valid 3-nt p_coding exons) or run a nucleotide model."
                );
            }
        }

        auto sid_map = build_seq_id_index_map();
        std::unordered_map<size_t, size_t> node_idx_map;
        std::vector<std::vector<uint8_t>> desc;
        compute_directed_leaf_descendants(comp, node_idx_map, desc);

        std::vector<bool> keep_leaf(m, true);
        if (!opts.clade_label.empty()) {
            size_t target_nid = std::numeric_limits<size_t>::max();
            for (const auto& nd : comp.tree_nodes) {
                if (nd.label == opts.clade_label) {
                    target_nid = nd.node_id;
                    break;
                }
            }
            if (target_nid == std::numeric_limits<size_t>::max()) {
                try {
                    size_t parsed = detail::parse_usize_strict("clade", opts.clade_label);
                    if (node_idx_map.count(parsed) > 0) target_nid = parsed;
                } catch (...) {}
            }
            if (target_nid == std::numeric_limits<size_t>::max() || node_idx_map.count(target_nid) == 0) {
                throw std::runtime_error("Clade '" + opts.clade_label + "' not found in component " + std::to_string(comp.comp_id));
            }
            const size_t nidx = node_idx_map.at(target_nid);
            for (size_t t = 0; t < m; ++t) {
                if (!desc[nidx][t]) keep_leaf[t] = false;
            }
        }
        if (!opts.taxa_filter.empty()) {
            std::unordered_set<std::string> allowed(opts.taxa_filter.begin(), opts.taxa_filter.end());
            for (size_t t = 0; t < m; ++t) {
                const auto& sq = seqs[sid_map.at(comp.seq_ids[t])];
                if (allowed.count(sq.name) == 0) {
                    keep_leaf[t] = false;
                }
            }
        }

        std::vector<size_t> kept_old_locs;
        std::vector<int64_t> old_to_new_loc(m, -1);
        for (size_t t = 0; t < m; ++t) {
            if (keep_leaf[t]) {
                old_to_new_loc[t] = static_cast<int64_t>(kept_old_locs.size());
                kept_old_locs.push_back(t);
            }
        }
        if (kept_old_locs.empty()) {
            throw std::runtime_error("Zero taxa remain after applying hierarchical clade/taxa filters.");
        }

        size_t win_lo = 0;
        size_t win_hi = comp.num_columns;
        if (!opts.region_spec.empty()) {
            std::string r_seq;
            size_t s1 = 0, e1 = 0;
            if (parse_region_spec(opts.region_spec, mode, r_seq, s1, e1)) {
                auto [clo, chi] = compute_region_col_window(comp, seqs, sid_map, r_seq, s1, e1);
                win_lo = clo;
                win_hi = chi;
            }
        }

        const size_t new_m = kept_old_locs.size();
        const std::string gap_tok(step, '-');
        std::vector<std::string> rows(new_m);

        auto meta = std::make_shared<HierarchicalComponentMeta>();
        meta->format_version = format_version;
        meta->mode = mode;
        meta->mito_tga_trp = mito_tga_trp;
        meta->components_total = components.size();
        meta->component_id = comp.comp_id;
        meta->root_node_id = comp.root_node_id;
        meta->num_columns = comp.num_columns;
        meta->num_global_fine_cols = comp.num_global_fine_cols;
        meta->num_clade_local_cols = comp.num_clade_local_cols;
        meta->num_lineage_private_cols = comp.num_lineage_private_cols;
        meta->mean_core_posterior = comp.mean_core_posterior;
        meta->tree_nodes = comp.tree_nodes;
        meta->horizon_bubbles = comp.horizon_bubbles;
        meta->frameshifts_repaired = comp.frameshifts_repaired;
        meta->component_seqs.reserve(m);
        for (size_t t = 0; t < m; ++t) {
            meta->component_seqs.push_back(seqs[sid_map.at(comp.seq_ids[t])]);
        }

        std::vector<Scalar> post_vec;
        std::vector<size_t> part_id_vec;

        // Deterministic (scale, owner_node_id) partition tag map
        std::map<std::pair<ColumnScale, size_t>, size_t> part_tag_map;
        auto get_part_tag = [&](ColumnScale sc, size_t oid) -> size_t {
            if (sc == ColumnScale::GlobalFine) return 0;
            auto key = std::make_pair(sc, oid);
            auto it = part_tag_map.find(key);
            if (it != part_tag_map.end()) return it->second;
            size_t nid = part_tag_map.size() + 1;
            part_tag_map[key] = nid;
            return nid;
        };

        std::vector<std::string> node_label_cache;
        auto label_for_node = [&](size_t nid) -> std::string {
            auto it = node_idx_map.find(nid);
            if (it != node_idx_map.end() && !comp.tree_nodes[it->second].label.empty()) {
                return comp.tree_nodes[it->second].label;
            }
            return "node_" + std::to_string(nid);
        };
        auto leaves_for_owner = [&](size_t oid) -> std::vector<std::string> {
            std::vector<std::string> res;
            auto it = node_idx_map.find(oid);
            if (it == node_idx_map.end()) return res;
            const size_t nidx = it->second;
            for (size_t t = 0; t < m; ++t) {
                if (keep_leaf[t] && desc[nidx][t]) {
                    res.push_back(seqs[sid_map.at(comp.seq_ids[t])].name);
                }
            }
            return res;
        };

        for (const auto& blk : comp.blocks) {
            if (opts.scale_filter == SquintScaleFilter::GlobalCoreOnly && blk.scale != ColumnScale::GlobalFine) {
                continue;
            }
            if (opts.scale_filter == SquintScaleFilter::CladeLocalOnly && blk.scale != ColumnScale::CladeLocalFine) {
                continue;
            }
            const size_t ov_lo = std::max(win_lo, blk.col_start);
            const size_t ov_hi = std::min(win_hi, blk.col_start + blk.col_len);
            if (ov_lo >= ov_hi) continue;

            // Pre-index segments matching surviving taxa
            std::vector<std::pair<size_t, std::pair<size_t, size_t>>> active_segs; // (new_loc, (seq_idx_in_arch, start_pos))
            for (const auto& seg : blk.segments) {
                if (seg.local_seq_idx < m && old_to_new_loc[seg.local_seq_idx] >= 0) {
                    active_segs.push_back({
                        static_cast<size_t>(old_to_new_loc[seg.local_seq_idx]),
                        {sid_map.at(seg.seq_id), seg.start_pos}
                    });
                }
            }
            if (active_segs.empty()) continue;

            const size_t pid = get_part_tag(blk.scale, blk.owner_node_id);
            const std::string owner_lbl = (blk.scale == ColumnScale::GlobalFine) ? std::string() : label_for_node(blk.owner_node_id);
            std::vector<std::string> owner_lvs = (blk.scale == ColumnScale::GlobalFine) ? std::vector<std::string>{} : leaves_for_owner(blk.owner_node_id);

            std::vector<const std::string*> tok_src(new_m, nullptr);
            std::vector<size_t> tok_start(new_m, 0);
            for (const auto& [new_loc, src] : active_segs) {
                tok_src[new_loc] = &seqs[src.first].raw_seq;
                tok_start[new_loc] = src.second;
            }

            for (size_t col_abs = ov_lo; col_abs < ov_hi; ++col_abs) {
                const size_t off = col_abs - blk.col_start;
                const Scalar pp = (off < blk.fine_posteriors.size()) ? blk.fine_posteriors[off] : 1.0;
                if (pp < opts.min_posterior) continue;
                if (opts.coding_blocks_only && mode == SquintMode::Hybrid) {
                    const Scalar pc = (off < blk.coding_posteriors.size()) ? blk.coding_posteriors[off] : 0.0;
                    if (pc < 0.5) continue;
                }

                for (size_t t = 0; t < new_m; ++t) {
                    if (tok_src[t] != nullptr) {
                        const size_t pos_byte = (tok_start[t] + off) * step;
                        const auto& rs = *tok_src[t];
                        if (pos_byte + step <= rs.size()) {
                            rows[t].append(rs, pos_byte, step);
                        } else {
                            rows[t].append(gap_tok);
                        }
                    } else {
                        rows[t].append(gap_tok);
                    }
                }

                meta->orig_col_map.push_back(col_abs);
                meta->site_scales.push_back(blk.scale);
                meta->site_owner_nodes.push_back(blk.owner_node_id);
                meta->site_owner_labels.push_back(owner_lbl);
                meta->site_owner_leaves.push_back(owner_lvs);
                post_vec.push_back(pp);
                part_id_vec.push_back(pid);
            }
        }

        if (meta->orig_col_map.empty()) {
            throw std::runtime_error("Hierarchical component " + std::to_string(comp.comp_id) +
                                     " has 0 surviving columns after filtering.");
        }

        Alignment aln;
        for (size_t i = 0; i < new_m; ++i) {
            const size_t old_loc = kept_old_locs[i];
            const auto& sq = seqs[sid_map.at(comp.seq_ids[old_loc])];
            aln.add_sequence(sq.name, std::move(rows[i]));
        }

        if (new_m == m) {
            aln.embedded_tree_newick = build_quoted_newick_for_component(comp, nullptr);
        } else if (new_m >= 2) {
            aln.embedded_tree_newick = build_quoted_newick_for_component(comp, &keep_leaf);
        }

        aln.site_homology_posteriors = std::move(post_vec);
        aln.site_partition_ids = std::move(part_id_vec);
        aln.hierarchical_meta = meta;
        aln.num_taxa = aln.sequences.size();
        aln.num_nucleotides = aln.sequences.empty() ? 0 : aln.sequences[0].raw_seq.size();

        auto eff_code = resolve_effective_code(*this, gcode, opts.allow_auto_mito_code);
        aln.code = eff_code;

        if (opts.do_finalize) {
            if (opts.as_nucleotide) {
                aln.finalize_nucleotide();
                aln.apply_homology_weights(opts.weight_homology);
            } else if (mode == SquintMode::Hybrid) {
                if (aln.num_nucleotides == 0 || (aln.num_nucleotides % 3) != 0) {
                    throw std::runtime_error(
                        "Extracted coding blocks in SQUINT 'mode=hybrid' have length " +
                        std::to_string(aln.num_nucleotides) + " nt (not a positive multiple of 3); cannot run codon model."
                    );
                }
                aln.finalize(eff_code);
                aln.apply_homology_weights(opts.weight_homology);
            } else {
                aln.finalize(eff_code);
                aln.apply_homology_weights(opts.weight_homology);
            }
        }
        return aln;
    }

    StratifiedCohort materialize_stratified_partitions(
        size_t comp_idx,
        const Tree& fitted_backbone_tree,
        const Alignment& full_comp_aln,
        const StratifiedOptions& opts = StratifiedOptions{}
    ) const {
        if (comp_idx >= components.size()) {
            throw std::runtime_error("Component index out of range in materialize_stratified_partitions.");
        }
        if (mode != SquintMode::Codon && mode != SquintMode::Hybrid) {
            throw std::runtime_error("Stratified codon partitioning requires SQUINT codon (or frame-valid coding hybrid) mode.");
        }
        const auto& comp = components[comp_idx];
        const size_t step = squint_token_step(mode);
        const size_t m = comp.seq_ids.size();
        auto sid_map = build_seq_id_index_map();

        std::unordered_map<size_t, size_t> node_idx_map;
        std::vector<std::vector<uint8_t>> desc;
        compute_directed_leaf_descendants(comp, node_idx_map, desc);

        auto label_for_node = [&](size_t nid) -> std::string {
            auto it = node_idx_map.find(nid);
            if (it != node_idx_map.end() && !comp.tree_nodes[it->second].label.empty()) {
                return comp.tree_nodes[it->second].label;
            }
            return "node_" + std::to_string(nid);
        };

        std::shared_ptr<const GeneticCode> gcode =
            full_comp_aln.code ? full_comp_aln.code : resolve_effective_code(*this, nullptr, true);

        StratifiedCohort cohort;

        // Collect normalized positional nucleotide counts [3][4] per column on any subset of taxa `leaf_locs`
        auto build_sub_alignment = [&](
            const std::vector<size_t>& leaf_locs,
            const std::vector<std::pair<const HierarchicalBlock*, size_t>>& cols_list,
            std::vector<size_t>& out_comp_cols,
            Eigen::Matrix<Scalar, 3, 4>& out_norm_pos_counts
        ) -> Alignment {
            const size_t k_taxa = leaf_locs.size();
            std::vector<int64_t> old_to_sub(m, -1);
            for (size_t i = 0; i < k_taxa; ++i) {
                old_to_sub[leaf_locs[i]] = static_cast<int64_t>(i);
            }

            std::vector<std::string> rows(k_taxa);
            std::vector<Scalar> post_vec;
            out_comp_cols.clear();
            out_norm_pos_counts.setZero();

            auto sub_meta = std::make_shared<HierarchicalComponentMeta>();
            sub_meta->format_version = format_version;
            sub_meta->mode = mode;
            sub_meta->mito_tga_trp = mito_tga_trp;
            sub_meta->components_total = components.size();
            sub_meta->component_id = comp.comp_id;
            sub_meta->root_node_id = comp.root_node_id;
            sub_meta->num_columns = comp.num_columns;
            sub_meta->num_global_fine_cols = comp.num_global_fine_cols;
            sub_meta->num_clade_local_cols = comp.num_clade_local_cols;
            sub_meta->num_lineage_private_cols = comp.num_lineage_private_cols;
            sub_meta->mean_core_posterior = comp.mean_core_posterior;

            std::vector<std::string> leaf_names;
            leaf_names.reserve(k_taxa);
            for (size_t loc : leaf_locs) {
                leaf_names.push_back(seqs[sid_map.at(comp.seq_ids[loc])].name);
            }

            const std::string gap_tok(3, '-');
            for (const auto& [blk_ptr, off] : cols_list) {
                const auto& blk = *blk_ptr;
                const size_t col_abs = blk.col_start + off;
                const Scalar pp = (off < blk.fine_posteriors.size()) ? blk.fine_posteriors[off] : 1.0;

                std::vector<const BlockSegment*> seg_by_sub(k_taxa, nullptr);
                for (const auto& seg : blk.segments) {
                    if (seg.local_seq_idx < m && old_to_sub[seg.local_seq_idx] >= 0) {
                        seg_by_sub[static_cast<size_t>(old_to_sub[seg.local_seq_idx])] = &seg;
                    }
                }

                std::array<std::array<Scalar, 4>, 3> col_counts{};
                std::array<Scalar, 3> col_totals{0.0, 0.0, 0.0};

                for (size_t st = 0; st < k_taxa; ++st) {
                    const BlockSegment* sp = seg_by_sub[st];
                    if (sp != nullptr) {
                        const auto& raw = seqs[sid_map.at(sp->seq_id)].raw_seq;
                        size_t byte_pos = (sp->start_pos + off) * step;
                        if (step == 3 && byte_pos + 3 <= raw.size()) {
                            rows[st].append(raw, byte_pos, 3);
                            for (int p = 0; p < 3; ++p) {
                                int8_t b = char_to_nuc(raw[byte_pos + static_cast<size_t>(p)]);
                                if (b >= 0 && b < 4) {
                                    col_counts[static_cast<size_t>(p)][static_cast<size_t>(b)] += 1.0;
                                    col_totals[static_cast<size_t>(p)] += 1.0;
                                }
                            }
                        } else {
                            rows[st].append(gap_tok);
                        }
                    } else {
                        rows[st].append(gap_tok);
                    }
                }

                // Unit-weight per-column normalization removes taxon-duplication pseudoreplication
                for (int p = 0; p < 3; ++p) {
                    if (col_totals[p] > 0.0) {
                        for (int b = 0; b < 4; ++b) {
                            out_norm_pos_counts(p, b) += col_counts[p][b] / col_totals[p];
                        }
                    }
                }

                out_comp_cols.push_back(col_abs);
                sub_meta->orig_col_map.push_back(col_abs);
                sub_meta->site_scales.push_back(blk.scale);
                sub_meta->site_owner_nodes.push_back(blk.owner_node_id);
                sub_meta->site_owner_labels.push_back(
                    (blk.scale == ColumnScale::GlobalFine) ? std::string() : label_for_node(blk.owner_node_id));
                sub_meta->site_owner_leaves.push_back(
                    (blk.scale == ColumnScale::GlobalFine) ? std::vector<std::string>{} : leaf_names);
                post_vec.push_back(pp);
            }

            Alignment sub_aln;
            for (size_t i = 0; i < k_taxa; ++i) {
                sub_aln.add_sequence(leaf_names[i], std::move(rows[i]));
            }
            sub_aln.site_homology_posteriors = std::move(post_vec);
            sub_aln.hierarchical_meta = sub_meta;
            sub_aln.code = gcode;
            sub_aln.finalize(gcode);
            sub_aln.apply_homology_weights(opts.weight_homology);
            return sub_aln;
        };

        auto norm_counts_to_smoothed_freqs = [](const Eigen::Matrix<Scalar, 3, 4>& counts) -> Eigen::Matrix<Scalar, 3, 4> {
            Eigen::Matrix<Scalar, 3, 4> freqs;
            for (int p = 0; p < 3; ++p) {
                Scalar row_sum = counts.row(p).sum() + 2.0; // +0.5 Laplace x 4 bases
                for (int b = 0; b < 4; ++b) {
                    freqs(p, b) = (counts(p, b) + 0.5) / row_sum;
                }
            }
            return freqs;
        };

        auto eval_pos_multinomial_ll = [](
            const Eigen::Matrix<Scalar, 3, 4>& counts,
            const Eigen::Matrix<Scalar, 3, 4>& freqs
        ) -> Scalar {
            Scalar ll = 0.0;
            for (int p = 0; p < 3; ++p) {
                for (int b = 0; b < 4; ++b) {
                    if (counts(p, b) > 0.0) {
                        ll += counts(p, b) * std::log(std::max<Scalar>(freqs(p, b), 1e-12));
                    }
                }
            }
            return ll;
        };

        // 1. Collect GlobalFine columns and CladeLocalFine blocks grouped by distinct directed leaf set
        std::vector<std::pair<const HierarchicalBlock*, size_t>> global_cols;
        std::map<std::vector<size_t>, std::vector<std::pair<size_t, std::pair<const HierarchicalBlock*, size_t>>>> clade_groups;
        // Key: sorted local_seq_idx vector of owning clade C_k
        std::map<std::vector<size_t>, std::vector<size_t>> group_owner_nodes;

        for (const auto& blk : comp.blocks) {
            if (blk.scale == ColumnScale::LineagePrivate) {
                continue;
            }
            for (size_t off = 0; off < blk.col_len; ++off) {
                Scalar pp = (off < blk.fine_posteriors.size()) ? blk.fine_posteriors[off] : 1.0;
                if (pp < opts.min_posterior) continue;
                if (opts.coding_blocks_only && mode == SquintMode::Hybrid) {
                    Scalar pc = (off < blk.coding_posteriors.size()) ? blk.coding_posteriors[off] : 0.0;
                    if (pc < 0.5) continue;
                }
                if (blk.scale == ColumnScale::GlobalFine) {
                    global_cols.emplace_back(&blk, off);
                } else if (blk.scale == ColumnScale::CladeLocalFine) {
                    std::vector<size_t> locs;
                    auto nit = node_idx_map.find(blk.owner_node_id);
                    if (nit != node_idx_map.end()) {
                        for (size_t t = 0; t < m; ++t) {
                            if (desc[nit->second][t]) locs.push_back(t);
                        }
                    }
                    // Fallback if NODE owner table absent: infer from segments present in this block
                    if (locs.empty()) {
                        for (const auto& seg : blk.segments) {
                            if (seg.local_seq_idx < m) locs.push_back(seg.local_seq_idx);
                        }
                        std::sort(locs.begin(), locs.end());
                        locs.erase(std::unique(locs.begin(), locs.end()), locs.end());
                    }
                    clade_groups[locs].push_back({blk.owner_node_id, {&blk, off}});
                    group_owner_nodes[locs].push_back(blk.owner_node_id);
                }
            }
        }

        // Partition 0: GlobalFine
        if (opts.include_global_core && !global_cols.empty()) {
            std::vector<size_t> all_locs(m);
            for (size_t t = 0; t < m; ++t) all_locs[t] = t;
            StratifiedPartition gp;
            gp.partition_id = "global_core";
            gp.scale = ColumnScale::GlobalFine;
            gp.owner_node_id = comp.root_node_id;
            gp.owner_clade_label = label_for_node(comp.root_node_id);
            for (size_t loc : all_locs) {
                gp.leaf_names.push_back(seqs[sid_map.at(comp.seq_ids[loc])].name);
            }
            Eigen::Matrix<Scalar, 3, 4> dummy_norm;
            gp.alignment = build_sub_alignment(all_locs, global_cols, gp.component_col_indices, dummy_norm);
            gp.tree = fitted_backbone_tree;
            gp.freq_source = "global_core_f3x4";
            cohort.partitions.push_back(std::move(gp));
            cohort.has_global_core = true;
        }

        // Helper for normalized GlobalFine counts restricted to a clade leaf set C_k
        auto global_counts_on_leaves = [&](const std::vector<size_t>& leaf_locs) -> Eigen::Matrix<Scalar, 3, 4> {
            Eigen::Matrix<Scalar, 3, 4> counts = Eigen::Matrix<Scalar, 3, 4>::Zero();
            std::vector<int64_t> old_to_sub(m, -1);
            for (size_t i = 0; i < leaf_locs.size(); ++i) old_to_sub[leaf_locs[i]] = static_cast<int64_t>(i);
            const size_t k_taxa = leaf_locs.size();
            for (const auto& [blk_ptr, off] : global_cols) {
                std::array<std::array<Scalar, 4>, 3> cc{};
                std::array<Scalar, 3> ct{0.0, 0.0, 0.0};
                for (const auto& seg : blk_ptr->segments) {
                    if (seg.local_seq_idx < m && old_to_sub[seg.local_seq_idx] >= 0) {
                        const auto& raw = seqs[sid_map.at(seg.seq_id)].raw_seq;
                        size_t byte_pos = (seg.start_pos + off) * step;
                        if (step == 3 && byte_pos + 3 <= raw.size()) {
                            for (int p = 0; p < 3; ++p) {
                                int8_t b = char_to_nuc(raw[byte_pos + static_cast<size_t>(p)]);
                                if (b >= 0 && b < 4) {
                                    cc[p][b] += 1.0;
                                    ct[p] += 1.0;
                                }
                            }
                        }
                    }
                }
                (void)k_taxa;
                for (int p = 0; p < 3; ++p) {
                    if (ct[p] > 0.0) {
                        for (int b = 0; b < 4; ++b) counts(p, b) += cc[p][b] / ct[p];
                    }
                }
            }
            return counts;
        };

        // Partitions 1..P: CladeLocalFine grouped by distinct owning leaf set C_k
        if (opts.include_clade_local) {
            std::unordered_set<std::string> used_pids;
            for (const auto& [locs, entries] : clade_groups) {
                const size_t primary_oid = group_owner_nodes[locs].front();
                const std::string owner_lbl = label_for_node(primary_oid);
                std::vector<std::string> leaf_names;
                leaf_names.reserve(locs.size());
                for (size_t loc : locs) {
                    leaf_names.push_back(seqs[sid_map.at(comp.seq_ids[loc])].name);
                }

                if (locs.size() < opts.min_clade_taxa) {
                    PartitionRecordMeta skip;
                    skip.id = "clade_" + owner_lbl;
                    skip.scale = ColumnScale::CladeLocalFine;
                    skip.owner_clade = owner_lbl;
                    skip.taxa_count = locs.size();
                    skip.sites_count = entries.size();
                    std::vector<size_t> ccols;
                    ccols.reserve(entries.size());
                    for (const auto& e : entries) ccols.push_back(e.second.first->col_start + e.second.second);
                    std::sort(ccols.begin(), ccols.end());
                    skip.span = detail::coalesce_1based_spans(ccols);
                    skip.skipped_reason = "fewer_than_3_taxa";
                    cohort.skipped_partitions.push_back(std::move(skip));
                    continue;
                }

                // Sort clade columns into component order
                std::vector<std::pair<const HierarchicalBlock*, size_t>> cols_sorted;
                cols_sorted.reserve(entries.size());
                for (const auto& e : entries) cols_sorted.push_back(e.second);
                std::sort(cols_sorted.begin(), cols_sorted.end(),
                          [](const auto& a, const auto& b) {
                              return (a.first->col_start + a.second) < (b.first->col_start + b.second);
                          });

                StratifiedPartition cp;
                std::string base_pid = "clade_" + owner_lbl;
                std::string final_pid = base_pid;
                size_t suffix = 2;
                while (used_pids.count(final_pid) > 0) {
                    final_pid = base_pid + "_" + std::to_string(suffix++);
                }
                used_pids.insert(final_pid);

                cp.partition_id = final_pid;
                cp.scale = ColumnScale::CladeLocalFine;
                cp.owner_node_id = primary_oid;
                cp.owner_clade_label = owner_lbl;
                cp.leaf_names = leaf_names;

                Eigen::Matrix<Scalar, 3, 4> part_norm_counts;
                cp.alignment = build_sub_alignment(locs, cols_sorted, cp.component_col_indices, part_norm_counts);
                cp.tree = fitted_backbone_tree.prune_to_leaves(leaf_names, true);

                // Column-normalized pseudoreplication-invariant AICc F3x4 compositional check
                Eigen::Matrix<Scalar, 3, 4> global_clade_counts = global_counts_on_leaves(locs);
                Eigen::Matrix<Scalar, 3, 4> pooled_counts = global_clade_counts + part_norm_counts;
                Eigen::Matrix<Scalar, 3, 4> f_part = norm_counts_to_smoothed_freqs(part_norm_counts);
                Eigen::Matrix<Scalar, 3, 4> f_pool = norm_counts_to_smoothed_freqs(pooled_counts);

                const Scalar n_eff = part_norm_counts.sum();
                Scalar delta_aicc = 0.0;
                bool promote = false;
                if (cp.alignment.num_codons >= opts.aicc_min_codons && n_eff > 12.0) {
                    const Scalar ll_part = eval_pos_multinomial_ll(part_norm_counts, f_part);
                    const Scalar ll_pool = eval_pos_multinomial_ll(part_norm_counts, f_pool);
                    const Scalar aicc_part = -2.0 * ll_part + (18.0 * n_eff) / (n_eff - 10.0);
                    const Scalar aicc_pool = -2.0 * ll_pool;
                    delta_aicc = aicc_pool - aicc_part;
                    if (std::isfinite(delta_aicc) && delta_aicc > opts.aicc_promo_threshold) {
                        promote = true;
                    }
                }

                if (promote) {
                    cp.alignment.set_custom_pos_nuc_frequencies(f_part);
                    cp.freq_source = "partition_f3x4_aicc";
                } else {
                    cp.alignment.set_custom_pos_nuc_frequencies(f_pool);
                    cp.freq_source = "clade_pooled_f3x4";
                }
                cp.delta_aicc_f3x4 = delta_aicc;
                cohort.partitions.push_back(std::move(cp));
            }
        }

        if (comp.num_lineage_private_cols > 0) {
            PartitionRecordMeta priv_meta;
            priv_meta.id = "lineage_private";
            priv_meta.scale = ColumnScale::LineagePrivate;
            priv_meta.sites_count = comp.num_lineage_private_cols;
            priv_meta.skipped_reason = "lineage_private_omitted";
            cohort.skipped_partitions.push_back(std::move(priv_meta));
        }

        return cohort;
    }
};

inline void append_hierarchical_site_columns(ColumnarResults& table, const Alignment& aln) {
    const size_t n = table.row_count();
    if (n == 0) {
        return;
    }
    if (!aln.site_homology_posteriors.empty() && aln.site_homology_posteriors.size() == n) {
        std::vector<double> col_pp(n);
        for (size_t s = 0; s < n; ++s) {
            col_pp[s] = static_cast<double>(aln.site_homology_posteriors[s]);
        }
        table.add_column("homology_posterior",
                         {"number", "Alignment homology posterior probability (p_fine) in [0, 1]"},
                         std::move(col_pp));
    }
    if (aln.hierarchical_meta != nullptr) {
        const auto& meta = *aln.hierarchical_meta;
        if (meta.orig_col_map.size() == n) {
            std::vector<int> col_comp(n);
            for (size_t s = 0; s < n; ++s) {
                col_comp[s] = static_cast<int>(meta.orig_col_map[s] + 1);
            }
            table.add_column("component_column",
                             {"integer", "1-based hierarchical alignment column index within the active SQUINT component"},
                             std::move(col_comp));
        }
        if (meta.site_scales.size() == n) {
            std::vector<std::string> col_scale(n);
            for (size_t s = 0; s < n; ++s) {
                col_scale[s] = column_scale_to_str(meta.site_scales[s]);
            }
            table.add_column("column_scale",
                             {"string", "Hierarchical homology scale of column (GlobalFine, CladeLocalFine)"},
                             std::move(col_scale));
        }
        if (meta.site_owner_labels.size() == n) {
            std::vector<std::string> col_owner(n);
            for (size_t s = 0; s < n; ++s) {
                col_owner[s] = meta.site_owner_labels[s];
            }
            table.add_column("owner_clade",
                             {"string", "Owning clade label for clade-local columns (empty for GlobalFine)"},
                             std::move(col_owner));
        }
    }
}

inline nlohmann::json partition_record_to_json(const PartitionRecordMeta& pr) {
    nlohmann::json sp_arr = nlohmann::json::array();
    for (const auto& [s, e] : pr.span) {
        sp_arr.push_back(nlohmann::json::array({static_cast<int>(s), static_cast<int>(e)}));
    }
    nlohmann::json obj{
        {"id", pr.id},
        {"scale", column_scale_to_str(pr.scale)},
        {"owner_clade", pr.owner_clade},
        {"taxa_count", static_cast<int>(pr.taxa_count)},
        {"sites_count", static_cast<int>(pr.sites_count)},
        {"patterns_count", static_cast<int>(pr.patterns_count)},
        {"freq_source", pr.freq_source},
        {"span", std::move(sp_arr)}
    };
    if (pr.scale == ColumnScale::CladeLocalFine && pr.skipped_reason.empty()) {
        obj["branch_scale"] = finite_or_null(pr.branch_scale);
    }
    if (pr.scale == ColumnScale::CladeLocalFine) {
        obj["delta_aicc_f3x4"] = finite_or_null(pr.delta_aicc_f3x4);
    }
    if (!pr.skipped_reason.empty()) {
        obj["skipped_reason"] = pr.skipped_reason;
    }
    return obj;
}

inline nlohmann::json frameshifts_to_json(const std::vector<FrameshiftRecord>& frames) {
    nlohmann::json arr = nlohmann::json::array();
    for (const auto& f : frames) {
        arr.push_back({
            {"seq_name", f.seq_name},
            {"approx_codon_pos", static_cast<int>(f.approx_codon_pos)},
            {"nt_pos", static_cast<int>(f.nt_pos)},
            {"phase_shift", static_cast<int>(f.phase_shift)},
            {"mdl_gain_nats", finite_or_null(f.mdl_gain_nats)}
        });
    }
    return arr;
}

} // namespace hyphy::core
