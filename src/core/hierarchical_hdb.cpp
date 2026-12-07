#include "hyphy/core/hierarchical_alignment.hpp"

#ifdef HYPHY3_HAS_SQLITE
#include <sqlite3.h>
#endif

#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace hyphy::core {

bool is_hierarchical_hdb_filepath(const std::string& filepath) {
    return HierarchicalArchive::is_hdb_file(filepath);
}

bool is_hierarchical_hnex_content(std::string_view raw) {
    return HierarchicalArchive::is_hnex_text(raw);
}

Alignment load_hierarchical_alignment_dispatch(
    const std::string& filepath,
    const std::string* preloaded_raw,
    std::shared_ptr<const GeneticCode> gcode,
    bool as_nucleotide,
    bool do_finalize
) {
    HierarchicalArchive arch = preloaded_raw
        ? HierarchicalArchive::from_hnex_str(*preloaded_raw)
        : HierarchicalArchive::load(filepath);

    MaterializeOptions opts;
    opts.component_id = -1;
    opts.scale_filter = SquintScaleFilter::All;
    opts.as_nucleotide = as_nucleotide;
    opts.do_finalize = do_finalize;
    opts.allow_non_codon = (!do_finalize);
    opts.allow_auto_mito_code = true;
    return arch.materialize_component(0, opts, std::move(gcode));
}

#ifdef HYPHY3_HAS_SQLITE

namespace {

struct SqliteDbHandle {
    sqlite3* raw = nullptr;
    ~SqliteDbHandle() {
        if (raw) {
            sqlite3_close_v2(raw);
            raw = nullptr;
        }
    }
    SqliteDbHandle(const std::string& path) {
        int rc = sqlite3_open_v2(path.c_str(), &raw, SQLITE_OPEN_READONLY, nullptr);
        if (rc != SQLITE_OK) {
            std::string msg = raw ? sqlite3_errmsg(raw) : ("sqlite3_open_v2 rc=" + std::to_string(rc));
            if (raw) {
                sqlite3_close_v2(raw);
                raw = nullptr;
            }
            throw std::runtime_error("Failed opening .hdb archive '" + path + "': " + msg);
        }
    }
};

struct SqliteStmtHandle {
    sqlite3_stmt* raw = nullptr;
    sqlite3* db = nullptr;
    ~SqliteStmtHandle() {
        if (raw) {
            sqlite3_finalize(raw);
            raw = nullptr;
        }
    }
    SqliteStmtHandle(sqlite3* db_in, const std::string& sql) : db(db_in) {
        int rc = sqlite3_prepare_v2(db, sql.c_str(), static_cast<int>(sql.size()), &raw, nullptr);
        if (rc != SQLITE_OK || !raw) {
            throw std::runtime_error("SQLite prepare error (" + std::to_string(rc) + "): " + sqlite3_errmsg(db));
        }
    }
    void bind_i64(int idx, sqlite3_int64 v) const {
        int rc = sqlite3_bind_int64(raw, idx, v);
        if (rc != SQLITE_OK) throw std::runtime_error("SQLite bind_int64 failed: " + std::string(sqlite3_errmsg(db)));
    }
    void bind_text(int idx, const std::string& v) const {
        int rc = sqlite3_bind_text(raw, idx, v.c_str(), static_cast<int>(v.size()), SQLITE_TRANSIENT);
        if (rc != SQLITE_OK) throw std::runtime_error("SQLite bind_text failed: " + std::string(sqlite3_errmsg(db)));
    }
    bool step_row() const {
        int rc = sqlite3_step(raw);
        if (rc == SQLITE_ROW) return true;
        if (rc == SQLITE_DONE) return false;
        throw std::runtime_error("SQLite step error (" + std::to_string(rc) + "): " + sqlite3_errmsg(db));
    }
    void reset() const {
        sqlite3_reset(raw);
        sqlite3_clear_bindings(raw);
    }
    size_t col_usize(int c) const {
        sqlite3_int64 v = sqlite3_column_int64(raw, c);
        return (v < 0) ? 0ULL : static_cast<size_t>(v);
    }
    int64_t col_opt_usize(int c) const {
        if (sqlite3_column_type(raw, c) == SQLITE_NULL) return -1;
        return static_cast<int64_t>(col_usize(c));
    }
    bool col_bool(int c) const {
        return sqlite3_column_int64(raw, c) != 0;
    }
    Scalar col_f64(int c) const {
        return static_cast<Scalar>(sqlite3_column_double(raw, c));
    }
    std::string col_text(int c) const {
        if (sqlite3_column_type(raw, c) == SQLITE_NULL) return {};
        const unsigned char* p = sqlite3_column_text(raw, c);
        int n = sqlite3_column_bytes(raw, c);
        if (!p || n <= 0) return {};
        return std::string(reinterpret_cast<const char*>(p), static_cast<size_t>(n));
    }
};

} // namespace

HierarchicalArchive HierarchicalArchive::from_hdb_file(
    const std::string& path,
    int component_filter,
    const std::string& region_spec
) {
    SqliteDbHandle db(path);
    HierarchicalArchive arch;

    std::unordered_map<std::string, std::string> meta;
    {
        SqliteStmtHandle st(db.raw, "SELECT key, val FROM meta;");
        while (st.step_row()) {
            meta[st.col_text(0)] = st.col_text(1);
        }
    }

    auto req_meta = [&](const char* k) -> const std::string& {
        auto it = meta.find(k);
        if (it == meta.end()) {
            throw std::runtime_error(std::string("Missing '") + k + "' key in .hdb meta table: " + path);
        }
        return it->second;
    };

    arch.format_version = static_cast<uint32_t>(detail::parse_usize_strict("format_version", req_meta("format_version")));
    arch.mode = parse_squint_mode(req_meta("mode"));
    if (auto it = meta.find("mito_tga_trp"); it != meta.end()) {
        arch.mito_tga_trp = detail::parse_bool_strict("mito_tga_trp", it->second);
    }
    if (auto it = meta.find("raw_null_cohort_nats"); it != meta.end()) {
        arch.raw_null_cohort_nats = detail::parse_scalar_strict("raw_null_cohort_nats", it->second);
    }
    if (auto it = meta.find("provenance_cohort_nats"); it != meta.end()) {
        arch.provenance_cohort_nats = detail::parse_scalar_strict("provenance_cohort_nats", it->second);
    }
    if (auto it = meta.find("net_cohort_gain_nats"); it != meta.end()) {
        arch.net_cohort_gain_nats = detail::parse_scalar_strict("net_cohort_gain_nats", it->second);
    }

    // Detect forward-compatible optional `p_coding_csv` column on `blocks`
    bool has_p_coding_col = false;
    {
        SqliteStmtHandle st(db.raw, "PRAGMA table_info(blocks);");
        while (st.step_row()) {
            if (st.col_text(1) == "p_coding_csv") {
                has_p_coding_col = true;
                break;
            }
        }
    }

    std::vector<size_t> target_cids;
    std::unordered_map<size_t, std::pair<size_t, size_t>> region_win;

    if (!region_spec.empty()) {
        std::string r_seq;
        size_t start1 = 0, end1 = 0;
        parse_region_spec(region_spec, arch.mode, r_seq, start1, end1);

        SqliteStmtHandle st_r(
            db.raw,
            "SELECT seq_id, comp_id, local_seq_idx, orig_offset, seq_len FROM sequences WHERE name = ?1 LIMIT 1;"
        );
        st_r.bind_text(1, r_seq);
        if (!st_r.step_row()) {
            throw std::runtime_error("Region sequence '" + r_seq + "' not found in .hdb '" + path + "'");
        }
        size_t r_sid = st_r.col_usize(0);
        size_t r_cid = st_r.col_usize(1);
        size_t r_loc = st_r.col_usize(2);
        size_t r_off = st_r.col_usize(3);
        size_t r_len = st_r.col_usize(4);
        if (component_filter >= 0 && static_cast<size_t>(component_filter) != r_cid) {
            throw std::runtime_error("Sequence '" + r_seq + "' belongs to component " + std::to_string(r_cid) +
                                     ", not " + std::to_string(component_filter));
        }

        size_t q_lo = (start1 - 1 > r_off) ? (start1 - 1 - r_off) : 0;
        size_t q_hi = (end1 > r_off) ? std::min(end1 - r_off, r_len) : 0;
        if (q_lo >= q_hi) {
            throw std::runtime_error("Region " + region_spec + " outside stored sequence span.");
        }

        size_t col_min = std::numeric_limits<size_t>::max();
        size_t col_max = 0;
        {
            SqliteStmtHandle st_sp(
                db.raw,
                "SELECT b.col_start, s.start_pos, s.end_pos "
                "FROM block_segments s JOIN blocks b ON b.comp_id = s.comp_id AND b.block_id = s.block_id "
                "WHERE s.seq_id = ?1 AND s.end_pos > ?2 AND s.start_pos < ?3 ORDER BY b.col_start;"
            );
            st_sp.bind_i64(1, static_cast<sqlite3_int64>(r_sid));
            st_sp.bind_i64(2, static_cast<sqlite3_int64>(q_lo));
            st_sp.bind_i64(3, static_cast<sqlite3_int64>(q_hi));
            while (st_sp.step_row()) {
                size_t cs = st_sp.col_usize(0);
                size_t ss = st_sp.col_usize(1);
                size_t se = st_sp.col_usize(2);
                size_t off_lo = (q_lo > ss) ? (q_lo - ss) : 0;
                size_t off_hi = std::min(q_hi, se) - ss;
                col_min = std::min(col_min, cs + off_lo);
                col_max = std::max(col_max, cs + off_hi);
            }
        }

        // Expand window if overlapping any horizon bubble in this component
        {
            std::vector<SeqTokenInterval> extra_ivs;
            SqliteStmtHandle st_hb(
                db.raw,
                "SELECT left_intervals_str, right_intervals_str FROM horizon_bubbles WHERE comp_id = ?1;"
            );
            st_hb.bind_i64(1, static_cast<sqlite3_int64>(r_cid));
            while (st_hb.step_row()) {
                auto liv = detail::parse_intervals_str(st_hb.col_text(0));
                auto riv = detail::parse_intervals_str(st_hb.col_text(1));
                bool hits = false;
                for (const auto& iv : liv) {
                    if (iv.local_seq_idx == r_loc && iv.start_token + iv.len_tokens > q_lo && iv.start_token < q_hi) {
                        hits = true;
                        break;
                    }
                }
                if (!hits) {
                    for (const auto& iv : riv) {
                        if (iv.local_seq_idx == r_loc && iv.start_token + iv.len_tokens > q_lo && iv.start_token < q_hi) {
                            hits = true;
                            break;
                        }
                    }
                }
                if (hits) {
                    extra_ivs.insert(extra_ivs.end(), liv.begin(), liv.end());
                    extra_ivs.insert(extra_ivs.end(), riv.begin(), riv.end());
                }
            }
            if (!extra_ivs.empty()) {
                SqliteStmtHandle st_loc(
                    db.raw,
                    "SELECT seq_id FROM sequences WHERE comp_id = ?1 AND local_seq_idx = ?2 LIMIT 1;"
                );
                SqliteStmtHandle st_sp2(
                    db.raw,
                    "SELECT b.col_start, s.start_pos, s.end_pos "
                    "FROM block_segments s JOIN blocks b ON b.comp_id = s.comp_id AND b.block_id = s.block_id "
                    "WHERE s.seq_id = ?1 AND s.end_pos > ?2 AND s.start_pos < ?3;"
                );
                for (const auto& iv : extra_ivs) {
                    st_loc.reset();
                    st_loc.bind_i64(1, static_cast<sqlite3_int64>(r_cid));
                    st_loc.bind_i64(2, static_cast<sqlite3_int64>(iv.local_seq_idx));
                    if (st_loc.step_row()) {
                        size_t psid = st_loc.col_usize(0);
                        st_sp2.reset();
                        st_sp2.bind_i64(1, static_cast<sqlite3_int64>(psid));
                        st_sp2.bind_i64(2, static_cast<sqlite3_int64>(iv.start_token));
                        st_sp2.bind_i64(3, static_cast<sqlite3_int64>(iv.start_token + iv.len_tokens));
                        while (st_sp2.step_row()) {
                            size_t cs = st_sp2.col_usize(0);
                            size_t ss = st_sp2.col_usize(1);
                            size_t se = st_sp2.col_usize(2);
                            size_t off_lo = (iv.start_token > ss) ? (iv.start_token - ss) : 0;
                            size_t off_hi = std::min(iv.start_token + iv.len_tokens, se) - ss;
                            col_min = std::min(col_min, cs + off_lo);
                            col_max = std::max(col_max, cs + off_hi);
                        }
                    }
                }
            }
        }

        if (col_min >= col_max) {
            throw std::runtime_error("No homology blocks overlap region '" + region_spec + "' in .hdb");
        }
        target_cids.push_back(r_cid);
        region_win[r_cid] = {col_min, col_max};
    } else if (component_filter >= 0) {
        target_cids.push_back(static_cast<size_t>(component_filter));
    } else {
        SqliteStmtHandle st(db.raw, "SELECT comp_id FROM components ORDER BY comp_id;");
        while (st.step_row()) {
            target_cids.push_back(st.col_usize(0));
        }
    }

    // Load sequences for targeted components (or all if unrestricted)
    if (target_cids.size() == 1 && (component_filter >= 0 || !region_spec.empty())) {
        SqliteStmtHandle st(
            db.raw,
            "SELECT seq_id, name, comp_id, local_seq_idx, orig_offset, seq_len, raw_seq "
            "FROM sequences WHERE comp_id = ?1 ORDER BY seq_id;"
        );
        st.bind_i64(1, static_cast<sqlite3_int64>(target_cids[0]));
        while (st.step_row()) {
            HierarchicalSeq s;
            s.seq_id = st.col_usize(0);
            s.name = st.col_text(1);
            s.comp_id = st.col_usize(2);
            s.local_seq_idx = st.col_usize(3);
            s.orig_offset = st.col_usize(4);
            s.seq_len = st.col_usize(5);
            s.raw_seq = st.col_text(6);
            arch.seqs.push_back(std::move(s));
        }
    } else {
        SqliteStmtHandle st(
            db.raw,
            "SELECT seq_id, name, comp_id, local_seq_idx, orig_offset, seq_len, raw_seq "
            "FROM sequences ORDER BY seq_id;"
        );
        while (st.step_row()) {
            HierarchicalSeq s;
            s.seq_id = st.col_usize(0);
            s.name = st.col_text(1);
            s.comp_id = st.col_usize(2);
            s.local_seq_idx = st.col_usize(3);
            s.orig_offset = st.col_usize(4);
            s.seq_len = st.col_usize(5);
            s.raw_seq = st.col_text(6);
            arch.seqs.push_back(std::move(s));
        }
    }

    for (size_t cid : target_cids) {
        HierarchicalComponent comp;
        comp.comp_id = cid;
        {
            SqliteStmtHandle st(
                db.raw,
                "SELECT root_node_id, num_columns, num_global_fine_cols, num_clade_local_cols, "
                "num_lineage_private_cols, mean_core_posterior, seq_ids_csv, newick_tree "
                "FROM components WHERE comp_id = ?1;"
            );
            st.bind_i64(1, static_cast<sqlite3_int64>(cid));
            if (!st.step_row()) {
                throw std::runtime_error("Component " + std::to_string(cid) + " not found in .hdb '" + path + "'");
            }
            comp.root_node_id = st.col_usize(0);
            comp.num_columns = st.col_usize(1);
            comp.num_global_fine_cols = st.col_usize(2);
            comp.num_clade_local_cols = st.col_usize(3);
            comp.num_lineage_private_cols = st.col_usize(4);
            comp.mean_core_posterior = st.col_f64(5);
            comp.seq_ids = detail::parse_usize_csv(st.col_text(6));
            comp.newick_tree = st.col_text(7);
        }

        {
            SqliteStmtHandle st(
                db.raw,
                "SELECT node_id, is_leaf, label, left_node_id, right_node_id, len_left, len_right, local_seq_idx "
                "FROM tree_nodes WHERE comp_id = ?1 ORDER BY node_id;"
            );
            st.bind_i64(1, static_cast<sqlite3_int64>(cid));
            while (st.step_row()) {
                SquintTreeNode nd;
                nd.node_id = st.col_usize(0);
                nd.is_leaf = st.col_bool(1);
                nd.label = st.col_text(2);
                nd.left_node_id = st.col_opt_usize(3);
                nd.right_node_id = st.col_opt_usize(4);
                nd.len_left = st.col_f64(5);
                nd.len_right = st.col_f64(6);
                nd.local_seq_idx = st.col_opt_usize(7);
                comp.tree_nodes.push_back(std::move(nd));
            }
        }

        {
            std::unordered_map<size_t, size_t> blk_idx_by_id;
            auto win_it = region_win.find(cid);
            std::string cols_sel = has_p_coding_col
                ? "block_id, col_start, col_len, scale, owner_node_id, fine_posteriors_csv, bubble_posteriors_csv, p_coding_csv"
                : "block_id, col_start, col_len, scale, owner_node_id, fine_posteriors_csv, bubble_posteriors_csv";

            if (win_it != region_win.end()) {
                SqliteStmtHandle st_b(
                    db.raw,
                    "SELECT " + cols_sel + " FROM blocks WHERE comp_id = ?1 AND (col_start + col_len) > ?2 AND col_start < ?3 ORDER BY col_start;"
                );
                st_b.bind_i64(1, static_cast<sqlite3_int64>(cid));
                st_b.bind_i64(2, static_cast<sqlite3_int64>(win_it->second.first));
                st_b.bind_i64(3, static_cast<sqlite3_int64>(win_it->second.second));
                while (st_b.step_row()) {
                    HierarchicalBlock blk;
                    blk.block_id = st_b.col_usize(0);
                    blk.col_start = st_b.col_usize(1);
                    blk.col_len = st_b.col_usize(2);
                    blk.scale = parse_column_scale(st_b.col_text(3));
                    blk.owner_node_id = st_b.col_usize(4);
                    blk.fine_posteriors = detail::parse_f64_csv(st_b.col_text(5));
                    blk.bubble_posteriors = detail::parse_f64_csv(st_b.col_text(6));
                    if (has_p_coding_col) {
                        std::string pc_s = st_b.col_text(7);
                        if (!pc_s.empty()) blk.coding_posteriors = detail::parse_f64_csv(pc_s);
                    }
                    blk_idx_by_id[blk.block_id] = comp.blocks.size();
                    comp.blocks.push_back(std::move(blk));
                }

                SqliteStmtHandle st_s(
                    db.raw,
                    "SELECT s.block_id, s.local_seq_idx, s.seq_id, s.start_pos, s.end_pos "
                    "FROM block_segments s JOIN blocks b ON b.comp_id = s.comp_id AND b.block_id = s.block_id "
                    "WHERE b.comp_id = ?1 AND (b.col_start + b.col_len) > ?2 AND b.col_start < ?3 "
                    "ORDER BY s.block_id, s.local_seq_idx;"
                );
                st_s.bind_i64(1, static_cast<sqlite3_int64>(cid));
                st_s.bind_i64(2, static_cast<sqlite3_int64>(win_it->second.first));
                st_s.bind_i64(3, static_cast<sqlite3_int64>(win_it->second.second));
                while (st_s.step_row()) {
                    size_t bid = st_s.col_usize(0);
                    auto it = blk_idx_by_id.find(bid);
                    if (it != blk_idx_by_id.end()) {
                        comp.blocks[it->second].segments.push_back({
                            st_s.col_usize(1), st_s.col_usize(2), st_s.col_usize(3), st_s.col_usize(4)
                        });
                    }
                }
            } else {
                SqliteStmtHandle st_b(
                    db.raw,
                    "SELECT " + cols_sel + " FROM blocks WHERE comp_id = ?1 ORDER BY col_start, block_id;"
                );
                st_b.bind_i64(1, static_cast<sqlite3_int64>(cid));
                while (st_b.step_row()) {
                    HierarchicalBlock blk;
                    blk.block_id = st_b.col_usize(0);
                    blk.col_start = st_b.col_usize(1);
                    blk.col_len = st_b.col_usize(2);
                    blk.scale = parse_column_scale(st_b.col_text(3));
                    blk.owner_node_id = st_b.col_usize(4);
                    blk.fine_posteriors = detail::parse_f64_csv(st_b.col_text(5));
                    blk.bubble_posteriors = detail::parse_f64_csv(st_b.col_text(6));
                    if (has_p_coding_col) {
                        std::string pc_s = st_b.col_text(7);
                        if (!pc_s.empty()) blk.coding_posteriors = detail::parse_f64_csv(pc_s);
                    }
                    blk_idx_by_id[blk.block_id] = comp.blocks.size();
                    comp.blocks.push_back(std::move(blk));
                }

                SqliteStmtHandle st_s(
                    db.raw,
                    "SELECT block_id, local_seq_idx, seq_id, start_pos, end_pos "
                    "FROM block_segments WHERE comp_id = ?1 ORDER BY block_id, local_seq_idx;"
                );
                st_s.bind_i64(1, static_cast<sqlite3_int64>(cid));
                while (st_s.step_row()) {
                    size_t bid = st_s.col_usize(0);
                    auto it = blk_idx_by_id.find(bid);
                    if (it != blk_idx_by_id.end()) {
                        comp.blocks[it->second].segments.push_back({
                            st_s.col_usize(1), st_s.col_usize(2), st_s.col_usize(3), st_s.col_usize(4)
                        });
                    }
                }
            }
        }

        {
            SqliteStmtHandle st(
                db.raw,
                "SELECT tree_merge_step, split_node_id, left_node_id, right_node_id, "
                "left_clade_size, right_clade_size, left_col_span, right_col_span, "
                "left_intervals_str, right_intervals_str, dominant_biophys_class, "
                "macro_biophys_gain_nats, delta_hydropathy, delta_charge "
                "FROM horizon_bubbles WHERE comp_id = ?1 ORDER BY bubble_idx;"
            );
            st.bind_i64(1, static_cast<sqlite3_int64>(cid));
            while (st.step_row()) {
                HorizonBubbleRecord hb;
                hb.tree_merge_step = st.col_usize(0);
                hb.split_node_id = st.col_usize(1);
                hb.left_node_id = st.col_usize(2);
                hb.right_node_id = st.col_usize(3);
                hb.left_clade_size = st.col_usize(4);
                hb.right_clade_size = st.col_usize(5);
                hb.left_col_span = st.col_usize(6);
                hb.right_col_span = st.col_usize(7);
                hb.left_intervals = detail::parse_intervals_str(st.col_text(8));
                hb.right_intervals = detail::parse_intervals_str(st.col_text(9));
                std::string cls = st.col_text(10);
                hb.dominant_biophys_class = (cls == "-") ? std::string() : cls;
                hb.macro_biophys_gain_nats = st.col_f64(11);
                hb.delta_hydropathy = st.col_f64(12);
                hb.delta_charge = st.col_f64(13);
                comp.horizon_bubbles.push_back(std::move(hb));
            }
        }

        {
            SqliteStmtHandle st(
                db.raw,
                "SELECT seq_id, approx_codon_pos, nt_pos, phase_shift, mdl_gain_nats "
                "FROM frameshifts WHERE comp_id = ?1 ORDER BY fs_idx;"
            );
            st.bind_i64(1, static_cast<sqlite3_int64>(cid));
            while (st.step_row()) {
                FrameshiftRecord fs;
                fs.seq_name = st.col_text(0);
                fs.approx_codon_pos = st.col_usize(1);
                fs.nt_pos = st.col_usize(2);
                fs.phase_shift = st.col_usize(3);
                fs.mdl_gain_nats = st.col_f64(4);
                comp.frameshifts_repaired.push_back(std::move(fs));
            }
        }

        arch.components.push_back(std::move(comp));
    }

    return arch;
}

#else

HierarchicalArchive HierarchicalArchive::from_hdb_file(
    const std::string& path,
    int /*component_filter*/,
    const std::string& /*region_spec*/
) {
    throw std::runtime_error(
        "Cannot read SQLite .hdb hierarchical archive '" + path +
        "': this HyPhy 3 build was compiled without SQLite3 support (HYPHY3_HAS_SQLITE=0). "
        "Rebuild with -DHYPHY3_ENABLE_SQLITE=ON (native builds) or convert to zero-dependency .hnex via: "
        "'squint convert " + path + " -o out.hnex'."
    );
}

#endif

} // namespace hyphy::core
