#pragma once

#include "hyphy/analyses/code_scan.hpp"
#include "hyphy/analyses/fel.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/genetic_code.hpp"
#include "hyphy/core/likelihood.hpp"
#include "hyphy/core/provenance.hpp"
#include "hyphy/core/rate_matrix.hpp"
#include "hyphy/core/stats.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/core/types.hpp"
#include "hyphy/opt/nelder_mead.hpp"
#include "nlohmann/json.hpp"

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <limits>
#include <numeric>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace hyphy::analyses {

using namespace hyphy::core;
using namespace hyphy::opt;

struct DualFrameSettings {
    std::string base_code = "Universal";
    std::string window_spec;              // Optional comma-separated 1-based codon ranges "10-65,120-180" or "nt:31-195"
    std::vector<std::string> frames;      // Explicit frames; empty => {"+1","+2"} (+ {"-0","-1","-2"} if include_antisense)
    bool include_antisense = false;       // --antisense
    size_t min_orf_codons = 40;           // --min-orf-codons for auto-discovered stop-free alt-frame ORFs
    size_t min_island_codons = 8;         // Minimum length for auto-discovered dS-suppressed islands
    Scalar stop_penalty = 1e-3;
    bool auto_discover_windows = true;    // Scan dS islands + conserved ORFs when window_spec is empty
    bool quiet = false;
    std::optional<GTRParameters> prefit_gtr;
    std::optional<Scalar> prefit_global_omega;
    bool prefit_tree_scaled = false;
};

struct DualFrameFrameFit {
    std::string frame;                    // "+1", "+2", "-0", "-1", "-2"
    Scalar alt_stop_free_fraction = 0.0;
    Scalar ll_stopfree = 0.0;             // M2_StopFree(f)
    Scalar ll_dual = 0.0;                 // M3_Dual(f)
    Scalar omega_alt = 1.0;               // MLE omega_f
    Scalar lrt_dual_vs_stopfree = 0.0;    // 2*(M3 - M2), 1 df
    Scalar p_dual_vs_stopfree = 1.0;
    Scalar lrt_dual_vs_f0 = 0.0;
    Scalar delta_ll_dual_minus_rna = 0.0;
    Scalar delta_aicc_rna_minus_dual = 0.0;
    Scalar dll_odd_dual_minus_rna = 0.0;
    Scalar dll_even_dual_minus_rna = 0.0;
    Scalar db_max_error = 0.0;
};

struct DualFrameWindowResult {
    size_t start_codon_1based = 1;
    size_t end_codon_1based = 1;
    size_t num_codons = 0;
    std::string source = "explicit";      // "explicit", "dS_island", "conserved_orf", "full_alignment"
    Scalar ll_f0 = 0.0;                   // M0_Frame0
    Scalar ll_rna = 0.0;                  // M1_RNA
    Scalar rho_rna = 1.0;                 // MLE frame-blind cis-nucleotide scalar
    Scalar lrt_rna_vs_f0 = 0.0;           // 2*(M1 - M0), 1 df
    Scalar p_rna_vs_f0 = 1.0;
    Scalar ll_odd_f0 = 0.0;
    Scalar ll_even_f0 = 0.0;
    Scalar ll_odd_rna = 0.0;
    Scalar ll_even_rna = 0.0;

    std::string best_alt_frame = "none";
    Scalar omega_alt = 1.0;
    Scalar alt_stop_free_fraction = 0.0;
    Scalar ll_stopfree = 0.0;
    Scalar ll_dual = 0.0;
    Scalar lrt_dual_vs_stopfree = 0.0;
    Scalar p_dual_vs_stopfree = 1.0;
    Scalar dll_dual_minus_rna = 0.0;
    Scalar delta_aicc_rna_minus_dual = 0.0;
    Scalar dll_odd_dual_minus_rna = 0.0;
    Scalar dll_even_dual_minus_rna = 0.0;
    std::string call = "Frame-0 Only";
    std::vector<DualFrameFrameFit> frame_fits;
};

struct DualFrameResult {
    DualFrameSettings settings;
    std::string alignment_path;
    std::string tree_path;
    size_t num_taxa = 0;
    size_t num_codons = 0;
    Scalar frame0_global_omega = 0.25;
    std::array<Scalar, 4> frame0_omega_classes{0.02, 0.15, 0.50, 1.15};
    std::array<Scalar, 4> frame0_omega_weights{0.25, 0.25, 0.25, 0.25};
    Scalar mu_mut_scale = 1.0;
    Scalar max_db_error = 0.0;
    std::vector<std::string> frames_tested;
    std::vector<DualFrameWindowResult> windows;
    double runtime_seconds = 0.0;

    nlohmann::json to_v3_json(const Provenance& prov = {}) const {
        using json = nlohmann::json;
        auto fin = [](double v) -> json {
            return std::isfinite(v) ? json(v) : json(nullptr);
        };
#ifndef HYPHY3_VERSION
#define HYPHY3_VERSION "3.0.0"
#endif
        json j;
        j["$schema"] = "https://hyphy.org/schemas/v3/dual_frame.v3.schema.json";
        j["schema_version"] = "3.0.0";
        j["analysis"] = {
            {"id", "dual-frame"},
            {"version", HYPHY3_VERSION},
            {"description", "Branch-context-conditioned 64-codon Dual-Frame vs Cis-RNA adjudicator (M0_Frame0 / M1_RNA / M2_StopFree / M3_Dual)"},
            {"base_code", settings.base_code},
            {"include_antisense", settings.include_antisense},
            {"frames_tested", frames_tested},
            {"min_orf_codons", settings.min_orf_codons}
        };
        j["input"] = {
            {"alignment", alignment_path},
            {"tree", tree_path},
            {"num_taxa", num_taxa},
            {"num_codons", num_codons}
        };
        j["frame0_baseline"] = {
            {"global_omega", fin(frame0_global_omega)},
            {"omega_classes", {frame0_omega_classes[0], frame0_omega_classes[1], frame0_omega_classes[2], frame0_omega_classes[3]}},
            {"omega_weights", {frame0_omega_weights[0], frame0_omega_weights[1], frame0_omega_weights[2], frame0_omega_weights[3]}},
            {"mu_mut_scale", fin(mu_mut_scale)},
            {"max_db_error", fin(max_db_error)}
        };
        json w_arr = json::array();
        size_t n_dual = 0, n_rna = 0, n_amb = 0;
        for (const auto& w : windows) {
            if (w.call.rfind("Dual-Coding", 0) == 0) n_dual++;
            else if (w.call.rfind("Cis-RNA", 0) == 0) n_rna++;
            else if (w.call.rfind("Ambiguous", 0) == 0) n_amb++;
            json f_arr = json::array();
            for (const auto& ff : w.frame_fits) {
                f_arr.push_back({
                    {"frame", ff.frame},
                    {"alt_stop_free_fraction", fin(ff.alt_stop_free_fraction)},
                    {"ll_stopfree", fin(ff.ll_stopfree)},
                    {"ll_dual", fin(ff.ll_dual)},
                    {"omega_alt", fin(ff.omega_alt)},
                    {"lrt_dual_vs_stopfree", fin(ff.lrt_dual_vs_stopfree)},
                    {"p_dual_vs_stopfree", fin(ff.p_dual_vs_stopfree)},
                    {"lrt_dual_vs_f0", fin(ff.lrt_dual_vs_f0)},
                    {"delta_ll_dual_minus_rna", fin(ff.delta_ll_dual_minus_rna)},
                    {"delta_aicc_rna_minus_dual", fin(ff.delta_aicc_rna_minus_dual)},
                    {"dll_odd_dual_minus_rna", fin(ff.dll_odd_dual_minus_rna)},
                    {"dll_even_dual_minus_rna", fin(ff.dll_even_dual_minus_rna)},
                    {"db_max_error", fin(ff.db_max_error)}
                });
            }
            w_arr.push_back({
                {"start_codon", w.start_codon_1based},
                {"end_codon", w.end_codon_1based},
                {"num_codons", w.num_codons},
                {"source", w.source},
                {"ll_f0", fin(w.ll_f0)},
                {"ll_rna", fin(w.ll_rna)},
                {"rho_rna", fin(w.rho_rna)},
                {"lrt_rna_vs_f0", fin(w.lrt_rna_vs_f0)},
                {"p_rna_vs_f0", fin(w.p_rna_vs_f0)},
                {"best_alt_frame", w.best_alt_frame},
                {"omega_alt", fin(w.omega_alt)},
                {"alt_stop_free_fraction", fin(w.alt_stop_free_fraction)},
                {"ll_stopfree", fin(w.ll_stopfree)},
                {"ll_dual", fin(w.ll_dual)},
                {"lrt_dual_vs_stopfree", fin(w.lrt_dual_vs_stopfree)},
                {"p_dual_vs_stopfree", fin(w.p_dual_vs_stopfree)},
                {"delta_ll_dual_minus_rna", fin(w.dll_dual_minus_rna)},
                {"delta_aicc_rna_minus_dual", fin(w.delta_aicc_rna_minus_dual)},
                {"dll_odd_dual_minus_rna", fin(w.dll_odd_dual_minus_rna)},
                {"dll_even_dual_minus_rna", fin(w.dll_even_dual_minus_rna)},
                {"call", w.call},
                {"frame_fits", f_arr}
            });
        }
        j["windows"] = w_arr;
        j["summary"] = {
            {"num_windows", windows.size()},
            {"dual_coding_windows", n_dual},
            {"cis_rna_windows", n_rna},
            {"ambiguous_windows", n_amb},
            {"runtime_seconds", fin(runtime_seconds)}
        };
        j["provenance"] = prov.to_json();
        return j;
    }

    static std::string render_standalone_html_from_json_string(const std::string& json_str) {
        std::string safe_json;
        safe_json.reserve(json_str.size() + 32);
        for (char c : json_str) {
            if (c == '<') safe_json += "\\u003c";
            else safe_json += c;
        }
        std::ostringstream html;
        html << "<!DOCTYPE html><html lang=\"en\"><head><meta charset=\"utf-8\">"
             << "<title>HyPhy 3 Dual-Frame Report</title>"
             << "<style>"
             << "body{font-family:system-ui,-apple-system,sans-serif;background:#0f172a;color:#e2e8f0;margin:0;padding:24px;}"
             << "h1,h2{margin:0 0 12px 0;color:#f8fafc;}"
             << ".card{background:#1e293b;border:1px solid #334155;border-radius:10px;padding:16px;margin-bottom:16px;}"
             << "table{width:100%;border-collapse:collapse;font-size:13px;}"
             << "th,td{padding:8px 10px;border-bottom:1px solid #334155;text-align:left;}"
             << "th{color:#94a3b8;font-weight:600;}"
             << ".num{text-align:right;font-variant-numeric:tabular-nums;}"
             << ".dual{color:#34d399;font-weight:600;}.rna{color:#38bdf8;font-weight:600;}.amb{color:#fbbf24;font-weight:600;}"
             << "</style></head><body>"
             << "<h1>HyPhy 3 Dual-Frame vs. Cis-RNA Adjudication</h1>"
             << "<div id=\"root\"></div>"
             << "<script id=\"data\" type=\"application/json\">" << safe_json << "</script>"
             << "<script>"
             << "const D=JSON.parse(document.getElementById('data').textContent);"
             << "const esc=s=>String(s==null?'':s).replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;').replace(/\"/g,'&quot;').replace(/'/g,'&#39;');"
             << "const fmt=(v,d=3)=>v==null||!isFinite(v)?'NA':Number(v).toFixed(d);"
             << "const cls=c=>{c=String(c==null?'':c);return c.startsWith('Dual-Coding')?'dual':(c.startsWith('Cis-RNA')?'rna':(c.startsWith('Ambiguous')?'amb':''));};"
             << "const rows=(D.windows||[]).map(w=>`<tr><td>${esc(w.start_codon)}-${esc(w.end_codon)}</td><td>${esc(w.source)}</td><td>${esc(w.best_alt_frame)}</td><td class='num'>${fmt(w.alt_stop_free_fraction,2)}</td><td class='num'>${fmt(w.rho_rna,3)}</td><td class='num'>${fmt(w.omega_alt,3)}</td><td class='num'>${fmt(w.lrt_rna_vs_f0,2)}</td><td class='num'>${fmt(w.lrt_dual_vs_stopfree,2)}</td><td class='num'>${fmt(w.delta_aicc_rna_minus_dual,2)}</td><td class='num'>${fmt(w.dll_odd_dual_minus_rna,2)} / ${fmt(w.dll_even_dual_minus_rna,2)}</td><td class='${cls(w.call)}'>${esc(w.call)}</td></tr>`).join('');"
             << "document.getElementById('root').innerHTML=`<div class='card'><h2>Summary</h2><p>Base code: <b>${esc(D.analysis?.base_code)}</b> &bull; Taxa: ${esc(D.input?.num_taxa)} &bull; Codons: ${esc(D.input?.num_codons)} &bull; Frames: ${(D.analysis?.frames_tested||[]).map(esc).join(', ')} &bull; Dual-Coding: <b>${esc(D.summary?.dual_coding_windows)}</b> &bull; Cis-RNA: <b>${esc(D.summary?.cis_rna_windows)}</b> &bull; Ambiguous: <b>${esc(D.summary?.ambiguous_windows)}</b></p></div><div class='card'><h2>Window Adjudication Table</h2><table><thead><tr><th>Window</th><th>Source</th><th>Best Frame</th><th class='num'>Stop-Free</th><th class='num'>rho_RNA</th><th class='num'>omega_alt</th><th class='num'>LRT(RNA)</th><th class='num'>LRT(Dual|SF)</th><th class='num'>dAICc(RNA-Dual)</th><th class='num'>dLL Odd/Even</th><th>Call</th></tr></thead><tbody>${rows}</tbody></table></div>`;"
             << "</script></body></html>";
        return html.str();
    }
};

class DualFrameAnalyzer {
public:
    using Mat64 = Eigen::Matrix<double, 64, 64>;
    using Vec64 = Eigen::Matrix<double, 64, 1>;

    // Packed 4-flank nucleotide context: (L1, L0, R0, R1), each in {0..3} or 4 (missing/ambiguous)
    struct FlankCtx {
        int8_t b[4] = {-1, -1, -1, -1}; // L1, L0, R0, R1
        uint32_t pack() const {
            uint32_t k = 0;
            for (int i = 0; i < 4; ++i) {
                uint32_t v = (b[i] >= 0 && b[i] < 4) ? static_cast<uint32_t>(b[i]) : 4u;
                k = k * 5u + v;
            }
            return k;
        }
        bool operator==(const FlankCtx& o) const {
            return b[0] == o.b[0] && b[1] == o.b[1] && b[2] == o.b[2] && b[3] == o.b[3];
        }
    };

    enum FrameId : int {
        F_PLUS1 = 0,
        F_PLUS2 = 1,
        F_MINUS0 = 2,
        F_MINUS1 = 3,
        F_MINUS2 = 4
    };

    static int parse_frame_id(const std::string& s) {
        if (s == "+1" || s == "1" || s == "f+1") return F_PLUS1;
        if (s == "+2" || s == "2" || s == "f+2") return F_PLUS2;
        if (s == "-0" || s == "-3" || s == "f-0") return F_MINUS0;
        if (s == "-1" || s == "f-1") return F_MINUS1;
        if (s == "-2" || s == "f-2") return F_MINUS2;
        throw std::runtime_error("Unknown dual-frame label '" + s + "'. Expected one of +1, +2, -0, -1, -2.");
    }

    static std::string frame_id_name(int fid) {
        switch (fid) {
            case F_PLUS1: return "+1";
            case F_PLUS2: return "+2";
            case F_MINUS0: return "-0";
            case F_MINUS1: return "-1";
            case F_MINUS2: return "-2";
            default: return "+1";
        }
    }

    // Evaluates up to 2 overlapping alternative-frame triplets touching Frame-0 codon u in context ctx.
    // Returns number of complete (no -1) triplets written into out_c64[0..1].
    static int overlapping_alt_codons(int fid, int c64_u, const FlankCtx& ctx, int out_c64[2]) {
        const int w[7] = {ctx.b[0], ctx.b[1], (c64_u >> 4) & 3, (c64_u >> 2) & 3, c64_u & 3, ctx.b[2], ctx.b[3]};
        auto mk = [](int a, int b, int c) -> int {
            if (a < 0 || b < 0 || c < 0) return -1;
            return (a << 4) | (b << 2) | c;
        };
        auto rc = [](int x) -> int { return (x < 0) ? -1 : (3 - x); };
        int t0 = -1, t1 = -1;
        switch (fid) {
            case F_PLUS1:
                t0 = mk(w[0], w[1], w[2]);
                t1 = mk(w[3], w[4], w[5]);
                break;
            case F_PLUS2:
                t0 = mk(w[1], w[2], w[3]);
                t1 = mk(w[4], w[5], w[6]);
                break;
            case F_MINUS0:
                t0 = mk(rc(w[4]), rc(w[3]), rc(w[2]));
                t1 = -1;
                break;
            case F_MINUS1:
                t0 = mk(rc(w[3]), rc(w[2]), rc(w[1]));
                t1 = mk(rc(w[6]), rc(w[5]), rc(w[4]));
                break;
            case F_MINUS2:
                t0 = mk(rc(w[2]), rc(w[1]), rc(w[0]));
                t1 = mk(rc(w[5]), rc(w[4]), rc(w[3]));
                break;
            default:
                break;
        }
        int n = 0;
        if (t0 >= 0) out_c64[n++] = t0;
        if (t1 >= 0) out_c64[n++] = t1;
        return n;
    }

    // Amino-acid signature for the alternative-frame triplet(s) overlapping position p in {0,1,2} of codon c64_u.
    static int8_t alt_aa_at_pos(int fid, int c64_u, const FlankCtx& ctx, int pos0, const std::array<int8_t, 64>& tbl) {
        const int w[7] = {ctx.b[0], ctx.b[1], (c64_u >> 4) & 3, (c64_u >> 2) & 3, c64_u & 3, ctx.b[2], ctx.b[3]};
        auto mk = [](int a, int b, int c) -> int {
            if (a < 0 || b < 0 || c < 0) return -1;
            return (a << 4) | (b << 2) | c;
        };
        auto rc = [](int x) -> int { return (x < 0) ? -1 : (3 - x); };
        int trip = -1;
        switch (fid) {
            case F_PLUS1:  trip = (pos0 == 0) ? mk(w[0], w[1], w[2]) : mk(w[3], w[4], w[5]); break;
            case F_PLUS2:  trip = (pos0 <= 1) ? mk(w[1], w[2], w[3]) : mk(w[4], w[5], w[6]); break;
            case F_MINUS0: trip = mk(rc(w[4]), rc(w[3]), rc(w[2])); break;
            case F_MINUS1: trip = (pos0 <= 1) ? mk(rc(w[3]), rc(w[2]), rc(w[1])) : mk(rc(w[6]), rc(w[5]), rc(w[4])); break;
            case F_MINUS2: trip = (pos0 == 0) ? mk(rc(w[2]), rc(w[1]), rc(w[0])) : mk(rc(w[5]), rc(w[4]), rc(w[3])); break;
            default: break;
        }
        return (trip >= 0 && trip < 64) ? tbl[trip] : int8_t(-1);
    }

    static bool alt_has_stop(int fid, int c64_u, const FlankCtx& ctx, const std::array<int8_t, 64>& tbl) {
        int trips[2] = {-1, -1};
        int n = overlapping_alt_codons(fid, c64_u, ctx, trips);
        for (int k = 0; k < n; ++k) {
            if (tbl[trips[k]] == 10) return true;
        }
        return false;
    }

    // Extract single-nucleotide reading-frame string for stop-free scanning on codon window [s0, e0] inclusive.
    static Scalar compute_alt_stop_free_fraction(
        const Codon64Alignment& aln,
        const std::array<int8_t, 64>& tbl,
        int fid,
        size_t s0,
        size_t e0
    ) {
        const bool is_rev = (fid == F_MINUS0 || fid == F_MINUS1 || fid == F_MINUS2);
        const int off = (fid == F_PLUS1) ? 1 : ((fid == F_PLUS2) ? 2 : ((fid == F_MINUS0) ? 0 : ((fid == F_MINUS1) ? 1 : 2)));
        size_t nt_lo = 3 * s0;
        size_t nt_hi = 3 * (e0 + 1);
        auto rc_char = [](char c) -> char {
            switch (c) {
                case 'A': return 'T'; case 'T': return 'A';
                case 'C': return 'G'; case 'G': return 'C';
                default: return c;
            }
        };
        size_t eval_taxa = 0, clean_taxa = 0;
        for (size_t t = 0; t < aln.num_taxa; ++t) {
            const std::string& raw = aln.raw_seqs[t];
            if (nt_hi > raw.size()) continue;
            std::string seg;
            seg.reserve(nt_hi - nt_lo);
            if (!is_rev) {
                for (size_t i = nt_lo; i < nt_hi; ++i) {
                    char ch = static_cast<char>(std::toupper(static_cast<unsigned char>(raw[i])));
                    if (ch == 'U') ch = 'T';
                    seg.push_back(ch);
                }
            } else {
                for (size_t i = nt_hi; i > nt_lo; --i) {
                    char ch = static_cast<char>(std::toupper(static_cast<unsigned char>(raw[i - 1])));
                    if (ch == 'U') ch = 'T';
                    seg.push_back(rc_char(ch));
                }
            }
            // Count complete non-ambiguous triplets in the shifted frame within this window
            size_t valid_trips = 0, stops = 0;
            for (size_t pos = static_cast<size_t>(off); pos + 2 < seg.size(); pos += 3) {
                int8_t n0 = char_to_nuc(seg[pos]);
                int8_t n1 = char_to_nuc(seg[pos + 1]);
                int8_t n2 = char_to_nuc(seg[pos + 2]);
                if (n0 < 0 || n1 < 0 || n2 < 0) continue;
                valid_trips++;
                if (tbl[(n0 << 4) | (n1 << 2) | n2] == 10) stops++;
            }
            if (valid_trips * 2 >= (e0 - s0 + 1)) {
                eval_taxa++;
                if (stops == 0) clean_taxa++;
            }
        }
        return (eval_taxa > 0) ? (static_cast<Scalar>(clean_taxa) / static_cast<Scalar>(eval_taxa)) : 0.0;
    }

    static FlankCtx mask_flank_for_frame(int fid, FlankCtx ctx) {
        switch (fid) {
            case F_PLUS1:
            case F_MINUS2:
                ctx.b[3] = -1;
                break;
            case F_PLUS2:
            case F_MINUS1:
                ctx.b[0] = -1;
                break;
            case F_MINUS0:
                ctx.b[0] = -1;
                ctx.b[1] = -1;
                ctx.b[2] = -1;
                ctx.b[3] = -1;
                break;
            default:
                break;
        }
        return ctx;
    }

    struct BranchEigen64 {
        Vec64 eigenvalues = Vec64::Zero();
        Mat64 U_pi = Mat64::Zero();
        Mat64 V_pi = Mat64::Zero();
        Vec64 pi = Vec64::Zero();
        double db_max_error = 0.0;
        double max_sym_scale = 1.0;

        Mat64 transition_matrix(double t) const {
            if (t <= 0.0) return Mat64::Identity();
            Vec64 el = (eigenvalues * t).array().exp().matrix();
            Mat64 P = U_pi * el.asDiagonal() * V_pi;
            for (int r = 0; r < 64; ++r) {
                double rs = 0.0;
                for (int c = 0; c < 64; ++c) {
                    if (P(r, c) < 0.0) P(r, c) = 0.0;
                    rs += P(r, c);
                }
                if (rs > 0.0 && std::abs(rs - 1.0) > 1e-12) P.row(r) /= rs;
            }
            return P;
        }

        void apply_transition_to_vec(double t, const Vec64& v, Vec64& tmp, Vec64& out) const {
            if (t <= 0.0) {
                out = v;
                return;
            }
            if (max_sym_scale <= 1e4) {
                double v_max = v.maxCoeff();
                if (v_max <= 0.0) {
                    out.setZero();
                    return;
                }
                tmp.noalias() = V_pi * v;
                tmp.array() *= (eigenvalues * t).array().exp();
                out.noalias() = U_pi * tmp;
                if (out.minCoeff() > 1e-11 * v_max) return;
            }
            out.noalias() = transition_matrix(t) * v;
        }
    };

    static BranchEigen64 build_branch_eigen(
        const std::array<int8_t, 64>& tbl,
        const Eigen::Matrix<Scalar, 3, 4>& pos_freqs,
        const std::array<Scalar, 64>& pi_f3x4,
        const GTRParameters& gtr,
        double inv_mu,
        double rho_nt,
        double omega0,
        bool use_alt_frame,
        int fid,
        double omega_f,
        double eps0,
        double eps_f,
        const FlankCtx& ctx_p,
        const FlankCtx& ctx_c
    ) {
        const double r[4][4] = {
            {0.0, gtr.theta_AC, 1.0, gtr.theta_AT},
            {gtr.theta_AC, 0.0, gtr.theta_CG, gtr.theta_CT},
            {1.0, gtr.theta_CG, 0.0, gtr.theta_GT},
            {gtr.theta_AT, gtr.theta_CT, gtr.theta_GT, 0.0}
        };
        std::array<double, 64> h{};
        Vec64 pi = Vec64::Zero();
        double z = 0.0;
        for (int u = 0; u < 64; ++u) {
            double hu = (tbl[u] == 10) ? eps0 : 1.0;
            if (use_alt_frame && eps_f < 1.0) {
                double hp = alt_has_stop(fid, u, ctx_p, tbl) ? eps_f : 1.0;
                double hc = (ctx_p == ctx_c) ? hp : (alt_has_stop(fid, u, ctx_c, tbl) ? eps_f : 1.0);
                hu *= std::sqrt(hp * hc);
            }
            h[u] = hu;
            pi(u) = hu * pi_f3x4[u];
            z += pi(u);
        }
        pi /= z;
        Vec64 sqrt_pi, inv_sqrt_pi;
        for (int u = 0; u < 64; ++u) {
            double pu = std::max(1e-18, pi(u));
            sqrt_pi(u) = std::sqrt(pu);
            inv_sqrt_pi(u) = 1.0 / sqrt_pi(u);
        }
        const bool same_ctx = (ctx_p == ctx_c);
        const double sqrt_omf = std::sqrt(std::max(1e-6, omega_f));
        Mat64 Q = Mat64::Zero();
        for (int u = 0; u < 64; ++u) {
            const int ui[3] = {(u >> 4) & 3, (u >> 2) & 3, u & 3};
            double row_sum = 0.0;
            for (int p = 0; p < 3; ++p) {
                for (int nb = 0; nb < 4; ++nb) {
                    if (nb == ui[p]) continue;
                    int v = u + ((nb - ui[p]) << (2 * (2 - p)));
                    double m_uv = r[ui[p]][nb] * pos_freqs(p, nb);
                    double sel = rho_nt;
                    if (tbl[u] != 10 && tbl[v] != 10 && tbl[u] != tbl[v]) {
                        sel *= omega0;
                    }
                    if (use_alt_frame && std::abs(omega_f - 1.0) > 1e-12) {
                        int8_t ap_u = alt_aa_at_pos(fid, u, ctx_p, p, tbl);
                        int8_t ap_v = alt_aa_at_pos(fid, v, ctx_p, p, tbl);
                        bool ns_p = (ap_u >= 0 && ap_v >= 0 && ap_u != 10 && ap_v != 10 && ap_u != ap_v);
                        if (same_ctx) {
                            if (ns_p) sel *= omega_f;
                        } else {
                            int8_t ac_u = alt_aa_at_pos(fid, u, ctx_c, p, tbl);
                            int8_t ac_v = alt_aa_at_pos(fid, v, ctx_c, p, tbl);
                            bool ns_c = (ac_u >= 0 && ac_v >= 0 && ac_u != 10 && ac_v != 10 && ac_u != ac_v);
                            if (ns_p) sel *= sqrt_omf;
                            if (ns_c) sel *= sqrt_omf;
                        }
                    }
                    double fit_ratio = std::min(1.0, h[v] / std::max(1e-18, h[u]));
                    double q_uv = inv_mu * m_uv * sel * fit_ratio;
                    Q(u, v) = q_uv;
                    row_sum += q_uv;
                }
            }
            Q(u, u) = -row_sum;
        }
        BranchEigen64 out;
        Mat64 S = Mat64::Zero();
        out.db_max_error = 0.0;
        for (int u = 0; u < 64; ++u) {
            S(u, u) = Q(u, u);
            for (int v = u + 1; v < 64; ++v) {
                double f_uv = pi(u) * Q(u, v);
                double f_vu = pi(v) * Q(v, u);
                out.db_max_error = std::max(out.db_max_error, std::abs(f_uv - f_vu));
                double ss = 0.5 * (Q(u, v) * sqrt_pi(u) * inv_sqrt_pi(v) + Q(v, u) * sqrt_pi(v) * inv_sqrt_pi(u));
                S(u, v) = S(v, u) = ss;
            }
        }
        Eigen::SelfAdjointEigenSolver<Mat64> es(S);
        if (es.info() != Eigen::Success) {
            throw std::runtime_error("Dual-frame 64-codon SelfAdjointEigenSolver failed.");
        }
        out.eigenvalues = es.eigenvalues();
        for (int k = 0; k < 64; ++k) if (out.eigenvalues(k) > 0.0) out.eigenvalues(k) = 0.0;
        const Mat64& V = es.eigenvectors();
        out.U_pi = inv_sqrt_pi.asDiagonal() * V;
        out.V_pi = V.transpose() * sqrt_pi.asDiagonal();
        out.pi = pi;
        out.max_sym_scale = sqrt_pi.maxCoeff() * inv_sqrt_pi.maxCoeff();
        return out;
    }

    static std::vector<std::pair<size_t, size_t>> parse_windows(const std::string& spec, size_t num_codons) {
        std::vector<std::pair<size_t, size_t>> out;
        std::string s = GeneticCode::trim_copy(spec);
        bool is_nt = false;
        if (s.rfind("nt:", 0) == 0 || s.rfind("NT:", 0) == 0) {
            is_nt = true;
            s = s.substr(3);
        }
        std::stringstream ss(s);
        std::string tok;
        while (std::getline(ss, tok, ',')) {
            tok = GeneticCode::trim_copy(tok);
            if (tok.empty()) continue;
            size_t dash = tok.find('-');
            if (dash == std::string::npos) {
                throw std::runtime_error("Invalid --window '" + tok + "'. Expected 'start-end' (1-based).");
            }
            std::string s_a = GeneticCode::trim_copy(tok.substr(0, dash));
            std::string s_b = GeneticCode::trim_copy(tok.substr(dash + 1));
            auto all_digits = [](const std::string& x) {
                return !x.empty() && std::all_of(x.begin(), x.end(), [](unsigned char ch) {
                    return std::isdigit(ch) != 0;
                });
            };
            if (!all_digits(s_a) || !all_digits(s_b)) {
                throw std::runtime_error("Invalid --window '" + tok + "'. Expected positive 1-based 'start-end' integers.");
            }
            size_t a = std::stoull(s_a);
            size_t b = std::stoull(s_b);
            if (is_nt) {
                if (a < 1 || b < a) {
                    throw std::runtime_error("Window " + tok + " out of bounds for " + std::to_string(num_codons) + "-codon alignment.");
                }
                a = (a - 1) / 3 + 1;
                b = (b - 1) / 3 + 1;
            }
            if (a < 1 || b < a || b > num_codons) {
                throw std::runtime_error("Window " + tok + " out of bounds for " + std::to_string(num_codons) + "-codon alignment.");
            }
            out.emplace_back(a - 1, b - 1);
        }
        return out;
    }

    static DualFrameResult run(
        const Codon64Alignment& aln,
        const Tree& input_tree,
        const DualFrameSettings& settings,
        const std::vector<std::tuple<size_t, size_t, std::string>>& explicit_windows_0based = {},
        const std::string& aln_path = "",
        const std::string& tree_path = ""
    ) {
        auto t0 = std::chrono::steady_clock::now();
        DualFrameResult res;
        res.settings = settings;
        res.alignment_path = aln_path;
        res.tree_path = tree_path;
        res.num_taxa = aln.num_taxa;
        res.num_codons = aln.num_codons;
        if (aln.num_codons == 0 || aln.num_taxa < 2) {
            throw std::runtime_error("Dual-frame adjudication requires >= 2 taxa and >= 1 codon.");
        }

        auto base_gc = GeneticCode::from_name(settings.base_code);
        const auto& base_tbl = base_gc->translation_table();

        // Resolve tested frames (forward +1, +2 by default; --antisense adds -0, -1, -2)
        std::vector<int> frame_ids;
        if (!settings.frames.empty()) {
            for (const auto& fs : settings.frames) frame_ids.push_back(parse_frame_id(fs));
        } else {
            frame_ids = {F_PLUS1, F_PLUS2};
            if (settings.include_antisense) {
                frame_ids.push_back(F_MINUS0);
                frame_ids.push_back(F_MINUS1);
                frame_ids.push_back(F_MINUS2);
            }
        }
        for (int fid : frame_ids) res.frames_tested.push_back(frame_id_name(fid));

        // Build clean tree & fit (or warm-start) Frame-0 GTR + MG94 branch lengths
        Tree work_tree = input_tree;
        work_tree.compute_post_order();
        Alignment nuc_aln = aln.to_nucleotide_alignment();
        LikelihoodEngine::reconcile_tree_leaf_names(work_tree, nuc_aln);
        work_tree.compute_post_order();
        auto l2t = LikelihoodEngine::build_leaf_to_taxon_map(work_tree, nuc_aln);

        const bool use_prefit = settings.prefit_gtr.has_value() && settings.prefit_global_omega.has_value();
        GTRParameters gtr;
        if (use_prefit) {
            gtr = *settings.prefit_gtr;
        } else {
            GTRFitter gtr_fitter(work_tree, nuc_aln);
            auto gtr_fit = gtr_fitter.fit();
            work_tree = gtr_fit.tree;
            work_tree.compute_post_order();
            gtr = gtr_fit.params;
        }

        const bool need_sense_aln = !use_prefit ||
            (explicit_windows_0based.empty() && GeneticCode::trim_copy(settings.window_spec).empty() && settings.auto_discover_windows);
        Alignment sense_aln;
        if (need_sense_aln) {
            // Build codon alignment (stops masked as missing for Frame-0 MG94 / FEL fit only)
            for (size_t t = 0; t < aln.num_taxa; ++t) {
                std::string seq = aln.raw_seqs[t];
                for (size_t c = 0; c < aln.num_codons; ++c) {
                    int8_t st = aln.codons[t][c];
                    if (st >= 0 && base_tbl[st] == 10) seq.replace(3 * c, 3, "NNN");
                }
                sense_aln.add_sequence(aln.taxon_names[t], seq);
            }
            sense_aln.finalize(base_gc);
        }

        std::vector<Scalar> base_bl(work_tree.num_nodes(), 0.0);
        Scalar global_om = 0.25;
        if (use_prefit) {
            global_om = std::clamp<Scalar>(*settings.prefit_global_omega, 0.02, 3.0);
            MG94Parameters mp;
            mp.theta_AC = gtr.theta_AC; mp.theta_AT = gtr.theta_AT; mp.theta_CG = gtr.theta_CG;
            mp.theta_CT = gtr.theta_CT; mp.theta_GT = gtr.theta_GT;
            mp.alpha = 1.0; mp.beta = global_om;
            Eigen::Matrix<Scalar, 3, 4> pf = aln.pos_nuc_freqs;
            Vector cf = Vector::Zero(base_gc->num_sense_codons);
            Scalar cf_sum = 0.0;
            for (int si = 0; si < base_gc->num_sense_codons; ++si) {
                const auto& cod = base_gc->sense_codons[si];
                int8_t n0 = char_to_nuc(cod[0]), n1 = char_to_nuc(cod[1]), n2 = char_to_nuc(cod[2]);
                if (n0 >= 0 && n1 >= 0 && n2 >= 0) {
                    cf(si) = aln.pi_f3x4[(n0 << 4) | (n1 << 2) | n2];
                    cf_sum += cf(si);
                }
            }
            if (cf_sum > 0.0) cf /= cf_sum;
            MG94Matrix qm;
            qm.update(mp, pf, cf, *base_gc);
            Scalar conv = (qm.scale_factor > 1e-12) ? (3.0 / qm.scale_factor) : 1.0;
            for (const auto& nd : work_tree.nodes) {
                if (nd.id != work_tree.root_id) {
                    base_bl[nd.id] = std::clamp<Scalar>(nd.branch_length * conv, 1e-5, 25.0);
                }
            }
        } else {
            Tree mg_t = work_tree;
            MG94Fitter mg_f(mg_t, sense_aln);
            MG94Parameters mp;
            mp.theta_AC = gtr.theta_AC; mp.theta_AT = gtr.theta_AT; mp.theta_CG = gtr.theta_CG;
            mp.theta_CT = gtr.theta_CT; mp.theta_GT = gtr.theta_GT;
            auto mf = mg_f.fit_omega_and_scale(1.0, mp);
            global_om = std::clamp<Scalar>(mf.x_opt(0), 0.02, 3.0);
            mp.alpha = 1.0; mp.beta = global_om;
            MG94Matrix qm;
            qm.update(mp, sense_aln.pos_nuc_frequencies, sense_aln.codon_frequencies_f3x4, *base_gc);
            Scalar conv = (qm.scale_factor > 1e-12) ? (3.0 / qm.scale_factor) : 1.0;
            for (const auto& nd : mf.tree.nodes) {
                if (nd.id != mf.tree.root_id) {
                    base_bl[nd.id] = std::clamp<Scalar>(nd.branch_length * conv, 1e-5, 25.0);
                }
            }
        }
        res.frame0_global_omega = global_om;

        const double eps0 = std::clamp<double>(settings.stop_penalty, 1e-8, 1.0);
        const double mu_mut = Codon64RegimeEigen::compute_code_invariant_mu(
            aln.pos_nuc_freqs, aln.pi_f3x4, gtr, 0.0, 0.0);
        const double inv_mu = 1.0 / std::max(1e-12, mu_mut);
        res.mu_mut_scale = mu_mut;

        // Common baseline Frame-0 root stationary distribution pi_0 across ALL 4 models
        Vec64 root_pi0 = Vec64::Zero();
        {
            double z = 0.0;
            for (int u = 0; u < 64; ++u) {
                root_pi0(u) = ((base_tbl[u] == 10) ? eps0 : 1.0) * aln.pi_f3x4[u];
                z += root_pi0(u);
            }
            root_pi0 /= z;
        }

        // Fit 4-class discrete Frame-0 omega_0 weights across whole alignment (marginalizing site protein constraint)
        std::array<Scalar, 4> om_grid = {
            std::clamp<Scalar>(0.05 * global_om, 0.005, 0.15),
            std::clamp<Scalar>(0.40 * global_om, 0.05, 0.60),
            std::clamp<Scalar>(1.00 * global_om, 0.20, 1.50),
            std::clamp<Scalar>(2.20 * global_om, 0.80, 4.00)
        };
        std::array<Scalar, 4> om_w = {0.25, 0.25, 0.25, 0.25};
        std::vector<int> br0(work_tree.num_nodes(), 0);
        {
            std::array<std::vector<double>, 4> class_pat_ll;
            for (int c = 0; c < 4; ++c) {
                Codon64RegimeParams p;
                p.gtr = gtr; p.omega = om_grid[c]; p.stop_penalty = eps0;
                Codon64RegimeEigen rg;
                rg.update(base_tbl, aln.pos_nuc_freqs, aln.pi_f3x4, p);
                std::vector<Codon64RegimeEigen> regs = {rg};
                (void)CodeScanAnalyzer::compute_log_likelihood_64(work_tree, aln, l2t, br0, regs, base_bl, &class_pat_ll[c]);
            }
            // Fast EM (25 iterations) for simplex mixture weights
            const size_t P = aln.patterns.size();
            for (int it = 0; it < 25; ++it) {
                std::array<double, 4> acc{0.0, 0.0, 0.0, 0.0};
                double tot_w = 0.0;
                for (size_t pid = 0; pid < P; ++pid) {
                    double mx = -1e18;
                    for (int c = 0; c < 4; ++c) mx = std::max(mx, std::log(std::max(1e-12, om_w[c])) + class_pat_ll[c][pid]);
                    double s = 0.0;
                    std::array<double, 4> pr{};
                    for (int c = 0; c < 4; ++c) {
                        pr[c] = std::exp(std::log(std::max(1e-12, om_w[c])) + class_pat_ll[c][pid] - mx);
                        s += pr[c];
                    }
                    double pw = static_cast<double>(aln.patterns[pid].weight);
                    tot_w += pw;
                    for (int c = 0; c < 4; ++c) acc[c] += pw * (pr[c] / std::max(1e-300, s));
                }
                for (int c = 0; c < 4; ++c) om_w[c] = std::max(1e-4, acc[c] / std::max(1.0, tot_w));
                double sw = om_w[0] + om_w[1] + om_w[2] + om_w[3];
                for (int c = 0; c < 4; ++c) om_w[c] /= sw;
            }
        }
        res.frame0_omega_classes = om_grid;
        res.frame0_omega_weights = om_w;

        // Reconstruct MAP ancestral 64-codon state at every node & site for flanking context
        const size_t N_nodes = work_tree.num_nodes();
        const size_t C = aln.num_codons;

        // Resolve candidate windows before ancestral reconstruction so explicit windows only decode [s0-1, e0+1]
        std::vector<std::tuple<size_t, size_t, std::string>> cand_windows = explicit_windows_0based;
        if (cand_windows.empty() && !GeneticCode::trim_copy(settings.window_spec).empty()) {
            for (auto [a, b] : parse_windows(settings.window_spec, C)) {
                cand_windows.emplace_back(a, b, "explicit");
            }
        }
        if (cand_windows.empty() && settings.auto_discover_windows) {
            // (a) Fast FEL dS-suppressed island scan
            if (C >= 20) {
                FELSettings fs;
                fs.compute_ancestral_subs = false;
                fs.full_model = false;
                FELAnalyzer fel = FELAnalyzer::create_and_fit(work_tree, sense_aln, fs);
                fel.run();
                Scalar sum_a = 0.0, sum_a2 = 0.0;
                for (size_t c = 0; c < C; ++c) {
                    Scalar wa = std::min<Scalar>(5.0, fel.site_results[c].alpha);
                    sum_a += wa; sum_a2 += wa * wa;
                }
                Scalar mean_a = std::max<Scalar>(0.15, sum_a / static_cast<Scalar>(C));
                Scalar sd_a = std::sqrt(std::max<Scalar>(0.04, (sum_a2 / static_cast<Scalar>(C)) - mean_a * mean_a));
                size_t wl = std::max<size_t>(settings.min_island_codons, std::min<size_t>(11, C / 3));
                for (size_t s = 0; s + wl <= C; ++s) {
                    size_t best_e = s + wl - 1;
                    Scalar best_p = 1.0;
                    for (size_t e = s + wl - 1; e < std::min<size_t>(C, s + 30); ++e) {
                        size_t span = e - s + 1;
                        Scalar ws = 0.0;
                        for (size_t k = s; k <= e; ++k) ws += std::min<Scalar>(5.0, fel.site_results[k].alpha);
                        Scalar wm = ws / static_cast<Scalar>(span);
                        if (wm > 0.35 * mean_a) continue;
                        Scalar z = (mean_a - wm) / (sd_a / std::sqrt(static_cast<Scalar>(span)));
                        Scalar pv = 0.5 * std::erfc(z / std::sqrt(2.0));
                        if (pv < best_p) { best_p = pv; best_e = e; }
                    }
                    if (best_p <= 0.015) {
                        cand_windows.emplace_back(s, best_e, "dS_island");
                        s = best_e;
                    }
                }
            }
            // (b) Conserved stop-free alternative-frame ORFs across active frames
            auto rc_nuc = [](char c) -> int8_t {
                int8_t n = char_to_nuc(c);
                return (n >= 0) ? static_cast<int8_t>(3 - n) : int8_t(-1);
            };
            for (int fid : frame_ids) {
                const bool is_rev = (fid == F_MINUS0 || fid == F_MINUS1 || fid == F_MINUS2);
                const int off = (fid == F_PLUS1) ? 1 : ((fid == F_PLUS2) ? 2 : ((fid == F_MINUS0) ? 0 : ((fid == F_MINUS1) ? 1 : 2)));
                std::vector<bool> col_ok(C, false);
                for (size_t c = 0; c < C; ++c) {
                    size_t valid_t = 0, clean_t = 0;
                    for (size_t t = 0; t < aln.num_taxa; ++t) {
                        const std::string& raw = aln.raw_seqs[t];
                        size_t j_nt = 3 * c + static_cast<size_t>(off);
                        if (j_nt + 2 >= raw.size()) continue;
                        int8_t n0, n1, n2;
                        if (!is_rev) {
                            n0 = char_to_nuc(raw[j_nt]); n1 = char_to_nuc(raw[j_nt + 1]); n2 = char_to_nuc(raw[j_nt + 2]);
                        } else {
                            if (j_nt >= raw.size()) continue;
                            size_t r0 = raw.size() - 1 - j_nt;
                            if (r0 < 2) continue;
                            n0 = rc_nuc(raw[r0]); n1 = rc_nuc(raw[r0 - 1]); n2 = rc_nuc(raw[r0 - 2]);
                        }
                        if (n0 < 0 || n1 < 0 || n2 < 0) continue;
                        valid_t++;
                        if (base_tbl[(n0 << 4) | (n1 << 2) | n2] != 10) clean_t++;
                    }
                    col_ok[c] = (valid_t >= 2 && static_cast<double>(clean_t) / static_cast<double>(valid_t) >= 0.80);
                }
                size_t run_s = 0;
                for (size_t c = 0; c <= C; ++c) {
                    if (c < C && col_ok[c]) continue;
                    size_t len = c - run_s;
                    if (len >= settings.min_orf_codons && c > run_s) {
                        size_t ws = run_s, we = c - 1;
                        if (is_rev) {
                            const size_t c_end = c - 1;
                            ws = (C - 1) - c_end;
                            we = (C - 1) - run_s;
                            // Trim ws rightward if the shifted antisense triplet at c_end crosses 3*ws
                            if (off > 0 && ws < we) {
                                const size_t j_end = 3 * c_end + static_cast<size_t>(off);
                                if (3 * C > j_end + 3) {
                                    const size_t r0_lo = (3 * C - 1 - j_end) - 2;
                                    if (r0_lo < 3 * ws) {
                                        ws += 1;
                                    }
                                } else {
                                    ws += 1;
                                }
                            }
                        }
                        bool overlaps = false;
                        for (const auto& [ea, eb, esrc] : cand_windows) {
                            (void)esrc;
                            size_t ov = (std::min(eb, we) >= std::max(ea, ws)) ? (std::min(eb, we) - std::max(ea, ws) + 1) : 0;
                            size_t un = std::max(eb, we) - std::min(ea, ws) + 1;
                            if (un > 0 && static_cast<double>(ov) / static_cast<double>(un) >= 0.60) { overlaps = true; break; }
                        }
                        if (!overlaps) cand_windows.emplace_back(ws, we, "conserved_orf");
                    }
                    run_s = c + 1;
                }
            }
        }
        if (cand_windows.empty()) {
            cand_windows.emplace_back(0, C - 1, "full_alignment");
        }

        // Reconstruct MAP ancestral 64-codon state only on [s0-1, e0+1] for candidate windows
        std::vector<uint8_t> active_codon_mask(C, 0);
        for (const auto& [s0, e0, src] : cand_windows) {
            (void)src;
            size_t lo = (s0 > 0) ? (s0 - 1) : 0;
            size_t hi = std::min(C - 1, e0 + 1);
            for (size_t s = lo; s <= hi; ++s) active_codon_mask[s] = 1;
        }
        std::vector<std::vector<int8_t>> anc_map;
        {
            Codon64RegimeParams p0;
            p0.gtr = gtr; p0.omega = global_om; p0.stop_penalty = eps0;
            Codon64RegimeEigen rg0;
            rg0.update(base_tbl, aln.pos_nuc_freqs, aln.pi_f3x4, p0);
            std::vector<Codon64RegimeEigen> regs0 = {rg0};
            anc_map = CodeScanAnalyzer::compute_all_site_posteriors_64(
                work_tree, aln, l2t, br0, regs0, base_bl, &active_codon_mask
            );
        }

        auto get_ctx = [&](size_t nid, size_t site_i) -> FlankCtx {
            FlankCtx ctx;
            if (site_i > 0) {
                int8_t lc = anc_map[nid][site_i - 1];
                if (lc >= 0) { ctx.b[0] = static_cast<int8_t>((lc >> 2) & 3); ctx.b[1] = static_cast<int8_t>(lc & 3); }
            }
            if (site_i + 1 < C) {
                int8_t rc = anc_map[nid][site_i + 1];
                if (rc >= 0) { ctx.b[2] = static_cast<int8_t>((rc >> 4) & 3); ctx.b[3] = static_cast<int8_t>((rc >> 2) & 3); }
            }
            return ctx;
        };

        // Hoist the 4 rho_nt=1.0 Frame-0 eigensystems once for M0_F0 and all M1_RNA grid/Brent evaluations
        std::array<BranchEigen64, 4> base_eigs;
        for (int cl = 0; cl < 4; ++cl) {
            if (om_w[cl] <= 1e-6) continue;
            FlankCtx dummy;
            base_eigs[cl] = build_branch_eigen(base_tbl, aln.pos_nuc_freqs, aln.pi_f3x4, gtr, inv_mu,
                                               1.0, om_grid[cl], false, 0, 1.0, eps0, 1.0, dummy, dummy);
        }

        // Helper: evaluate window site-wise marginal log-likelihoods under M0/M1 (context-free) or M2/M3 (context-conditioned)
        auto eval_window = [&](size_t s0, size_t e0, double rho_nt, bool use_alt, int fid, double omega_f, double eps_f,
                               double& out_tot, double& out_odd, double& out_even, double& out_db) {
            out_tot = 0.0; out_odd = 0.0; out_even = 0.0; out_db = 0.0;
            const size_t W = e0 - s0 + 1;
            std::vector<Vec64> msg(N_nodes, Vec64::Ones());
            Vec64 tmp, cm;
            if (!use_alt) {
                for (int cl = 0; cl < 4; ++cl) {
                    if (om_w[cl] <= 1e-6) continue;
                    out_db = std::max(out_db, base_eigs[cl].db_max_error * rho_nt);
                }
                for (size_t i = s0; i <= e0; ++i) {
                    double mx = -1e18;
                    std::array<double, 4> terms{-1e18, -1e18, -1e18, -1e18};
                    for (int cl = 0; cl < 4; ++cl) {
                        if (om_w[cl] <= 1e-6) continue;
                        double ls = 0.0;
                        for (int32_t nid : work_tree.post_order) {
                            if (work_tree.nodes[nid].is_leaf) {
                                uint64_t mk = aln.masks[l2t[nid]][i];
                                for (int s = 0; s < 64; ++s) msg[nid](s) = (mk & (uint64_t(1) << s)) ? 1.0 : 0.0;
                            } else {
                                msg[nid].setOnes();
                                for (int32_t ch : work_tree.nodes[nid].children) {
                                    base_eigs[cl].apply_transition_to_vec(rho_nt * base_bl[ch], msg[ch], tmp, cm);
                                    msg[nid].array() *= cm.array();
                                }
                                double mm = msg[nid].maxCoeff();
                                if (mm > 0.0) { msg[nid] /= mm; ls += std::log(mm); }
                                else { ls += -1e12; }
                            }
                        }
                        double sm = root_pi0.dot(msg[work_tree.root_id]);
                        terms[cl] = std::log(om_w[cl]) + ((sm > 0.0) ? (std::log(sm) + ls) : -1e12);
                        mx = std::max(mx, terms[cl]);
                    }
                    double se = 0.0;
                    for (int cl = 0; cl < 4; ++cl) if (terms[cl] > -1e17) se += std::exp(terms[cl] - mx);
                    double sll = mx + std::log(std::max(1e-300, se));
                    out_tot += sll;
                    if (((i - s0) & 1) == 0) out_odd += sll;
                    else out_even += sll;
                }
            } else {
                // Pre-pack masked branch contexts across window sites & decompose unique eigensystems in parallel
                std::vector<std::vector<uint64_t>> ctx_key(W, std::vector<uint64_t>(N_nodes, 0));
                std::unordered_map<uint64_t, BranchEigen64> cache;
                std::unordered_map<uint64_t, size_t> seen_idx;
                struct EigenJob {
                    int cl;
                    uint64_t key;
                    FlankCtx cp;
                    FlankCtx cc;
                };
                std::vector<EigenJob> jobs;
                for (size_t i = s0; i <= e0; ++i) {
                    size_t wi = i - s0;
                    for (int32_t nid : work_tree.post_order) {
                        if (nid == work_tree.root_id) continue;
                        int32_t pid = work_tree.nodes[nid].parent_id;
                        FlankCtx cp = mask_flank_for_frame(fid, get_ctx(static_cast<size_t>(pid), i));
                        FlankCtx cc = mask_flank_for_frame(fid, get_ctx(static_cast<size_t>(nid), i));
                        uint64_t ckey = (static_cast<uint64_t>(cp.pack()) << 16) | static_cast<uint64_t>(cc.pack());
                        ctx_key[wi][nid] = ckey;
                        for (int cl = 0; cl < 4; ++cl) {
                            if (om_w[cl] <= 1e-6) continue;
                            uint64_t key = (static_cast<uint64_t>(cl) << 32) | ckey;
                            if (seen_idx.emplace(key, jobs.size()).second) {
                                jobs.push_back({cl, key, cp, cc});
                            }
                        }
                    }
                }
                std::vector<BranchEigen64> built(jobs.size());
                const int n_job_threads = (jobs.size() >= 4) ? LikelihoodEngine::optimal_omp_threads(jobs.size(), 2) : 1;
                if (n_job_threads <= 1) {
                    for (size_t j = 0; j < jobs.size(); ++j) {
                        built[j] = build_branch_eigen(
                            base_tbl, aln.pos_nuc_freqs, aln.pi_f3x4, gtr, inv_mu,
                            rho_nt, om_grid[jobs[j].cl], true, fid, omega_f, eps0, eps_f,
                            jobs[j].cp, jobs[j].cc);
                    }
                } else {
                    #pragma omp parallel for num_threads(n_job_threads) schedule(static)
                    for (size_t j = 0; j < jobs.size(); ++j) {
                        built[j] = build_branch_eigen(
                            base_tbl, aln.pos_nuc_freqs, aln.pi_f3x4, gtr, inv_mu,
                            rho_nt, om_grid[jobs[j].cl], true, fid, omega_f, eps0, eps_f,
                            jobs[j].cp, jobs[j].cc);
                    }
                }
                cache.reserve(jobs.size());
                for (size_t j = 0; j < jobs.size(); ++j) {
                    out_db = std::max(out_db, built[j].db_max_error);
                    cache.emplace(jobs[j].key, std::move(built[j]));
                }
                for (size_t i = s0; i <= e0; ++i) {
                    size_t wi = i - s0;
                    double mx = -1e18;
                    std::array<double, 4> terms{-1e18, -1e18, -1e18, -1e18};
                    for (int cl = 0; cl < 4; ++cl) {
                        if (om_w[cl] <= 1e-6) continue;
                        double ls = 0.0;
                        for (int32_t nid : work_tree.post_order) {
                            if (work_tree.nodes[nid].is_leaf) {
                                uint64_t mk = aln.masks[l2t[nid]][i];
                                for (int s = 0; s < 64; ++s) msg[nid](s) = (mk & (uint64_t(1) << s)) ? 1.0 : 0.0;
                            } else {
                                msg[nid].setOnes();
                                for (int32_t ch : work_tree.nodes[nid].children) {
                                    uint64_t key = (static_cast<uint64_t>(cl) << 32) | ctx_key[wi][ch];
                                    cache.at(key).apply_transition_to_vec(base_bl[ch], msg[ch], tmp, cm);
                                    msg[nid].array() *= cm.array();
                                }
                                double mm = msg[nid].maxCoeff();
                                if (mm > 0.0) { msg[nid] /= mm; ls += std::log(mm); }
                                else { ls += -1e12; }
                            }
                        }
                        FlankCtx c_root = mask_flank_for_frame(fid, get_ctx(static_cast<size_t>(work_tree.root_id), i));
                        Vec64 root_pi_f = Vec64::Zero();
                        double z_root = 0.0;
                        for (int u = 0; u < 64; ++u) {
                            double hu = (base_tbl[u] == 10) ? eps0 : 1.0;
                            if (eps_f < 1.0 && alt_has_stop(fid, u, c_root, base_tbl)) hu *= eps_f;
                            root_pi_f(u) = hu * aln.pi_f3x4[u];
                            z_root += root_pi_f(u);
                        }
                        if (z_root > 0.0) root_pi_f /= z_root;
                        else root_pi_f = root_pi0;
                        double sm = root_pi_f.dot(msg[work_tree.root_id]);
                        terms[cl] = std::log(om_w[cl]) + ((sm > 0.0) ? (std::log(sm) + ls) : -1e12);
                        mx = std::max(mx, terms[cl]);
                    }
                    double se = 0.0;
                    for (int cl = 0; cl < 4; ++cl) if (terms[cl] > -1e17) se += std::exp(terms[cl] - mx);
                    double sll = mx + std::log(std::max(1e-300, se));
                    out_tot += sll;
                    if ((wi & 1) == 0) out_odd += sll;
                    else out_even += sll;
                }
            }
        };

        // Adjudicate each candidate window
        for (const auto& [s0, e0, src] : cand_windows) {
            DualFrameWindowResult wr;
            wr.start_codon_1based = s0 + 1;
            wr.end_codon_1based = e0 + 1;
            wr.num_codons = e0 - s0 + 1;
            wr.source = src;

            double db0 = 0.0;
            eval_window(s0, e0, 1.0, false, 0, 1.0, 1.0, wr.ll_f0, wr.ll_odd_f0, wr.ll_even_f0, db0);
            res.max_db_error = std::max(res.max_db_error, db0);

            // M1_RNA: 1D optimization over frame-blind cis-nucleotide scalar rho_nt in [0.005, 2.0]
            auto rna_obj = [&](Scalar lrho) -> Scalar {
                double tot = 0.0, odd = 0.0, even = 0.0, db = 0.0;
                eval_window(s0, e0, std::exp(lrho), false, 0, 1.0, 1.0, tot, odd, even, db);
                return -tot;
            };
            Scalar best_lrho = 0.0, best_rna_nll = -wr.ll_f0;
            for (Scalar rs : {Scalar(0.05), Scalar(0.15), Scalar(0.35), Scalar(0.7), Scalar(1.0), Scalar(1.4)}) {
                Scalar v = rna_obj(std::log(rs));
                if (v < best_rna_nll) { best_rna_nll = v; best_lrho = std::log(rs); }
            }
            auto [opt_lrho, opt_rnll] = Brent1D::minimize(rna_obj, std::log(0.005), best_lrho, std::log(2.0), 1e-3, 18);
            if (opt_rnll < best_rna_nll) { best_rna_nll = opt_rnll; best_lrho = opt_lrho; }
            wr.rho_rna = std::exp(best_lrho);
            double dbr = 0.0;
            eval_window(s0, e0, wr.rho_rna, false, 0, 1.0, 1.0, wr.ll_rna, wr.ll_odd_rna, wr.ll_even_rna, dbr);
            if (wr.ll_rna < wr.ll_f0) {
                wr.ll_rna = wr.ll_f0; wr.ll_odd_rna = wr.ll_odd_f0; wr.ll_even_rna = wr.ll_even_f0; wr.rho_rna = 1.0;
            }
            res.max_db_error = std::max(res.max_db_error, dbr);
            wr.lrt_rna_vs_f0 = std::max<Scalar>(0.0, 2.0 * (wr.ll_rna - wr.ll_f0));
            wr.p_rna_vs_f0 = stats::chi2_p_value(wr.lrt_rna_vs_f0, 1.0);

            // Evaluate M2_StopFree(f) and M3_Dual(f) for each requested alternative frame
            int best_idx = 0;
            double best_dual_ll = -1e18;
            for (size_t fi = 0; fi < frame_ids.size(); ++fi) {
                int fid = frame_ids[fi];
                DualFrameFrameFit ff;
                ff.frame = frame_id_name(fid);
                ff.alt_stop_free_fraction = compute_alt_stop_free_fraction(aln, base_tbl, fid, s0, e0);

                double sf_odd = 0.0, sf_even = 0.0, db_sf = 0.0;
                eval_window(s0, e0, 1.0, true, fid, 1.0, eps0, ff.ll_stopfree, sf_odd, sf_even, db_sf);
                ff.db_max_error = std::max(ff.db_max_error, db_sf);

                auto dual_obj = [&](Scalar lom) -> Scalar {
                    double tot = 0.0, odd = 0.0, even = 0.0, db = 0.0;
                    eval_window(s0, e0, 1.0, true, fid, std::exp(lom), eps0, tot, odd, even, db);
                    return -tot;
                };
                Scalar best_lom = 0.0, best_dnll = -ff.ll_stopfree;
                for (Scalar os : {Scalar(0.05), Scalar(0.15), Scalar(0.35), Scalar(0.7), Scalar(1.0), Scalar(1.8)}) {
                    Scalar v = dual_obj(std::log(os));
                    if (v < best_dnll) { best_dnll = v; best_lom = std::log(os); }
                }
                auto [opt_lom, opt_dnll] = Brent1D::minimize(dual_obj, std::log(0.001), best_lom, std::log(5.0), 2e-3, 14);
                if (opt_dnll < best_dnll) { best_dnll = opt_dnll; best_lom = opt_lom; }
                ff.omega_alt = std::exp(best_lom);
                double d_odd = 0.0, d_even = 0.0, db_d = 0.0;
                eval_window(s0, e0, 1.0, true, fid, ff.omega_alt, eps0, ff.ll_dual, d_odd, d_even, db_d);
                if (ff.ll_dual < ff.ll_stopfree) {
                    ff.ll_dual = ff.ll_stopfree; d_odd = sf_odd; d_even = sf_even; ff.omega_alt = 1.0;
                }
                ff.db_max_error = std::max(ff.db_max_error, db_d);
                res.max_db_error = std::max(res.max_db_error, ff.db_max_error);

                ff.lrt_dual_vs_stopfree = std::max<Scalar>(0.0, 2.0 * (ff.ll_dual - ff.ll_stopfree));
                ff.p_dual_vs_stopfree = stats::chi2_p_value(ff.lrt_dual_vs_stopfree, 1.0);
                ff.lrt_dual_vs_f0 = std::max<Scalar>(0.0, 2.0 * (ff.ll_dual - wr.ll_f0));
                ff.delta_ll_dual_minus_rna = ff.ll_dual - wr.ll_rna;
                ff.delta_aicc_rna_minus_dual = 2.0 * ff.delta_ll_dual_minus_rna;
                ff.dll_odd_dual_minus_rna = d_odd - wr.ll_odd_rna;
                ff.dll_even_dual_minus_rna = d_even - wr.ll_even_rna;

                if (ff.ll_dual > best_dual_ll) {
                    best_dual_ll = ff.ll_dual;
                    best_idx = static_cast<int>(fi);
                }
                wr.frame_fits.push_back(std::move(ff));
            }

            if (!wr.frame_fits.empty()) {
                const auto& bf = wr.frame_fits[best_idx];
                wr.best_alt_frame = bf.frame;
                wr.omega_alt = bf.omega_alt;
                wr.alt_stop_free_fraction = bf.alt_stop_free_fraction;
                wr.ll_stopfree = bf.ll_stopfree;
                wr.ll_dual = bf.ll_dual;
                const double m_frames = static_cast<double>(std::max<size_t>(1, wr.frame_fits.size()));
                const double p_raw = std::clamp<double>(bf.p_dual_vs_stopfree, 0.0, 1.0);
                const double p_adj = (m_frames <= 1.0)
                    ? p_raw
                    : ((p_raw < 1e-12)
                        ? std::min(1.0, m_frames * p_raw)
                        : std::clamp(-std::expm1(m_frames * std::log1p(-p_raw)), 0.0, 1.0));
                wr.lrt_dual_vs_stopfree = bf.lrt_dual_vs_stopfree;
                wr.p_dual_vs_stopfree = p_adj;
                wr.dll_dual_minus_rna = bf.delta_ll_dual_minus_rna;
                wr.delta_aicc_rna_minus_dual = bf.delta_aicc_rna_minus_dual;
                wr.dll_odd_dual_minus_rna = bf.dll_odd_dual_minus_rna;
                wr.dll_even_dual_minus_rna = bf.dll_even_dual_minus_rna;

                const bool stop_free_ok = (bf.alt_stop_free_fraction >= 0.80);
                const bool split_ok = (bf.dll_odd_dual_minus_rna >= -0.25 && bf.dll_even_dual_minus_rna >= -0.25);
                if (stop_free_ok && bf.omega_alt < 1.0 && p_adj <= 0.05 &&
                    bf.delta_aicc_rna_minus_dual >= 4.0 && split_ok) {
                    wr.call = "Dual-Coding (" + bf.frame + ")";
                } else if (stop_free_ok && bf.omega_alt < 1.0 &&
                           (wr.lrt_rna_vs_f0 >= 3.8415 || p_adj <= 0.05) &&
                           std::abs(bf.delta_aicc_rna_minus_dual) < 4.0) {
                    wr.call = "Ambiguous (Collinear Dual-Frame " + bf.frame + " vs Cis-RNA)";
                } else if (wr.rho_rna < 1.0 && wr.lrt_rna_vs_f0 >= 3.8415) {
                    wr.call = "Cis-RNA / Regulatory Element";
                } else if (stop_free_ok && (bf.ll_stopfree - wr.ll_f0) >= 2.0 &&
                           p_adj > 0.05 && wr.lrt_rna_vs_f0 < 3.8415) {
                    wr.call = "Stop-Free Non-Coding / Compositional (" + bf.frame + ")";
                } else {
                    wr.call = "Frame-0 Only";
                }
            }
            res.windows.push_back(std::move(wr));
        }

        auto t1 = std::chrono::steady_clock::now();
        res.runtime_seconds = std::chrono::duration<double>(t1 - t0).count();
        return res;
    }

    static DualFrameResult run_from_alignment(
        const Alignment& aln,
        const Tree& tree,
        const DualFrameSettings& settings,
        const std::vector<std::tuple<size_t, size_t, std::string>>& explicit_windows_0based = {}
    ) {
        std::vector<std::pair<std::string, std::string>> seqs;
        seqs.reserve(aln.num_taxa);
        for (const auto& sq : aln.sequences) seqs.emplace_back(sq.name, sq.raw_seq);
        Codon64Alignment c64 = Codon64Alignment::from_raw_sequences(seqs, aln.embedded_tree_newick);
        DualFrameSettings eff = settings;
        if (aln.code && !aln.code->name.empty()) eff.base_code = aln.code->name;
        return run(c64, tree, eff, explicit_windows_0based);
    }
};

} // namespace hyphy::analyses
