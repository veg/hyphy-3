#pragma once
// Self-contained HTML reports: the results viewer (viz/fel-viewer, or viz/ohmic-viewer for Ohmic;
// embedded at build time by cmake/EmbedViewer.cmake), its stylesheet and the analysis JSON are inlined into one file that
// opens from file:// with no network access, server, Node or Python.

#include <hyphy/report/viewer_assets.hpp>
#include <nlohmann/json.hpp>

#include <algorithm>
#include <cctype>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace hyphy::report {

// How the report presents one analysis: the nav badge (HTML), the viewer element it mounts and
// the embedded bundle that defines that element.
struct ReportViewer {
    std::string method;
    std::string badge;
    std::string tag;
    const std::string& (*js)() = assets::viewer_js;
    const std::string& (*css)() = assets::viewer_css;
};

// Analyses whose results the embedded viewer renders correctly. Extend as viewers are added.
inline const std::vector<ReportViewer>& report_viewers() {
    static const std::vector<ReportViewer> viewers = {
        {"fel", "FEL &bull; Pervasive Selection", "hyphy-fel-viewer"},
        {"meme", "MEME &bull; Episodic Selection", "hyphy-meme-viewer"},
        {"fubar", "FUBAR &bull; Bayesian Pervasive Selection", "hyphy-viewer"},
        {"slac", "SLAC &bull; Ancestral Counting", "hyphy-viewer"},
        {"dfel", "dFEL &bull; Directional Selection", "hyphy-viewer"},
        {"gard", "GARD &bull; Recombination Breakpoints", "hyphy-viewer"},
        {"absrel", "aBSREL &bull; Lineage Episodic Selection", "hyphy-viewer"},
        {"ohmic", "OHMIC &bull; Phylogenetic Network", "hyphy-ohmic-viewer", assets::ohmic_viewer_js,
         assets::ohmic_viewer_css},
    };
    return viewers;
}

inline const ReportViewer* find_viewer(const std::string& method) {
    const auto& v = report_viewers();
    auto it = std::find_if(v.begin(), v.end(), [&](const ReportViewer& r) { return r.method == method; });
    return it == v.end() ? nullptr : &*it;
}

inline const std::vector<std::string>& supported_analyses() {
    static const std::vector<std::string> methods = [] {
        std::vector<std::string> m;
        for (const auto& v : report_viewers()) m.push_back(v.method);
        return m;
    }();
    return methods;
}

inline bool has_viewer(const std::string& method) { return find_viewer(method) != nullptr; }

// Standalone interactive summary reports for methods without a bespoke hyphy-eye custom element.
struct SummaryReportSpec {
    std::string method;
    std::string badge;
};

inline const std::vector<SummaryReportSpec>& summary_reports() {
    static const std::vector<SummaryReportSpec> specs = {
        {"busted", "BUSTED &bull; Gene-Wide Episodic Selection"},
        {"busted-ph", "BUSTED-PH &bull; Phenotype-Associated Selection"},
        {"relax", "RELAX &bull; Selection Intensity"},
        {"prime", "PRIME &bull; Property-Informed Selection"},
        {"contrast-fel", "Contrast-FEL &bull; Differential Site Selection"},
        {"toggle", "TOGGLE &bull; Episodic Balancing &amp; Toggling"},
        {"mss", "MSS &bull; Synonymous Substitution Selection"},
        {"forecast", "FORECAST &bull; Mutational Fitness Projection"},
        {"tree", "TREE &bull; Maximum-Likelihood Phylogeny"},
        {"joint-align", "JOINT-ALIGN &bull; Phylogenetic Codon Alignment"},
        {"expcm", "ExpCM &bull; Experimentally Informed Codon Model"},
        {"esm-busted", "ESM-BUSTED-E &bull; Landscape-Informed Episodic Selection"},
        {"esm-fel", "ESM-FEL &bull; Landscape-Informed Pervasive Selection"},
        {"esm-meme", "ESM-MEME &bull; Matched-Landscape Episodic Selection"},
        {"esm-relax", "ESM-RELAX &bull; Landscape-Informed Intensity Shift"},
        {"esm-contrast-fel", "ESM-Contrast-FEL &bull; Landscape-Informed Differential Selection"},
    };
    return specs;
}

inline const SummaryReportSpec* find_summary_report(const std::string& method) {
    const auto& s = summary_reports();
    auto it = std::find_if(s.begin(), s.end(), [&](const SummaryReportSpec& r) { return r.method == method; });
    return it == s.end() ? nullptr : &*it;
}

namespace detail {

inline std::string lower(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return std::tolower(c); });
    return s;
}

inline std::string replace_all(std::string s, const std::string& from, const std::string& to) {
    for (size_t pos = s.find(from); pos != std::string::npos; pos = s.find(from, pos + to.size())) {
        s.replace(pos, from.size(), to);
    }
    return s;
}

inline std::string html_escape(const std::string& s) {
    std::string out;
    out.reserve(s.size());
    for (char c : s) {
        switch (c) {
            case '&': out += "&amp;"; break;
            case '<': out += "&lt;"; break;
            case '>': out += "&gt;"; break;
            case '"': out += "&quot;"; break;
            case '\'': out += "&#39;"; break;
            default: out += c;
        }
    }
    return out;
}

// '<' only occurs inside JSON strings, where < is an equivalent escape. This keeps
// sequences such as "</script>" in taxon names from terminating the inline <script> block.
inline std::string json_for_script(const std::string& json_text) {
    return replace_all(json_text, "<", "\\u003c");
}

// "</script" can only appear inside JS string or regex literals, where "<\/script" is equivalent
inline std::string js_for_script(const std::string& js) {
    return replace_all(replace_all(js, "</script", "<\\/script"), "</SCRIPT", "<\\/SCRIPT");
}

inline std::string css_for_style(const std::string& css) {
    return replace_all(css, "</style", "<\\/style");
}

inline std::string basename(const std::string& path) {
    auto slash = path.find_last_of("/\\");
    return slash == std::string::npos ? path : path.substr(slash + 1);
}

// Site-table column names, from either the [[name, description], ...] array
// or the { name: description } object that hyphy3 MEME writes
inline std::vector<std::string> mle_header_names(const nlohmann::json& j) {
    std::vector<std::string> names;
    if (!j.contains("MLE") || !j["MLE"].is_object() || !j["MLE"].contains("headers")) return names;
    const auto& headers = j["MLE"]["headers"];
    if (headers.is_array()) {
        for (const auto& h : headers) {
            const auto& name = h.is_array() && !h.empty() ? h[0] : h;
            if (name.is_string()) names.push_back(name.get<std::string>());
        }
    } else if (headers.is_object()) {
        for (const auto& item : headers.items()) names.push_back(item.key());
    }
    return names;
}

// Legacy files without a usable info: structural signatures, ordered so that no
// method is taken for one whose layout it shares (detectMethod in the viewer
// checks the same signatures in the same order)
inline std::string method_from_layout(const nlohmann::json& j) {
    const auto names = mle_header_names(j);
    auto has_header = [&](const std::string& name) {
        return std::find(names.begin(), names.end(), name) != names.end();
    };
    auto object_at = [&](const char* key) -> const nlohmann::json& {
        static const nlohmann::json empty = nlohmann::json::object();
        return j.contains(key) && j[key].is_object() ? j[key] : empty;
    };
    const auto& tests = object_at("test results");
    const auto& fits = object_at("fits");

    if (j.contains("MLE") && j["MLE"].is_object() && j["MLE"].contains("content") &&
        j["MLE"]["content"].is_object() && j["MLE"]["content"].contains("0")) {
        const auto& first_partition = j["MLE"]["content"]["0"];
        if (first_partition.is_object() && first_partition.contains("by-site")) return "slac";
    }
    if (j.contains("grid") && j.contains("posterior")) return "fubar";
    if (has_header("P-value (overall)")) return "contrast-fel";
    if (has_header("PRIME LogL")) return "prime";
    if (fits.contains("Unconstrained model") && tests.contains("p-value")) return "busted";
    if (tests.contains("positive test results")) return "absrel";
    if (tests.contains("relaxation or intensification parameter")) return "relax";
    if (j.contains("breakpointData") && j["breakpointData"].is_object()) return "gard";

    bool beta_plus = false, alpha_eq_beta = false;
    for (const auto& n : names) {
        std::string name = lower(n);
        if (name.find("beta") != std::string::npos &&
            (name.find('+') != std::string::npos || name.find("plus") != std::string::npos)) {
            beta_plus = true;
        }
        if (name == "alpha=beta") alpha_eq_beta = true;
    }
    if (beta_plus) return "meme";
    if (alpha_eq_beta) return "fel";
    return "";
}

}  // namespace detail

// Identify the analysis that produced a result JSON (hyphy3 modern v3 or HyPhy 2.5 legacy).
// Returns a lowercase method id ("fel", "meme", "dfel", "ohmic", "contrast-fel", ...) or "" when unknown.
inline std::string detect_analysis(const nlohmann::json& j) {
    const auto& analysis = j.contains("analysis") && j["analysis"].is_object() ? j["analysis"] : nlohmann::json::object();

    // Modern v3 output carries an explicit id
    if (analysis.contains("id") && analysis["id"].is_string()) {
        std::string id = detail::lower(analysis["id"].get<std::string>());
        if (id == "directional_fel" || id == "directional-fel") return "dfel";
        if (id == "code_scan" || id == "code-scan") return "code-scan";
        if (id == "dual_frame" || id == "dual-frame") return "dual-frame";
        if (id == "busted_ph") return "busted-ph";
        if (id == "contrast_fel") return "contrast-fel";
        if (id == "joint_align") return "joint-align";
        if (id == "esm_busted") return "esm-busted";
        if (id == "esm_fel") return "esm-fel";
        if (id == "esm_meme") return "esm-meme";
        if (id == "esm_relax") return "esm-relax";
        if (id == "esm_contrast_fel") return "esm-contrast-fel";
        if (id == "hyphaeon_gen") return "hyphaeon-gen";
        return id;
    }

    // Legacy output: the info text begins with the method name ("FEL (Fixed Effects ...", "GARD : ...")
    if (analysis.contains("info") && analysis["info"].is_string()) {
        std::string info = detail::lower(analysis["info"].get<std::string>());
        size_t start = info.find_first_not_of(" \t\r\n");
        if (start != std::string::npos) {
            size_t end = info.find_first_not_of("abcdefghijklmnopqrstuvwxyz0123456789-", start);
            std::string lead = info.substr(start, end == std::string::npos ? std::string::npos : end - start);
            static const std::vector<std::string> known = {"fel", "meme", "dfel", "ohmic", "slac", "fubar", "busted",
                                                           "absrel", "relax", "prime", "gard", "contrast-fel", "bgm",
                                                           "fade"};
            if (std::find(known.begin(), known.end(), lead) != known.end()) return lead;
        }
        if (info.find("(fubar") != std::string::npos) return "fubar";
        if (start != std::string::npos && info.compare(start, 15, "directional fel") == 0) return "dfel";
        if (info.find("ohmic") != std::string::npos) return "ohmic";
    }

    if (j.contains("method") && j["method"].is_string()) {
        std::string m = detail::lower(j["method"].get<std::string>());
        if (m == "hyphaeon-gen" || m == "hyphaeon_gen") return "hyphaeon-gen";
    }

    // Legacy output without a usable info: recognize the method from its layout
    return detail::method_from_layout(j);
}

inline std::string supported_analyses_text() {
    std::string s;
    for (std::string m : supported_analyses()) {
        std::transform(m.begin(), m.end(), m.begin(), [](unsigned char c) { return std::toupper(c); });
        if (!s.empty()) s += ", ";
        s += m;
    }
    return s;
}

inline std::string all_supported_analyses_text() {
    std::string s = supported_analyses_text();
    for (const auto& r : summary_reports()) {
        std::string m = r.method;
        std::transform(m.begin(), m.end(), m.begin(), [](unsigned char c) { return std::toupper(c); });
        if (!s.empty()) s += ", ";
        s += m;
    }
    return s;
}

namespace detail {

inline std::string render_summary_report_html(
    const std::string& json_text,
    const std::string& method,
    const std::string& badge,
    const std::string& source_name
) {
    const std::string name = html_escape(basename(source_name));
    const std::string method_js = json_for_script(nlohmann::json(method).dump());
    const std::string source_name_js = json_for_script(nlohmann::json(basename(source_name)).dump());
    const std::string safe_json = json_for_script(json_text);

    std::ostringstream html;
    html << R"HTML(<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8" />
  <meta name="viewport" content="width=device-width, initial-scale=1.0" />
  <title>HyPhy )HTML" << badge << " &mdash; " << name << R"HTML(</title>
  <style>
    * { box-sizing: border-box; margin: 0; padding: 0; }
    html, body {
      background-color: #F2F2EF; color: #1A1A18;
      font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Helvetica, Arial, sans-serif;
      font-size: 13px; line-height: 1.45;
      -webkit-font-smoothing: antialiased;
    }
    .app-nav {
      position: sticky; top: 0; height: 42px; background-color: #FFFFFF;
      border-bottom: 1px solid #D1D1CB;
      display: flex; align-items: center; justify-content: space-between;
      padding: 0 20px; font-size: 11px; z-index: 100;
    }
    .app-brand {
      display: flex; align-items: center; gap: 10px; font-weight: 700; color: #1A1A18;
      letter-spacing: 1.2px; text-transform: uppercase;
    }
    .app-brand-badge {
      background-color: #1A1A18; color: #FFFFFF; padding: 2px 6px; border-radius: 2px;
      font-size: 10px; font-weight: 700; letter-spacing: 0.8px;
    }
    .app-brand-dot { color: #EB5E28; font-size: 12px; }
    .app-nav-meta { display: flex; align-items: center; gap: 8px; }
    .app-nav-title {
      color: #767672; font-family: "SF Mono", Monaco, monospace; font-size: 11px;
      background-color: #EDEDE9; border: 1px solid #D1D1CB; border-radius: 2px; padding: 2px 8px;
    }
    .app-nav-format { font-weight: 700; letter-spacing: 0.5px; color: #1A1A18; }
    .btn {
      background: #1A1A18; color: #FFFFFF; border: none; border-radius: 2px;
      padding: 4px 10px; font-size: 11px; font-weight: 600; cursor: pointer;
    }
    .btn:hover { background: #33332F; }
    main { max-width: 1280px; margin: 0 auto; padding: 18px 20px 40px; }
    .card {
      background: #FFFFFF; border: 1px solid #D1D1CB; border-radius: 4px;
      padding: 16px; margin-bottom: 14px;
    }
    .card h2 {
      font-size: 12px; font-weight: 700; text-transform: uppercase;
      letter-spacing: 0.8px; color: #4A4A46; margin-bottom: 10px;
      border-bottom: 1px solid #EDEDE9; padding-bottom: 6px;
    }
    .kpi-grid {
      display: grid; grid-template-columns: repeat(auto-fit, minmax(170px, 1fr)); gap: 10px;
    }
    .kpi {
      background: #F8F8F6; border: 1px solid #E2E2DC; border-radius: 3px; padding: 10px 12px;
    }
    .kpi .k { font-size: 10px; text-transform: uppercase; letter-spacing: 0.6px; color: #767672; }
    .kpi .v {
      font-size: 17px; font-weight: 700; color: #1A1A18; margin-top: 2px;
      font-variant-numeric: tabular-nums; word-break: break-word;
    }
    .kv-block {
      background: #F8F8F6; border: 1px solid #E2E2DC; border-radius: 3px;
      padding: 10px 12px; margin-bottom: 8px;
    }
    .kv-block h3 { font-size: 12px; font-weight: 700; color: #EB5E28; margin-bottom: 6px; }
    .kv-row { display: flex; flex-wrap: wrap; gap: 6px 18px; font-size: 12px; }
    .kv-item b { color: #4A4A46; font-weight: 600; }
    .controls { display: flex; align-items: center; gap: 10px; margin-bottom: 10px; }
    .controls input {
      border: 1px solid #D1D1CB; border-radius: 2px; padding: 5px 9px; font-size: 12px;
      width: 260px; background: #FFFFFF; color: #1A1A18;
    }
    .table-wrap { overflow-x: auto; max-height: 560px; overflow-y: auto; border: 1px solid #E2E2DC; }
    table { width: 100%; border-collapse: collapse; font-size: 12px; }
    th, td {
      padding: 6px 9px; border-bottom: 1px solid #EDEDE9; text-align: left;
      white-space: nowrap;
    }
    th {
      position: sticky; top: 0; background: #F5F5F2; color: #33332F;
      font-weight: 700; cursor: pointer; user-select: none; border-bottom: 1px solid #D1D1CB;
    }
    th:hover { background: #E9E9E4; }
    td.num, th.num { text-align: right; font-variant-numeric: tabular-nums; }
    tr:hover td { background: #FAF9F5; }
    .pill {
      display: inline-block; padding: 1px 6px; border-radius: 2px; font-size: 11px;
      background: #EDEDE9; color: #1A1A18; font-weight: 600;
    }
    .muted { color: #767672; font-size: 11px; }
  </style>
</head>
<body>
  <nav class="app-nav">
    <div class="app-brand">
      <span class="app-brand-badge">HYPHY 3</span>
      <span>)HTML" << badge << R"HTML(</span>
      <span class="app-brand-dot">&#9679;</span>
    </div>
    <div class="app-nav-meta">
      <div class="app-nav-title app-nav-format" id="format-chip">JSON</div>
      <div class="app-nav-title"><span>)HTML" << name << R"HTML(</span></div>
      <button class="btn" id="btn-download" type="button">Download JSON</button>
    </div>
  </nav>
  <main id="report-root"></main>
  <script>
    const payload = )HTML" << safe_json << R"HTML(;
    (function () {
      const METHOD = )HTML" << method_js << R"HTML(;
      const SOURCE_NAME = )HTML" << source_name_js << R"HTML(;
      const esc = (s) => String(s ?? '')
        .replace(/&/g, '&amp;').replace(/</g, '&lt;')
        .replace(/>/g, '&gt;').replace(/"/g, '&quot;').replace(/'/g, '&#39;');
      const fmtVal = (v) => {
        if (v === null || v === undefined) return '—';
        if (typeof v === 'number') {
          if (!Number.isFinite(v)) return '—';
          if (Number.isInteger(v)) return String(v);
          const av = Math.abs(v);
          if (av > 0 && (av < 1e-3 || av >= 1e5)) return v.toExponential(3);
          return v.toFixed(4);
        }
        if (typeof v === 'boolean') return v ? 'Yes' : 'No';
        if (Array.isArray(v)) return v.map((x) => (typeof x === 'number' ? fmtVal(x) : String(x ?? ''))).join(', ');
        if (typeof v === 'object') return JSON.stringify(v);
        return String(v);
      };

      const isV3 = Boolean(payload && payload.schema_version);
      document.getElementById('format-chip').textContent = isV3 ? ('hyphy3 v' + String(payload.schema_version)) : 'HyPhy 2.5 legacy';
      document.getElementById('btn-download').addEventListener('click', function () {
        const blob = new Blob([JSON.stringify(payload, null, 2)], { type: 'application/json' });
        const a = document.createElement('a');
        a.href = URL.createObjectURL(blob);
        a.download = (SOURCE_NAME || (METHOD + '.json')).replace(/&[a-z0-9#]+;/gi, '_');
        a.click();
      });

      const sections = [];

      // 1. Summary KPIs
      const kpis = [];
      const ds = payload.dataset || payload.input || {};
      const nTaxa = Array.isArray(ds.taxa) ? ds.taxa.length : (ds['number of sequences'] ?? ds.num_taxa);
      const nSites = ds.codon_sites ?? ds['number of sites'] ?? ds.num_sites ?? ds.sites;
      const nPats = ds.unique_patterns ?? ds.num_patterns;
      const gcode = ds.genetic_code ?? (payload.analysis && payload.analysis.settings && payload.analysis.settings.genetic_code);
      if (nTaxa !== undefined) kpis.push(['Taxa', nTaxa]);
      if (nSites !== undefined) kpis.push(['Sites / Codons', nSites]);
      if (nPats !== undefined) kpis.push(['Unique Patterns', nPats]);
      if (gcode !== undefined) kpis.push(['Genetic Code', gcode]);
      if (payload.analysis && payload.analysis.name) kpis.push(['Analysis', payload.analysis.name]);
      if (payload.esm_baseline) {
        const eb = payload.esm_baseline;
        if (eb.beta_0 !== undefined) kpis.push(['ESM beta_0', eb.beta_0]);
        if (eb.omega_0 !== undefined) kpis.push(['ESM omega_0', eb.omega_0]);
        if (eb.delta_log_likelihood !== undefined) kpis.push(['ESM dLL vs MG94', eb.delta_log_likelihood]);
      }
      if (kpis.length > 0) {
        sections.push('<section class="card"><h2>Summary</h2><div class="kpi-grid">' +
          kpis.map(([k, v]) => '<div class="kpi"><div class="k">' + esc(k) + '</div><div class="v">' + esc(fmtVal(v)) + '</div></div>').join('') +
          '</div></section>');
      }

      // 2. Statistical tests
      const testsObj = payload.statistical_tests || payload['test results'] || null;
      if (testsObj && typeof testsObj === 'object') {
        let html = '';
        const flat = [];
        Object.entries(testsObj).forEach(([k, v]) => {
          if (v && typeof v === 'object' && !Array.isArray(v)) {
            const items = Object.entries(v).map(([sk, sv]) =>
              '<span class="kv-item"><b>' + esc(sk) + ':</b> ' + esc(fmtVal(sv)) + '</span>').join('');
            html += '<div class="kv-block"><h3>' + esc(k) + '</h3><div class="kv-row">' + items + '</div></div>';
          } else {
            flat.push('<span class="kv-item"><b>' + esc(k) + ':</b> ' + esc(fmtVal(v)) + '</span>');
          }
        });
        if (flat.length > 0) {
          html = '<div class="kv-block"><div class="kv-row">' + flat.join('') + '</div></div>' + html;
        }
        sections.push('<section class="card"><h2>Statistical Tests</h2>' + html + '</section>');
      }

      // 3. Domain RELAX table (when present)
      if (payload.domain_relax && typeof payload.domain_relax === 'object') {
        const dr = payload.domain_relax;
        let hdr = '';
        const meta = [];
        if (dr.omega_mode !== undefined) meta.push('omega_mode=' + fmtVal(dr.omega_mode));
        if (dr.heterogeneity_lrt !== undefined) meta.push('het LRT=' + fmtVal(dr.heterogeneity_lrt));
        if (dr.heterogeneity_p_value !== undefined) meta.push('het p=' + fmtVal(dr.heterogeneity_p_value));
        if (dr.domains_decoupled !== undefined) meta.push('decoupled=' + fmtVal(dr.domains_decoupled));
        if (meta.length > 0) hdr = '<p class="muted" style="margin-bottom:8px;">' + esc(meta.join(' • ')) + '</p>';
        const doms = Array.isArray(dr.domains) ? dr.domains : [];
        if (doms.length > 0) {
          const cols = Object.keys(doms[0]);
          const thead = cols.map((c) => '<th>' + esc(c) + '</th>').join('');
          const tbody = doms.map((d) => '<tr>' + cols.map((c) => {
            const val = d[c];
            return '<td' + (typeof val === 'number' ? ' class="num"' : '') + '>' + esc(fmtVal(val)) + '</td>';
          }).join('') + '</tr>').join('');
          sections.push('<section class="card"><h2>Domain RELAX</h2>' + hdr +
            '<div class="table-wrap"><table><thead><tr>' + thead + '</tr></thead><tbody>' + tbody + '</tbody></table></div></section>');
        }
      }

      // 4. Model fits
      const fitsObj = payload.model_fits || payload.fits || null;
      if (fitsObj && typeof fitsObj === 'object' && Object.keys(fitsObj).length > 0) {
        const colSet = new Set();
        Object.values(fitsObj).forEach((fv) => {
          if (fv && typeof fv === 'object' && !Array.isArray(fv)) {
            Object.keys(fv).forEach((ck) => colSet.add(ck));
          }
        });
        const preferred = ['log_likelihood', 'Log Likelihood', 'parameters_count', 'estimated parameters', 'aic', 'aicc', 'AIC-c', 'omega', 'k'];
        const cols = Array.from(colSet).sort((a, b) => {
          const ia = preferred.indexOf(a), ib = preferred.indexOf(b);
          if (ia !== -1 || ib !== -1) return (ia === -1 ? 999 : ia) - (ib === -1 ? 999 : ib);
          return a.localeCompare(b);
        }).slice(0, 12);
        const thead = '<th>Model</th>' + cols.map((c) => '<th>' + esc(c) + '</th>').join('');
        const tbody = Object.entries(fitsObj).map(([mname, fv]) => {
          if (!fv || typeof fv !== 'object' || Array.isArray(fv)) {
            return '<tr><td><b>' + esc(mname) + '</b></td><td colspan="' + Math.max(1, cols.length) + '">' + esc(fmtVal(fv)) + '</td></tr>';
          }
          return '<tr><td><b>' + esc(mname) + '</b></td>' + cols.map((c) => {
            const val = fv[c];
            return '<td' + (typeof val === 'number' ? ' class="num"' : '') + '>' + esc(fmtVal(val)) + '</td>';
          }).join('') + '</tr>';
        }).join('');
        sections.push('<section class="card"><h2>Model Fits</h2><div class="table-wrap"><table><thead><tr>' +
          thead + '</tr></thead><tbody>' + tbody + '</tbody></table></div></section>');
      }

      // 5. Interactive sortable/filterable main table (site_results, legacy MLE, or phylogeny nodes/branches)
      let tableTitle = '';
      let tableCols = [];
      let tableRows = [];

      if (payload.site_results && payload.site_results.data && typeof payload.site_results.data === 'object') {
        tableTitle = 'Site Results';
        const data = payload.site_results.data;
        const keys = Array.isArray(payload.site_results.columns)
          ? payload.site_results.columns.map((c) => (c && typeof c === 'object' ? (c.name || c.id) : c)).filter((k) => k && Array.isArray(data[k]))
          : Object.keys(data).filter((k) => Array.isArray(data[k]));
        tableCols = keys.length > 0 ? keys : Object.keys(data).filter((k) => Array.isArray(data[k]));
        const nRows = tableCols.length > 0 ? data[tableCols[0]].length : 0;
        for (let r = 0; r < nRows; ++r) {
          const obj = {};
          tableCols.forEach((k) => { obj[k] = data[k][r]; });
          tableRows.push(obj);
        }
      } else if (payload.MLE && payload.MLE.content && payload.MLE.content['0'] && Array.isArray(payload.MLE.content['0'])) {
        tableTitle = 'Site Results (Legacy MLE)';
        const hdrs = Array.isArray(payload.MLE.headers) ? payload.MLE.headers : [];
        tableCols = ['site'].concat(hdrs.map((h, i) => (Array.isArray(h) ? String(h[0]) : String(h || ('col_' + i)))));
        payload.MLE.content['0'].forEach((arr, r) => {
          const obj = { site: r + 1 };
          for (let i = 1; i < tableCols.length; ++i) obj[tableCols[i]] = Array.isArray(arr) ? arr[i - 1] : null;
          tableRows.push(obj);
        });
      } else if (payload.phylogeny && Array.isArray(payload.phylogeny.nodes) && payload.phylogeny.nodes.length > 0) {
        tableTitle = 'Phylogeny Nodes & Branch Attributes';
        const nodes = payload.phylogeny.nodes;
        const cset = new Set();
        nodes.forEach((nd) => { if (nd && typeof nd === 'object') Object.keys(nd).forEach((k) => cset.add(k)); });
        tableCols = Array.from(cset);
        tableRows = nodes;
      } else if (payload['branch attributes'] && payload['branch attributes']['0']) {
        tableTitle = 'Branch Attributes';
        const ba = payload['branch attributes']['0'];
        const cset = new Set(['branch']);
        Object.entries(ba).forEach(([br, attrs]) => {
          if (attrs && typeof attrs === 'object') Object.keys(attrs).forEach((k) => cset.add(k));
        });
        tableCols = Array.from(cset);
        Object.entries(ba).forEach(([br, attrs]) => {
          tableRows.push(Object.assign({ branch: br }, attrs || {}));
        });
      }

      if (tableCols.length > 0 && tableRows.length > 0) {
        sections.push(
          '<section class="card"><h2>' + esc(tableTitle) + ' <span class="muted" id="row-count"></span></h2>' +
          '<div class="controls"><input id="tbl-filter" type="text" placeholder="Filter rows..." /></div>' +
          '<div class="table-wrap"><table id="main-table"><thead><tr id="main-thead"></tr></thead><tbody id="main-tbody"></tbody></table></div></section>'
        );
      }

      document.getElementById('report-root').innerHTML = sections.join('');

      if (tableCols.length > 0 && tableRows.length > 0) {
        let sortCol = tableCols[0];
        let sortAsc = true;
        const thead = document.getElementById('main-thead');
        const tbody = document.getElementById('main-tbody');
        const filterInput = document.getElementById('tbl-filter');
        const countEl = document.getElementById('row-count');

        const draw = () => {
          const q = (filterInput.value || '').toLowerCase();
          let rows = tableRows;
          if (q) {
            rows = tableRows.filter((r) => tableCols.some((c) => String(r[c] ?? '').toLowerCase().includes(q)));
          }
          rows = rows.slice().sort((a, b) => {
            const va = a[sortCol], vb = b[sortCol];
            const aMiss = va === null || va === undefined || (typeof va === 'number' && Number.isNaN(va));
            const bMiss = vb === null || vb === undefined || (typeof vb === 'number' && Number.isNaN(vb));
            if (aMiss !== bMiss) return aMiss ? 1 : -1;
            if (aMiss) return 0;
            if (typeof va === 'number' && typeof vb === 'number') {
              if (va === vb) return 0;
              return sortAsc ? (va - vb) : (vb - va);
            }
            return sortAsc
              ? String(va).localeCompare(String(vb))
              : String(vb).localeCompare(String(va));
          });
          countEl.textContent = '(' + rows.length + ' / ' + tableRows.length + ' rows)';
          tbody.innerHTML = rows.map((r) =>
            '<tr>' + tableCols.map((c) => {
              const v = r[c];
              return '<td' + (typeof v === 'number' ? ' class="num"' : '') + '>' + esc(fmtVal(v)) + '</td>';
            }).join('') + '</tr>'
          ).join('');
        };

        thead.innerHTML = tableCols.map((c) => '<th data-col="' + esc(c) + '">' + esc(c) + '</th>').join('');
        thead.querySelectorAll('th').forEach((th) => {
          th.addEventListener('click', () => {
            const col = th.getAttribute('data-col');
            if (sortCol === col) sortAsc = !sortAsc;
            else { sortCol = col; sortAsc = true; }
            draw();
          });
        });
        filterInput.addEventListener('input', draw);
        draw();
      }
    })();
  </script>
</body>
</html>
)HTML";
    return html.str();
}

}  // namespace detail

// Render a complete standalone HTML report for the given result JSON text.
// Throws std::runtime_error for invalid JSON or analyses without an HTML viewer or summary renderer.
inline std::string render_html(const std::string& json_text, const std::string& source_name) {
    nlohmann::json j;
    try {
        j = nlohmann::json::parse(json_text);
    } catch (const std::exception& e) {
        throw std::runtime_error("Cannot create HTML report: input is not valid JSON (" + std::string(e.what()) + ")");
    }
    const std::string method = detect_analysis(j);
    const ReportViewer* viewer = find_viewer(method);
    if (!viewer) {
        if (const SummaryReportSpec* summary = find_summary_report(method)) {
            return detail::render_summary_report_html(json_text, method, summary->badge, source_name);
        }
        throw std::runtime_error("Cannot create HTML report: no HTML viewer for " +
                                 (method.empty() ? std::string("this result file") : "'" + method + "' results") +
                                 " yet (available for: " + all_supported_analyses_text() + ")");
    }

    const std::string& badge = viewer->badge;
    const std::string& tag = viewer->tag;
    std::string viewer_tags;
    std::vector<std::string> seen_tags;
    for (const auto& v : report_viewers()) {
        if (std::find(seen_tags.begin(), seen_tags.end(), v.tag) != seen_tags.end()) continue;
        seen_tags.push_back(v.tag);
        viewer_tags += (viewer_tags.empty() ? "" : ", ") + v.tag;
    }
    const std::string name = detail::html_escape(detail::basename(source_name));

    std::ostringstream html;
    html << R"(<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8" />
  <meta name="viewport" content="width=device-width, initial-scale=1.0" />
  <title>HyPhy )" << badge << " &mdash; " << name << R"(</title>
  <style>
    * { box-sizing: border-box; margin: 0; padding: 0; }
    html, body {
      width: 100%; height: 100%; overflow: hidden;
      background-color: #F2F2EF; color: #1A1A18;
      font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Helvetica, Arial, sans-serif;
      -webkit-font-smoothing: antialiased;
    }
    #app-container { width: 100vw; height: 100vh; display: flex; flex-direction: column; }
    .app-nav {
      height: 42px; background-color: #FFFFFF; border-bottom: 1px solid #D1D1CB;
      display: flex; align-items: center; justify-content: space-between;
      padding: 0 20px; font-size: 11px; z-index: 100;
    }
    .app-brand {
      display: flex; align-items: center; gap: 10px; font-weight: 700; color: #1A1A18;
      letter-spacing: 1.2px; text-transform: uppercase;
    }
    .app-brand-badge {
      background-color: #1A1A18; color: #FFFFFF; padding: 2px 6px; border-radius: 2px;
      font-size: 10px; font-weight: 700; letter-spacing: 0.8px;
    }
    .app-brand-dot { color: #EB5E28; font-size: 12px; }
    .app-nav-title {
      color: #767672; font-family: "SF Mono", Monaco, monospace; font-size: 11px;
      background-color: #EDEDE9; border: 1px solid #D1D1CB; border-radius: 2px; padding: 2px 8px;
    }
    .app-nav-meta { display: flex; align-items: center; gap: 8px; }
    .app-nav-format { font-weight: 700; letter-spacing: 0.5px; }
    #viewer-mount {
      flex: 1 1 0%; min-height: 0; display: flex; position: relative;
      overflow-y: auto; overflow-x: hidden;
    }
    )" << viewer_tags << R"( { width: 100%; height: 100%; display: block; }
    /* Viewer stylesheet */
)" << detail::css_for_style(viewer->css()) << R"(
  </style>
</head>
<body>
  <div id="app-container">
    <nav class="app-nav">
      <div class="app-brand">
        <span class="app-brand-badge">HYPHY 3</span>
        <span>)" << badge << R"(</span>
        <span class="app-brand-dot">&#9679;</span>
      </div>
      <div class="app-nav-meta">
        <div class="app-nav-title"><span>)" << name << R"(</span></div>
      </div>
    </nav>
    <div id="viewer-mount">
      <)" << tag << R"( id="hyphy-viewer" theme="light"></)" << tag << R"(>
    </div>
  </div>
  <script>
)" << detail::js_for_script(viewer->js()) << R"(
  </script>
  <script>
    const payload = )" << detail::json_for_script(json_text) << R"(;
    // The producer chip ('hyphy3 v3', 'HyPhy 2.5 legacy') sits beside the file name
    function showFormat(event) {
      const label = event.detail && event.detail.formatLabel;
      if (!label) return;
      const meta = document.querySelector('.app-nav-meta');
      const chip = meta.querySelector('.app-nav-format') || document.createElement('div');
      chip.className = 'app-nav-title app-nav-format';
      chip.textContent = label;
      meta.prepend(chip);
    }
    function startViewer() {
      const viewer = document.getElementById('hyphy-viewer');
      viewer.addEventListener('data-loaded', showFormat);
      customElements.whenDefined(')" << tag << R"(').then(function () { viewer.load(payload); });
    }
    if (document.readyState === 'loading') {
      document.addEventListener('DOMContentLoaded', startViewer);
    } else {
      startViewer();
    }
  </script>
</body>
</html>
)";
    return html.str();
}

// Read a result JSON file and write the standalone HTML report next to it (or wherever asked).
inline void write_html_report(const std::string& json_path, const std::string& html_path) {
    std::ifstream in(json_path, std::ios::binary);
    if (!in) throw std::runtime_error("Cannot create HTML report: unable to read " + json_path);
    std::stringstream buffer;
    buffer << in.rdbuf();
    const std::string html = render_html(buffer.str(), json_path);
    std::ofstream out(html_path, std::ios::binary | std::ios::trunc);
    if (!out) throw std::runtime_error("Cannot create HTML report: unable to write " + html_path);
    out << html;
    out.flush();
    if (!out) throw std::runtime_error("Cannot create HTML report: write failed for " + html_path);
}

}  // namespace hyphy::report
