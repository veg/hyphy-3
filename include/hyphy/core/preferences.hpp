#pragma once

#include "hyphy/core/types.hpp"
#include "hyphy/core/genetic_code.hpp"
#include "hyphy/core/nexus_utils.hpp"
#include "nlohmann/json.hpp"
#include <string>
#include <vector>
#include <map>
#include <unordered_map>
#include <unordered_set>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <iostream>
#include <algorithm>
#include <cctype>
#include <cmath>
#include <limits>

namespace hyphy::core {

namespace pref_detail {

inline Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor> parse_matrix_n_by_20(
    const nlohmann::json& j,
    const char* key,
    size_t n_sites,
    const char* context_label = "JSON",
    const char* fallback_key = nullptr,
    bool allow_missing_zero = false
) {
    constexpr size_t N_AA = 20;
    const nlohmann::json* arr_ptr = nullptr;
    if (j.contains(key) && j[key].is_array()) {
        arr_ptr = &j[key];
    } else if (fallback_key != nullptr && j.contains(fallback_key) && j[fallback_key].is_array()) {
        arr_ptr = &j[fallback_key];
    }
    if (arr_ptr == nullptr) {
        if (allow_missing_zero && n_sites > 0) {
            return Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor>::Zero(
                static_cast<Eigen::Index>(n_sites), static_cast<Eigen::Index>(N_AA)
            );
        }
        throw std::runtime_error(std::string(context_label) + " missing '" + key + "' array");
    }
    const auto& lp = *arr_ptr;
    const size_t effective_sites = (n_sites > 0) ? n_sites : lp.size();
    if (effective_sites == 0 || lp.size() != effective_sites) {
        throw std::runtime_error(std::string(context_label) + " 'n_sites' (" +
                                 std::to_string(effective_sites) + ") does not match '" + key +
                                 "' row count (" + std::to_string(lp.size()) + ")");
    }
    Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor> H(
        static_cast<Eigen::Index>(effective_sites), static_cast<Eigen::Index>(N_AA)
    );
    for (size_t r = 0; r < effective_sites; ++r) {
        const auto& row_json = lp[r];
        if (row_json.is_null()) {
            H.row(static_cast<Eigen::Index>(r)).setZero();
            continue;
        }
        if (!row_json.is_array() || row_json.size() != N_AA) {
            throw std::runtime_error(std::string(context_label) + " '" + key + "' row " +
                                     std::to_string(r) + " must be a 20-element array (or null)");
        }
        for (size_t a = 0; a < N_AA; ++a) {
            if (row_json[a].is_null() || !row_json[a].is_number()) {
                throw std::runtime_error(std::string(context_label) + " '" + key + "' row " +
                                         std::to_string(r) + " col " + std::to_string(a) +
                                         " must be finite number");
            }
            Scalar v = static_cast<Scalar>(row_json[a].get<double>());
            if (!std::isfinite(v)) {
                throw std::runtime_error(std::string(context_label) + " '" + key +
                                         "' contains non-finite value at site " + std::to_string(r));
            }
            H(static_cast<Eigen::Index>(r), static_cast<Eigen::Index>(a)) = v;
        }
    }
    return H;
}

inline std::vector<Scalar> parse_scalar_vec(
    const nlohmann::json& j,
    const char* key,
    size_t n_sites,
    Scalar default_val
) {
    std::vector<Scalar> out(n_sites, default_val);
    if (!j.contains(key) || j[key].is_null()) {
        return out;
    }
    if (!j[key].is_array() || j[key].size() != n_sites) {
        throw std::runtime_error(std::string("hyphy3_landscape_v1 '") + key +
                                 "' must be a numeric array of length " + std::to_string(n_sites));
    }
    for (size_t i = 0; i < n_sites; ++i) {
        if (!j[key][i].is_number()) {
            throw std::runtime_error(std::string("hyphy3_landscape_v1 '") + key +
                                     "' entry " + std::to_string(i) + " is non-numeric");
        }
        Scalar v = static_cast<Scalar>(j[key][i].get<double>());
        if (!std::isfinite(v)) {
            throw std::runtime_error(std::string("hyphy3_landscape_v1 '") + key +
                                     "' contains non-finite value at site " + std::to_string(i));
        }
        out[i] = v;
    }
    return out;
}

inline int tcag_nuc_index(char c) {
    switch (c) {
        case 'T': case 't': case 'U': case 'u': return 0;
        case 'C': case 'c': return 1;
        case 'A': case 'a': return 2;
        case 'G': case 'g': return 3;
        default: return -1;
    }
}

}  // namespace pref_detail

struct SitePriorsMetadata {
    std::string schema = "hyphy3_site_priors_v1";
    std::string model_name;
    std::string reference_mode;
    std::string reference_sequence_aa;
    std::string alignment_sha256;
    bool windowed_inference = false;
    bool from_log_potentials = false;
};

/**
 * Preferences: Site-specific amino-acid preferences or pLM log-potentials.
 *
 * Supports both:
 *   1. Legacy DMS CSV (`from_csv`) with minpref flooring (default 0.002)
 *   2. Masked-marginal log-potential JSON (`from_site_priors_json`, schema `hyphy3_site_priors_v1`)
 *      or direct log-potential matrices (`from_log_potentials`) with zero minpref distortion.
 *
 * Storage:
 *   - prefs(r, a): normalized amino-acid distribution in [0, 1] (log-softmax of log_potentials for pLM priors)
 *   - log_potentials(r, a): zero-sum gauge centered potential h_{r,a} (sum_a h_{r,a} = 0)
 *   - r: 0-indexed site (0 to nsites-1)
 *   - a: 0-indexed amino acid (0 to 19, in order: A C D E F G H I K L M N P Q R S T V W Y)
 */
class Preferences {
public:
    static constexpr size_t N_AA = 20;  // Number of standard amino acids
    static constexpr Scalar MIN_PREF_DEFAULT = 0.002;
    static constexpr Scalar ALMOST_ZERO = 1e-8;

    // Amino acid letter to index (0-19)
    static const std::unordered_map<char, size_t> AA_TO_INDEX;
    static const std::vector<char> INDEX_TO_AA;

    size_t nsites = 0;
    // preferences[r][a] = preference of site r for amino acid a
    Eigen::Matrix<Scalar, Eigen::Dynamic, 20> prefs;
    // Zero-sum gauge centered log-potentials h[r][a] (row sum == 0)
    Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor> log_potentials;
    SitePriorsMetadata meta;

    /**
     * Load preferences from CSV file.
     *
     * Expected format:
     *   site,A,C,D,E,F,G,H,I,K,L,M,N,P,Q,R,S,T,V,W,Y
     *   1,0.05,0.05,...,0.05
     *   2,0.10,0.05,...,0.05
     *   ...
     *
     * @param filepath  Path to CSV file
     * @param minpref   Minimum preference value (default 0.002)
     * @return          Preferences object
     */
    static Preferences from_csv(const std::string& filepath, Scalar minpref = MIN_PREF_DEFAULT) {
        Preferences prefs;

        std::ifstream file(filepath);
        if (!file.is_open()) {
            throw std::runtime_error("Could not open preferences file: " + filepath);
        }
        std::ostringstream file_buf;
        file_buf << file.rdbuf();
        std::istringstream norm_stream(normalize_line_endings(file_buf.str()));

        std::string line;
        size_t line_num = 0;
        std::vector<std::vector<Scalar>> data;  // Temporary storage

        while (std::getline(norm_stream, line)) {
            line_num++;

            // Trim whitespace
            line.erase(0, line.find_first_not_of(" \t\r\n"));
            line.erase(line.find_last_not_of(" \t\r\n") + 1);

            if (line.empty()) continue;
            if (line[0] == '#') continue;  // Skip comments

            // Parse CSV line
            std::vector<Scalar> row;
            std::stringstream ss(line);
            std::string field;

            while (std::getline(ss, field, ',')) {
                // Trim field
                field.erase(0, field.find_first_not_of(" \t"));
                field.erase(field.find_last_not_of(" \t") + 1);

                // First field is site number (skip validation, just parse)
                if (row.empty()) {
                    try {
                        static_cast<void>(std::stoi(field));  // Just check it parses as integer
                    } catch (...) {
                        // Header line or malformed, skip
                        if (line_num == 1) {
                            // Likely header
                            continue;
                        } else {
                            throw std::runtime_error("Line " + std::to_string(line_num) +
                                                   ": first field is not a site number: " + field);
                        }
                    }
                    row.push_back(0.0);  // Placeholder, not used
                } else {
                    // Parse preference value
                    try {
                        Scalar val = std::stod(field);
                        if (val < 0.0 || val > 1.0) {
                            throw std::runtime_error("Line " + std::to_string(line_num) +
                                                   ": preference out of range [0, 1]: " + field);
                        }
                        row.push_back(val);
                    } catch (const std::exception& e) {
                        throw std::runtime_error("Line " + std::to_string(line_num) +
                                               ": could not parse preference: " + field +
                                               " (" + e.what() + ")");
                    }
                }
            }

            // Validate: should have 21 fields (site + 20 AAs)
            if (row.size() != N_AA + 1) {
                if (line_num == 1) {
                    // Likely header, skip
                    continue;
                }
                throw std::runtime_error("Line " + std::to_string(line_num) + ": expected " +
                                       std::to_string(N_AA + 1) + " fields, got " +
                                       std::to_string(row.size()));
            }

            // Remove site number column (index 0), keep only preferences
            row.erase(row.begin());
            data.push_back(row);
        }

        if (data.empty()) {
            throw std::runtime_error("No preference data found in file: " + filepath);
        }

        // Now process: apply minpref floor and normalize
        prefs.nsites = data.size();
        prefs.prefs = Eigen::Matrix<Scalar, Eigen::Dynamic, 20>(prefs.nsites, N_AA);
        prefs.log_potentials = Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor>(prefs.nsites, N_AA);
        prefs.meta = SitePriorsMetadata{};
        prefs.meta.schema = "dms_csv";
        prefs.meta.from_log_potentials = false;

        for (size_t r = 0; r < prefs.nsites; ++r) {
            // Apply minpref floor
            for (size_t a = 0; a < N_AA; ++a) {
                if (data[r][a] < minpref) {
                    data[r][a] = minpref;
                }
            }

            // Normalize to sum to 1
            Scalar sum = 0.0;
            for (size_t a = 0; a < N_AA; ++a) {
                sum += data[r][a];
            }

            if (sum < ALMOST_ZERO) {
                throw std::runtime_error("Site " + std::to_string(r + 1) +
                                       ": sum of preferences is near zero after minpref floor");
            }

            Scalar mean_log = 0.0;
            for (size_t a = 0; a < N_AA; ++a) {
                prefs.prefs(r, a) = data[r][a] / sum;
                mean_log += std::log(std::max<Scalar>(prefs.prefs(r, a), 1e-300));
            }
            mean_log /= static_cast<Scalar>(N_AA);
            for (size_t a = 0; a < N_AA; ++a) {
                prefs.log_potentials(r, a) = std::log(std::max<Scalar>(prefs.prefs(r, a), 1e-300)) - mean_log;
            }

            // Validate: sum should be ~1
            Scalar normalized_sum = 0.0;
            for (size_t a = 0; a < N_AA; ++a) {
                normalized_sum += prefs.prefs(r, a);
            }
            if (std::fabs(normalized_sum - 1.0) > 1e-6) {
                throw std::runtime_error("Site " + std::to_string(r + 1) +
                                       ": normalized sum != 1.0 (got " +
                                       std::to_string(normalized_sum) + ")");
            }
        }

        return prefs;
    }

    /**
     * Construct directly from log-potentials H (n_sites x 20).
     * Applies zero-sum gauge centering per row and log-softmax normalization into `prefs`
     * with ZERO minpref distortion.
     */
    static Preferences from_log_potentials(
        const Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor>& H,
        SitePriorsMetadata metadata_in = SitePriorsMetadata{}
    ) {
        if (H.rows() <= 0) {
            throw std::invalid_argument("Preferences::from_log_potentials: matrix must have >= 1 site");
        }
        Preferences out;
        out.nsites = static_cast<size_t>(H.rows());
        out.log_potentials.resize(H.rows(), N_AA);
        out.prefs.resize(H.rows(), N_AA);
        out.meta = std::move(metadata_in);
        if (out.meta.schema.empty()) out.meta.schema = "hyphy3_site_priors_v1";
        out.meta.from_log_potentials = true;

        for (Eigen::Index r = 0; r < H.rows(); ++r) {
            Scalar row_mean = 0.0;
            for (Eigen::Index a = 0; a < static_cast<Eigen::Index>(N_AA); ++a) {
                Scalar v = H(r, a);
                if (!std::isfinite(v)) {
                    throw std::invalid_argument("Preferences::from_log_potentials: non-finite entry at site " +
                                                std::to_string(r + 1));
                }
                row_mean += v;
            }
            row_mean /= static_cast<Scalar>(N_AA);
            Scalar max_h = -std::numeric_limits<Scalar>::infinity();
            for (Eigen::Index a = 0; a < static_cast<Eigen::Index>(N_AA); ++a) {
                Scalar centered = H(r, a) - row_mean;
                out.log_potentials(r, a) = centered;
                if (centered > max_h) max_h = centered;
            }
            Scalar z_sum = 0.0;
            for (Eigen::Index a = 0; a < static_cast<Eigen::Index>(N_AA); ++a) {
                Scalar e = std::exp(std::max<Scalar>(out.log_potentials(r, a) - max_h, -300.0));
                out.prefs(r, a) = e;
                z_sum += e;
            }
            if (z_sum > 0.0) {
                out.prefs.row(r) /= z_sum;
            } else {
                out.prefs.row(r).setConstant(1.0 / static_cast<Scalar>(N_AA));
            }
        }
        return out;
    }

    /**
     * Construct uniform neutral priors (h_{r,a} = 0, p_{r,a} = 0.05) across n_sites.
     */
    static Preferences uniform(size_t n_sites) {
        if (n_sites == 0) {
            throw std::invalid_argument("Preferences::uniform: n_sites must be >= 1");
        }
        SitePriorsMetadata m;
        m.model_name = "uniform";
        m.reference_mode = "neutral";
        m.from_log_potentials = true;
        return from_log_potentials(
            Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor>::Zero(static_cast<Eigen::Index>(n_sites), N_AA),
            std::move(m)
        );
    }

    /**
     * Parse site_priors_v1 or hyphy3_landscape_v1 JSON payload from an in-memory string (WASM-safe).
     */
    static Preferences from_site_priors_json_str(
        const std::string& json_str,
        bool use_medoid_coupled_field = false
    ) {
        nlohmann::json j;
        try {
            j = nlohmann::json::parse(json_str);
        } catch (const std::exception& e) {
            throw std::runtime_error(std::string("Invalid site priors JSON: ") + e.what());
        }
        if (!j.is_object()) {
            throw std::runtime_error("Invalid site priors JSON: top-level value must be an object");
        }
        const std::string schema = j.value("schema", std::string{});
        const bool is_landscape = (schema == "hyphy3_landscape_v1");
        if (schema != "hyphy3_site_priors_v1" && !is_landscape) {
            throw std::runtime_error("Unsupported site priors JSON schema '" + schema +
                                     "'; expected 'hyphy3_site_priors_v1' or 'hyphy3_landscape_v1'");
        }
        std::string alphabet = j.value("alphabet", std::string{});
        if (alphabet.empty()) {
            alphabet = j.value("aa_alphabet", std::string{});
        }
        if (!alphabet.empty() && alphabet != "ACDEFGHIKLMNPQRSTVWY") {
            throw std::runtime_error("Unsupported site priors amino-acid alphabet '" + alphabet +
                                     "'; expected 'ACDEFGHIKLMNPQRSTVWY'");
        }

        const char* primary_key = "log_potentials";
        const char* fallback_key = nullptr;
        if (is_landscape) {
            if (use_medoid_coupled_field && j.contains("w_eff_medoid") && j["w_eff_medoid"].is_array()) {
                primary_key = "w_eff_medoid";
                fallback_key = "log_potentials";
            } else if (j.contains("w_r3") && j["w_r3"].is_array()) {
                primary_key = "w_r3";
                fallback_key = "log_potentials";
            }
        }
        size_t n_sites = 0;
        if (j.contains("n_sites") && j["n_sites"].is_number_unsigned()) {
            n_sites = j["n_sites"].get<size_t>();
        } else if (j.contains("num_sites") && j["num_sites"].is_number_unsigned()) {
            n_sites = j["num_sites"].get<size_t>();
        } else if (j.contains(primary_key) && j[primary_key].is_array()) {
            n_sites = j[primary_key].size();
        } else if (fallback_key != nullptr && j.contains(fallback_key) && j[fallback_key].is_array()) {
            n_sites = j[fallback_key].size();
        }

        Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor> H =
            pref_detail::parse_matrix_n_by_20(j, primary_key, n_sites, "Site priors JSON", fallback_key);

        SitePriorsMetadata m;
        m.schema = schema;
        m.model_name = j.contains("model")
            ? j.value("model", std::string{})
            : j.value("model_name", std::string{});
        m.reference_mode = j.value("reference_mode", std::string{});
        if (m.reference_mode.empty() && is_landscape) {
            m.reference_mode = use_medoid_coupled_field ? "hyphaeon_gen_w_eff_medoid" : "hyphaeon_gen_w_r3";
        }
        m.reference_sequence_aa = j.value("reference_sequence_aa", std::string{});
        m.alignment_sha256 = j.value("alignment_sha256", std::string{});
        m.windowed_inference = j.value("windowed_inference", false);
        m.from_log_potentials = true;
        return from_log_potentials(H, std::move(m));
    }

    /**
     * Load site_priors_v1 or hyphy3_landscape_v1 JSON file from disk.
     */
    static Preferences from_site_priors_json(
        const std::string& filepath,
        bool use_medoid_coupled_field = false
    ) {
        std::ifstream ifs(filepath);
        if (!ifs.is_open()) {
            throw std::runtime_error("Could not open site priors JSON file: " + filepath);
        }
        std::ostringstream ss;
        ss << ifs.rdbuf();
        return from_site_priors_json_str(ss.str(), use_medoid_coupled_field);
    }

    /**
     * Auto-detect CSV vs site_priors_v1 JSON when loading a preferences/priors file.
     */
    static Preferences load_auto(
        const std::string& filepath,
        Scalar minpref = MIN_PREF_DEFAULT,
        bool use_medoid_coupled_field = false
    ) {
        std::ifstream ifs(filepath);
        if (!ifs.is_open()) {
            throw std::runtime_error("Could not open preferences/site-priors file: " + filepath);
        }
        std::ostringstream ss;
        ss << ifs.rdbuf();
        const std::string content = ss.str();
        for (char c : content) {
            if (std::isspace(static_cast<unsigned char>(c))) continue;
            if (c == '{') {
                return from_site_priors_json_str(content, use_medoid_coupled_field);
            }
            break;
        }
        return from_csv(filepath, minpref);
    }

    /**
     * Slice rows via a 0-based original-column map (e.g., SQUINT orig_col_map).
     */
    Preferences slice_by_col_map(const std::vector<size_t>& col_map, size_t expected_full_cols = 0) const {
        if (col_map.empty()) {
            throw std::invalid_argument("Preferences::slice_by_col_map: col_map must be non-empty");
        }
        if (expected_full_cols > 0 && nsites < expected_full_cols) {
            throw std::invalid_argument("Preferences::slice_by_col_map: prior sites (" +
                                        std::to_string(nsites) + ") < expected component columns (" +
                                        std::to_string(expected_full_cols) + ")");
        }
        Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor> H(
            static_cast<Eigen::Index>(col_map.size()), N_AA
        );
        for (size_t i = 0; i < col_map.size(); ++i) {
            size_t src = col_map[i];
            if (src < nsites) {
                H.row(static_cast<Eigen::Index>(i)) = log_row(src);
            } else {
                H.row(static_cast<Eigen::Index>(i)).setZero();
            }
        }
        return from_log_potentials(H, meta);
    }

    /**
     * Get amino-acid index (0-19) or -1 if invalid.
     */
    static inline int8_t aa_to_index(char aa) {
        auto it = AA_TO_INDEX.find(aa);
        return (it == AA_TO_INDEX.end()) ? int8_t(-1) : static_cast<int8_t>(it->second);
    }

    /**
     * Get preference value for site r, amino acid a (by index).
     *
     * @param r  Site index (0-based)
     * @param a  Amino acid index (0-19)
     * @return   Preference value (in [0, 1])
     */
    Scalar at(size_t r, size_t a) const {
        if (r >= nsites || a >= N_AA) {
            throw std::out_of_range("Preferences::at: index out of range");
        }
        return prefs(r, a);
    }

    /**
     * Get preference value for site r, amino acid letter.
     *
     * @param r   Site index (0-based)
     * @param aa  Amino acid letter (A-Y)
     * @return    Preference value (in [0, 1])
     */
    Scalar at(size_t r, char aa) const {
        auto it = AA_TO_INDEX.find(aa);
        if (it == AA_TO_INDEX.end()) {
            throw std::invalid_argument(std::string("Unknown amino acid: ") + aa);
        }
        return at(r, it->second);
    }

    /**
     * Get row of preferences for site r.
     *
     * @param r  Site index (0-based)
     * @return   Vector of 20 preference values
     */
    Eigen::Matrix<Scalar, 1, 20> row(size_t r) const {
        if (r >= nsites) {
            throw std::out_of_range("Preferences::row: site index out of range");
        }
        return prefs.row(r);
    }

    /**
     * Get log-potential h_{r,a} (falls back cleanly to ln(prefs(r,a)) if constructed manually).
     */
    Scalar log_potential(size_t r, size_t a) const {
        if (r >= nsites || a >= N_AA) {
            throw std::out_of_range("Preferences::log_potential: index out of range");
        }
        if (static_cast<size_t>(log_potentials.rows()) == nsites) {
            return log_potentials(static_cast<Eigen::Index>(r), static_cast<Eigen::Index>(a));
        }
        return std::log(std::max<Scalar>(prefs(static_cast<Eigen::Index>(r), static_cast<Eigen::Index>(a)), 1e-300));
    }

    Scalar log_potential(size_t r, char aa) const {
        auto it = AA_TO_INDEX.find(aa);
        if (it == AA_TO_INDEX.end()) {
            throw std::invalid_argument(std::string("Unknown amino acid: ") + aa);
        }
        return log_potential(r, it->second);
    }

    Eigen::Matrix<Scalar, 1, 20> log_row(size_t r) const {
        if (r >= nsites) {
            throw std::out_of_range("Preferences::log_row: site index out of range");
        }
        if (static_cast<size_t>(log_potentials.rows()) == nsites) {
            return log_potentials.row(static_cast<Eigen::Index>(r));
        }
        Eigen::Matrix<Scalar, 1, 20> out;
        Scalar mean_l = 0.0;
        for (size_t a = 0; a < N_AA; ++a) {
            Scalar lv = std::log(std::max<Scalar>(prefs(static_cast<Eigen::Index>(r), static_cast<Eigen::Index>(a)), 1e-300));
            out(0, static_cast<Eigen::Index>(a)) = lv;
            mean_l += lv;
        }
        mean_l /= static_cast<Scalar>(N_AA);
        out.array() -= mean_l;
        return out;
    }

    const SitePriorsMetadata& metadata() const { return meta; }
    bool has_native_log_potentials() const { return meta.from_log_potentials; }

    /**
     * Get number of sites.
     */
    size_t num_sites() const { return nsites; }

    /**
     * Validate consistency with an alignment (number of sites must match).
     *
     * @param num_alignment_sites  Number of codon sites in alignment
     * @return true if valid, false otherwise
     */
    bool validate_against_alignment(size_t num_alignment_sites) const {
        if (nsites != num_alignment_sites) {
            std::cerr << "Preferences::validate_against_alignment: "
                      << "nsites (" << nsites << ") != "
                      << "num_alignment_sites (" << num_alignment_sites << ")"
                      << std::endl;
            return false;
        }
        return true;
    }
};

// Static member definitions (inline for header-only library)
inline const std::unordered_map<char, size_t> Preferences::AA_TO_INDEX = {
    {'A', 0},  {'C', 1},  {'D', 2},  {'E', 3},  {'F', 4},
    {'G', 5},  {'H', 6},  {'I', 7},  {'K', 8},  {'L', 9},
    {'M', 10}, {'N', 11}, {'P', 12}, {'Q', 13}, {'R', 14},
    {'S', 15}, {'T', 16}, {'V', 17}, {'W', 18}, {'Y', 19}
};

inline const std::vector<char> Preferences::INDEX_TO_AA = {
    'A', 'C', 'D', 'E', 'F',
    'G', 'H', 'I', 'K', 'L',
    'M', 'N', 'P', 'Q', 'R',
    'S', 'T', 'V', 'W', 'Y'
};

struct LandscapeCalib {
    Scalar kappa_0 = 4.212237146737382;
    Scalar delta_2h = 0.022014396051911134;
    Scalar delta_3h = 0.00382314038863995;
    Scalar c_0 = 1.001464119275021;
    Scalar omega_0 = 0.3782026935726739;
    Scalar beta_0 = 0.8409374999999983;
    Scalar c_tree = 1.0026094538495072;
    Scalar turnover_ratio_val = 0.9026189757935023;
};

struct LandscapeEdge {
    int i = 0;
    int j = 0;
    int codon_i_1based = 0;
    int codon_j_1based = 0;
    Scalar frobenius = 0.0;
    Scalar esm2_contact = 0.0;
    Scalar aeon_coevo_z = 0.0;
    Scalar phylo_coevo_z = 0.0;
    std::vector<Scalar> alpha_sym;
    Eigen::Matrix<Scalar, 20, 20> J_ij = Eigen::Matrix<Scalar, 20, 20>::Zero();
};

/**
 * Raw (uncentered) full-gene epistatic landscape prior loaded from `hyphy3_landscape_v1`.
 * Preserves R3 site-independent log-potentials, R4 unary fields (`rho_i * w_r3`),
 * K=4 medoid-coupled unary expectations (`w_eff_medoid`), low-rank residue factors `u_fac`,
 * and sparse undirected symmetric Potts couplings `J_ij` on `active_edges`.
 */
struct LandscapePriors {
    static constexpr size_t N_AA = 20;

    std::string schema = "hyphy3_landscape_v1";
    std::string compatible_site_priors_schema = "hyphy3_site_priors_v1";
    std::string model_name = "hyphaeon_gen_v4_sparsej";
    std::string aa_alphabet = "ACDEFGHIKLMNPQRSTVWY";
    std::string gene_id;
    std::string reference_taxon;
    std::string reference_sequence_aa;

    size_t num_sites = 0;
    size_t num_taxa = 0;
    size_t rank = 0;
    std::vector<size_t> orig_codon_pos_1based;
    std::vector<size_t> reference_imputed_positions_1based;

    LandscapeCalib calib;
    Scalar m_max = 15.0;
    Scalar c_tree_r3 = 1.0;
    Scalar c_tree_r4 = 1.0;
    Scalar c_tree_bridge_eval = 1.0;
    std::string c_tree_r4_role = "medoid_context_site_independent_proxy";
    bool depth_gate_pairs_active = false;

    std::vector<std::string> sense_codons_json;
    Eigen::Matrix<Scalar, 3, 4> pi_pos_tcag = Eigen::Matrix<Scalar, 3, 4>::Constant(0.25);
    std::vector<Scalar> pi_cf_tcag;

    Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor> log_potentials;
    Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor> w_esm;
    Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor> w_r3;
    Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor> w_r4_unary;
    Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor> w_eff_medoid;
    Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor> pi_site_20;

    std::vector<Scalar> rho_i;
    std::vector<Scalar> alpha_r3;
    std::vector<Scalar> omega_r3;
    std::vector<Scalar> gamma_prior_weight;
    std::vector<Scalar> eta_evidence_gate;

    std::vector<Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor>> u_fac;
    size_t num_active_undir_edges = 0;
    std::vector<LandscapeEdge> active_edges;

    static bool is_landscape_json_str(const std::string& json_str) {
        try {
            nlohmann::json j = nlohmann::json::parse(json_str);
            return j.is_object() && j.value("schema", std::string{}) == "hyphy3_landscape_v1";
        } catch (...) {
            return false;
        }
    }

    static bool is_landscape_json_file(const std::string& filepath) {
        std::ifstream ifs(filepath);
        if (!ifs.is_open()) return false;
        std::ostringstream ss;
        ss << ifs.rdbuf();
        return is_landscape_json_str(ss.str());
    }

    static LandscapePriors from_json(const nlohmann::json& j) {
        if (!j.is_object()) {
            throw std::runtime_error("hyphy3_landscape_v1: top-level JSON value must be an object");
        }
        const std::string sc = j.value("schema", std::string{});
        if (sc != "hyphy3_landscape_v1") {
            throw std::runtime_error("hyphy3_landscape_v1: unsupported schema '" + sc + "'");
        }
        LandscapePriors out;
        out.schema = sc;
        out.compatible_site_priors_schema = j.value("compatible_site_priors_schema", std::string{"hyphy3_site_priors_v1"});
        out.model_name = j.value("model_name", std::string{"hyphaeon_gen_v4_sparsej"});
        out.aa_alphabet = j.value("aa_alphabet", std::string{"ACDEFGHIKLMNPQRSTVWY"});
        if (out.aa_alphabet != "ACDEFGHIKLMNPQRSTVWY") {
            throw std::runtime_error("hyphy3_landscape_v1: invalid aa_alphabet '" + out.aa_alphabet + "'");
        }
        out.gene_id = j.value("gene_id", std::string{});
        out.reference_taxon = j.value("reference_taxon", std::string{});
        out.reference_sequence_aa = j.value("reference_sequence_aa", std::string{});

        if (j.contains("num_sites") && j["num_sites"].is_number_unsigned()) {
            out.num_sites = j["num_sites"].get<size_t>();
        } else if (j.contains("w_r3") && j["w_r3"].is_array()) {
            out.num_sites = j["w_r3"].size();
        } else if (j.contains("log_potentials") && j["log_potentials"].is_array()) {
            out.num_sites = j["log_potentials"].size();
        }
        if (out.num_sites == 0) {
            throw std::runtime_error("hyphy3_landscape_v1: num_sites must be > 0");
        }
        out.num_taxa = j.value("num_taxa", size_t(0));
        out.rank = j.value("rank", size_t(0));

        if (j.contains("orig_codon_pos_1based") && j["orig_codon_pos_1based"].is_array()) {
            for (const auto& v : j["orig_codon_pos_1based"]) {
                out.orig_codon_pos_1based.push_back(v.get<size_t>());
            }
        }
        if (out.orig_codon_pos_1based.empty()) {
            out.orig_codon_pos_1based.resize(out.num_sites);
            for (size_t i = 0; i < out.num_sites; ++i) out.orig_codon_pos_1based[i] = i + 1;
        }
        if (j.contains("reference_imputed_positions_1based") && j["reference_imputed_positions_1based"].is_array()) {
            for (const auto& v : j["reference_imputed_positions_1based"]) {
                out.reference_imputed_positions_1based.push_back(v.get<size_t>());
            }
        }

        if (j.contains("calib") && j["calib"].is_object()) {
            const auto& c = j["calib"];
            out.calib.kappa_0 = static_cast<Scalar>(c.value("kappa_0", static_cast<double>(out.calib.kappa_0)));
            out.calib.delta_2h = static_cast<Scalar>(c.value("delta_2h", static_cast<double>(out.calib.delta_2h)));
            out.calib.delta_3h = static_cast<Scalar>(c.value("delta_3h", static_cast<double>(out.calib.delta_3h)));
            out.calib.c_0 = static_cast<Scalar>(c.value("c_0", static_cast<double>(out.calib.c_0)));
            out.calib.omega_0 = static_cast<Scalar>(c.value("omega_0", static_cast<double>(out.calib.omega_0)));
            out.calib.beta_0 = static_cast<Scalar>(c.value("beta_0", static_cast<double>(out.calib.beta_0)));
            out.calib.c_tree = static_cast<Scalar>(c.value("c_tree", static_cast<double>(out.calib.c_tree)));
            out.calib.turnover_ratio_val = static_cast<Scalar>(c.value("turnover_ratio_val", static_cast<double>(out.calib.turnover_ratio_val)));
        }
        out.m_max = static_cast<Scalar>(j.value("m_max", 15.0));
        out.c_tree_r3 = static_cast<Scalar>(j.value("c_tree_r3", static_cast<double>(out.calib.c_tree)));
        out.c_tree_r4 = static_cast<Scalar>(j.value("c_tree_r4", static_cast<double>(out.c_tree_r3)));
        out.c_tree_bridge_eval = (j.contains("c_tree_bridge_eval") && j["c_tree_bridge_eval"].is_number())
            ? static_cast<Scalar>(j["c_tree_bridge_eval"].get<double>())
            : out.c_tree_r3;
        out.c_tree_r4_role = (j.contains("c_tree_r4_role") && j["c_tree_r4_role"].is_string())
            ? j["c_tree_r4_role"].get<std::string>()
            : std::string{"medoid_context_site_independent_proxy"};
        out.depth_gate_pairs_active = (j.contains("depth_gate_pairs_active") && j["depth_gate_pairs_active"].is_boolean())
            ? j["depth_gate_pairs_active"].get<bool>()
            : false;

        if (j.contains("sense_codons") && j["sense_codons"].is_array()) {
            for (const auto& cs : j["sense_codons"]) {
                out.sense_codons_json.push_back(cs.get<std::string>());
            }
        }
        if (j.contains("pi_pos_3x4_TCAG") && j["pi_pos_3x4_TCAG"].is_array() && j["pi_pos_3x4_TCAG"].size() == 3) {
            for (int p = 0; p < 3; ++p) {
                const auto& row = j["pi_pos_3x4_TCAG"][p];
                if (!row.is_array() || row.size() != 4) {
                    throw std::runtime_error("hyphy3_landscape_v1: invalid pi_pos_3x4_TCAG row");
                }
                for (int b = 0; b < 4; ++b) {
                    out.pi_pos_tcag(p, b) = static_cast<Scalar>(row[b].get<double>());
                }
            }
        }
        if (j.contains("pi_cf_61") && j["pi_cf_61"].is_array()) {
            out.pi_cf_tcag.reserve(j["pi_cf_61"].size());
            for (const auto& v : j["pi_cf_61"]) {
                out.pi_cf_tcag.push_back(static_cast<Scalar>(v.get<double>()));
            }
        }

        out.w_r3 = pref_detail::parse_matrix_n_by_20(j, "w_r3", out.num_sites, "hyphy3_landscape_v1", "log_potentials");
        out.log_potentials = pref_detail::parse_matrix_n_by_20(j, "log_potentials", out.num_sites, "hyphy3_landscape_v1", "w_r3");
        out.w_esm = pref_detail::parse_matrix_n_by_20(j, "w_esm", out.num_sites, "hyphy3_landscape_v1", "w_r3");
        out.rho_i = pref_detail::parse_scalar_vec(j, "rho_i", out.num_sites, 1.0);
        out.alpha_r3 = pref_detail::parse_scalar_vec(j, "alpha_r3", out.num_sites, 1.0);
        out.omega_r3 = pref_detail::parse_scalar_vec(j, "omega_r3", out.num_sites, 1.0);
        out.gamma_prior_weight = pref_detail::parse_scalar_vec(j, "gamma_prior_weight", out.num_sites, 0.0);
        out.eta_evidence_gate = pref_detail::parse_scalar_vec(j, "eta_evidence_gate", out.num_sites, 0.0);

        if (j.contains("w_r4_unary") && j["w_r4_unary"].is_array()) {
            out.w_r4_unary = pref_detail::parse_matrix_n_by_20(j, "w_r4_unary", out.num_sites, "hyphy3_landscape_v1");
        } else {
            out.w_r4_unary.resize(static_cast<Eigen::Index>(out.num_sites), N_AA);
            for (size_t i = 0; i < out.num_sites; ++i) {
                out.w_r4_unary.row(static_cast<Eigen::Index>(i)) =
                    out.rho_i[i] * out.w_r3.row(static_cast<Eigen::Index>(i));
            }
        }
        out.w_eff_medoid = pref_detail::parse_matrix_n_by_20(
            j, "w_eff_medoid", out.num_sites, "hyphy3_landscape_v1", "w_r4_unary"
        );
        if (j.contains("pi_site_20") && j["pi_site_20"].is_array()) {
            out.pi_site_20 = pref_detail::parse_matrix_n_by_20(j, "pi_site_20", out.num_sites, "hyphy3_landscape_v1");
        } else {
            out.pi_site_20 = Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor>::Constant(
                static_cast<Eigen::Index>(out.num_sites), N_AA, static_cast<Scalar>(1.0 / 20.0)
            );
        }

        if (j.contains("u_fac_LxRx20") && j["u_fac_LxRx20"].is_array()) {
            const auto& uarr = j["u_fac_LxRx20"];
            if (uarr.size() != out.num_sites) {
                throw std::runtime_error("hyphy3_landscape_v1: u_fac_LxRx20 length mismatch");
            }
            if (out.rank == 0 && !uarr.empty() && uarr[0].is_array()) {
                out.rank = uarr[0].size();
            }
            out.u_fac.resize(out.num_sites);
            for (size_t s = 0; s < out.num_sites; ++s) {
                const auto& ur = uarr[s];
                if (!ur.is_array() || ur.size() != out.rank) {
                    throw std::runtime_error("hyphy3_landscape_v1: u_fac_LxRx20 rank mismatch at site " + std::to_string(s));
                }
                out.u_fac[s].resize(static_cast<Eigen::Index>(out.rank), N_AA);
                for (size_t r = 0; r < out.rank; ++r) {
                    if (!ur[r].is_array() || ur[r].size() != N_AA) {
                        throw std::runtime_error("hyphy3_landscape_v1: u_fac_LxRx20 aa dim mismatch");
                    }
                    for (size_t a = 0; a < N_AA; ++a) {
                        Scalar v = static_cast<Scalar>(ur[r][a].get<double>());
                        if (!std::isfinite(v)) {
                            throw std::runtime_error("hyphy3_landscape_v1: non-finite u_fac entry");
                        }
                        out.u_fac[s](static_cast<Eigen::Index>(r), static_cast<Eigen::Index>(a)) = v;
                    }
                }
            }
        }

        if (j.contains("active_edges") && j["active_edges"].is_array()) {
            const auto& ea = j["active_edges"];
            out.active_edges.reserve(ea.size());
            for (const auto& ej : ea) {
                LandscapeEdge e;
                e.i = ej.at("i").get<int>();
                e.j = ej.at("j").get<int>();
                if (e.i < 0 || e.j < 0 || static_cast<size_t>(e.i) >= out.num_sites ||
                    static_cast<size_t>(e.j) >= out.num_sites || e.i >= e.j) {
                    throw std::runtime_error("hyphy3_landscape_v1: invalid edge indices (" +
                                             std::to_string(e.i) + ", " + std::to_string(e.j) + ")");
                }
                e.codon_i_1based = ej.value("codon_i_1based", static_cast<int>(out.orig_codon_pos_1based[static_cast<size_t>(e.i)]));
                e.codon_j_1based = ej.value("codon_j_1based", static_cast<int>(out.orig_codon_pos_1based[static_cast<size_t>(e.j)]));
                e.frobenius = static_cast<Scalar>(ej.value("frobenius", 0.0));
                e.esm2_contact = static_cast<Scalar>(ej.value("esm2_contact", 0.0));
                e.aeon_coevo_z = static_cast<Scalar>(ej.value("aeon_coevo_z", 0.0));
                e.phylo_coevo_z = static_cast<Scalar>(ej.value("phylo_coevo_z", 0.0));
                if (ej.contains("alpha_sym") && ej["alpha_sym"].is_array()) {
                    for (const auto& av : ej["alpha_sym"]) {
                        e.alpha_sym.push_back(static_cast<Scalar>(av.get<double>()));
                    }
                }
                if (e.alpha_sym.size() != out.rank && !(e.alpha_sym.empty() && out.rank == 0)) {
                    throw std::runtime_error("hyphy3_landscape_v1: edge alpha_sym rank mismatch");
                }
                e.J_ij.setZero();
                if (!out.u_fac.empty()) {
                    for (size_t r = 0; r < out.rank; ++r) {
                        e.J_ij.noalias() += e.alpha_sym[r] *
                            (out.u_fac[static_cast<size_t>(e.i)].row(static_cast<Eigen::Index>(r)).transpose() *
                             out.u_fac[static_cast<size_t>(e.j)].row(static_cast<Eigen::Index>(r)));
                    }
                }
                out.active_edges.push_back(std::move(e));
            }
        }
        out.num_active_undir_edges = j.value("num_active_undir_edges", out.active_edges.size());
        return out;
    }

    static LandscapePriors from_json_str(const std::string& json_str) {
        nlohmann::json j;
        try {
            j = nlohmann::json::parse(json_str);
        } catch (const std::exception& e) {
            throw std::runtime_error(std::string("Invalid hyphy3_landscape_v1 JSON: ") + e.what());
        }
        return from_json(j);
    }

    static LandscapePriors from_json_file(const std::string& filepath) {
        std::ifstream ifs(filepath);
        if (!ifs.is_open()) {
            throw std::runtime_error("Could not open landscape JSON file: " + filepath);
        }
        std::ostringstream ss;
        ss << ifs.rdbuf();
        return from_json_str(ss.str());
    }

    /**
     * Reorder `pi_cf_tcag` into the target GeneticCode sense-codon order (A=0,C=1,G=2,T=3).
     * Falls back to multiplying `pi_pos_tcag` for any codon absent from `sense_codons_json`.
     */
    std::vector<Scalar> pi_cf_for_genetic_code(const GeneticCode& gcode) const {
        const int S = gcode.num_sense_codons;
        std::vector<Scalar> out(static_cast<size_t>(S), 0.0);
        std::unordered_map<std::string, Scalar> codon_freq;
        const size_t n_src = std::min(sense_codons_json.size(), pi_cf_tcag.size());
        codon_freq.reserve(n_src);
        for (size_t k = 0; k < n_src; ++k) {
            codon_freq[sense_codons_json[k]] = pi_cf_tcag[k];
        }
        Scalar total = 0.0;
        for (int idx = 0; idx < S; ++idx) {
            const std::string& cod = gcode.sense_codons[static_cast<size_t>(idx)];
            auto it = codon_freq.find(cod);
            Scalar f = 0.0;
            if (it != codon_freq.end() && it->second > 0.0) {
                f = it->second;
            } else if (cod.size() == 3) {
                int b0 = pref_detail::tcag_nuc_index(cod[0]);
                int b1 = pref_detail::tcag_nuc_index(cod[1]);
                int b2 = pref_detail::tcag_nuc_index(cod[2]);
                if (b0 >= 0 && b1 >= 0 && b2 >= 0) {
                    f = pi_pos_tcag(0, b0) * pi_pos_tcag(1, b1) * pi_pos_tcag(2, b2);
                }
            }
            out[static_cast<size_t>(idx)] = f;
            total += f;
        }
        if (total > 0.0) {
            for (Scalar& f : out) f /= total;
        } else if (S > 0) {
            std::fill(out.begin(), out.end(), static_cast<Scalar>(1.0) / static_cast<Scalar>(S));
        }
        return out;
    }

    /**
     * Convert raw uncentered landscape potentials into row-centered Preferences for ExpCM/ESM methods.
     * `field`: "w_r3" (default, site-independent R3), "w_eff_medoid" (or "medoid"), "w_r4_unary", or "w_esm".
     */
    Preferences to_preferences(const std::string& field = "w_r3") const {
        if (num_sites == 0) {
            throw std::invalid_argument("LandscapePriors::to_preferences: empty landscape");
        }
        const Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor>* mat = &w_r3;
        std::string field_tag = "w_r3";
        if (field == "w_eff_medoid" || field == "medoid") {
            mat = &w_eff_medoid;
            field_tag = "w_eff_medoid";
        } else if (field == "w_r4_unary") {
            mat = &w_r4_unary;
            field_tag = "w_r4_unary";
        } else if (field == "w_esm") {
            mat = &w_esm;
            field_tag = "w_esm";
        } else if (field != "w_r3" && !field.empty()) {
            throw std::invalid_argument("LandscapePriors::to_preferences: unknown field '" + field +
                                        "'; expected 'w_r3', 'w_eff_medoid', 'w_r4_unary', or 'w_esm'");
        }
        SitePriorsMetadata meta;
        meta.schema = schema;
        meta.model_name = model_name;
        meta.reference_mode = "hyphaeon_gen_" + field_tag;
        meta.reference_sequence_aa = reference_sequence_aa;
        meta.from_log_potentials = true;
        return Preferences::from_log_potentials(*mat, std::move(meta));
    }

    Preferences to_preferences(bool use_medoid_coupled_field) const {
        return to_preferences(use_medoid_coupled_field ? std::string{"w_eff_medoid"} : std::string{"w_r3"});
    }

    /**
     * Slice full-component landscape priors via a 0-based original-column map (SQUINT D11).
     * Retains only active edges whose endpoints both remain in `col_map`, remapping indices cleanly.
     */
    LandscapePriors slice_by_col_map(const std::vector<size_t>& col_map, size_t expected_full_cols = 0) const {
        if (col_map.empty()) {
            throw std::invalid_argument("LandscapePriors::slice_by_col_map: col_map must be non-empty");
        }
        if (expected_full_cols > 0 && num_sites < expected_full_cols) {
            throw std::invalid_argument("LandscapePriors::slice_by_col_map: prior sites (" +
                                        std::to_string(num_sites) + ") < expected component columns (" +
                                        std::to_string(expected_full_cols) + ")");
        }
        const size_t m = col_map.size();
        LandscapePriors out;
        out.schema = schema;
        out.compatible_site_priors_schema = compatible_site_priors_schema;
        out.model_name = model_name;
        out.aa_alphabet = aa_alphabet;
        out.gene_id = gene_id;
        out.reference_taxon = reference_taxon;
        out.num_sites = m;
        out.num_taxa = num_taxa;
        out.rank = rank;
        out.calib = calib;
        out.m_max = m_max;
        out.c_tree_r3 = c_tree_r3;
        out.c_tree_r4 = c_tree_r4;
        out.c_tree_bridge_eval = c_tree_bridge_eval;
        out.c_tree_r4_role = c_tree_r4_role;
        out.depth_gate_pairs_active = depth_gate_pairs_active;
        out.sense_codons_json = sense_codons_json;
        out.pi_pos_tcag = pi_pos_tcag;
        out.pi_cf_tcag = pi_cf_tcag;

        const Eigen::Index em = static_cast<Eigen::Index>(m);
        out.log_potentials = Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor>::Zero(em, N_AA);
        out.w_esm = Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor>::Zero(em, N_AA);
        out.w_r3 = Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor>::Zero(em, N_AA);
        out.w_r4_unary = Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor>::Zero(em, N_AA);
        out.w_eff_medoid = Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor>::Zero(em, N_AA);
        out.pi_site_20 = Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor>::Constant(em, N_AA, 0.05);

        out.orig_codon_pos_1based.resize(m);
        out.rho_i.assign(m, 0.0);
        out.alpha_r3.assign(m, 1.0);
        out.omega_r3.assign(m, 1.0);
        out.gamma_prior_weight.assign(m, 0.0);
        out.eta_evidence_gate.assign(m, 0.0);
        if (!u_fac.empty()) {
            out.u_fac.assign(m, Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor>::Zero(
                static_cast<Eigen::Index>(rank), N_AA));
        }
        if (!reference_sequence_aa.empty()) {
            out.reference_sequence_aa.resize(m, '-');
        }

        const std::unordered_set<size_t> imputed_src(
            reference_imputed_positions_1based.begin(),
            reference_imputed_positions_1based.end()
        );
        std::unordered_set<size_t> seen_imputed_out;

        std::vector<std::vector<int>> old_to_new(num_sites);
        for (size_t k = 0; k < m; ++k) {
            const size_t src = col_map[k];
            const Eigen::Index ek = static_cast<Eigen::Index>(k);
            if (src < num_sites) {
                const Eigen::Index es = static_cast<Eigen::Index>(src);
                old_to_new[src].push_back(static_cast<int>(k));
                out.orig_codon_pos_1based[k] = (src < orig_codon_pos_1based.size())
                    ? orig_codon_pos_1based[src] : (src + 1);
                if (!imputed_src.empty() && imputed_src.count(out.orig_codon_pos_1based[k]) > 0) {
                    if (seen_imputed_out.insert(out.orig_codon_pos_1based[k]).second) {
                        out.reference_imputed_positions_1based.push_back(out.orig_codon_pos_1based[k]);
                    }
                }
                if (es < log_potentials.rows()) out.log_potentials.row(ek) = log_potentials.row(es);
                if (es < w_esm.rows()) out.w_esm.row(ek) = w_esm.row(es);
                if (es < w_r3.rows()) out.w_r3.row(ek) = w_r3.row(es);
                if (es < w_r4_unary.rows()) out.w_r4_unary.row(ek) = w_r4_unary.row(es);
                if (es < w_eff_medoid.rows()) out.w_eff_medoid.row(ek) = w_eff_medoid.row(es);
                if (es < pi_site_20.rows()) out.pi_site_20.row(ek) = pi_site_20.row(es);
                if (src < rho_i.size()) out.rho_i[k] = rho_i[src];
                if (src < alpha_r3.size()) out.alpha_r3[k] = alpha_r3[src];
                if (src < omega_r3.size()) out.omega_r3[k] = omega_r3[src];
                if (src < gamma_prior_weight.size()) out.gamma_prior_weight[k] = gamma_prior_weight[src];
                if (src < eta_evidence_gate.size()) out.eta_evidence_gate[k] = eta_evidence_gate[src];
                if (src < u_fac.size()) out.u_fac[k] = u_fac[src];
                if (src < reference_sequence_aa.size() && k < out.reference_sequence_aa.size()) {
                    out.reference_sequence_aa[k] = reference_sequence_aa[src];
                }
            } else {
                out.orig_codon_pos_1based[k] = src + 1;
            }
        }

        for (const auto& e : active_edges) {
            if (e.i < 0 || e.j < 0 ||
                static_cast<size_t>(e.i) >= num_sites ||
                static_cast<size_t>(e.j) >= num_sites) {
                continue;
            }
            for (int ni : old_to_new[static_cast<size_t>(e.i)]) {
                for (int nj : old_to_new[static_cast<size_t>(e.j)]) {
                    if (ni == nj) continue;
                    LandscapeEdge ne = e;
                    if (ni < nj) {
                        ne.i = ni;
                        ne.j = nj;
                    } else {
                        ne.i = nj;
                        ne.j = ni;
                        std::swap(ne.codon_i_1based, ne.codon_j_1based);
                        ne.J_ij = e.J_ij.transpose();
                    }
                    out.active_edges.push_back(std::move(ne));
                }
            }
        }
        out.num_active_undir_edges = out.active_edges.size();
        return out;
    }

    /**
     * Evidence-gated pairwise shrinkage for ultra-shallow alignments (`off`, `auto`, `on`).
     * In `auto` mode, activates when median(eta_evidence_gate) < 0.25. Idempotent once active.
     */
    bool apply_depth_pair_gate(const std::string& mode = "auto") {
        std::string low = mode;
        std::transform(low.begin(), low.end(), low.begin(),
                       [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
        if (low != "off" && low != "auto" && low != "on") {
            throw std::invalid_argument(
                "LandscapePriors::apply_depth_pair_gate: invalid mode '" + mode +
                "'; expected 'off', 'auto', or 'on'"
            );
        }
        if (low == "off" || num_sites == 0 || depth_gate_pairs_active) {
            return depth_gate_pairs_active;
        }
        if (eta_evidence_gate.size() != num_sites) {
            if (low == "auto") return false;
            eta_evidence_gate.assign(num_sites, Scalar(0.0));
        }
        if (low == "auto") {
            std::vector<Scalar> sorted_eta = eta_evidence_gate;
            std::sort(sorted_eta.begin(), sorted_eta.end());
            const size_t n = sorted_eta.size();
            const Scalar med = (n % 2 == 1)
                ? sorted_eta[n / 2]
                : Scalar(0.5) * (sorted_eta[n / 2 - 1] + sorted_eta[n / 2]);
            if (!(med < Scalar(0.25))) {
                return false;
            }
        }

        std::vector<Scalar> eta_sum(num_sites, Scalar(0.0));
        std::vector<size_t> deg(num_sites, 0);
        for (auto& e : active_edges) {
            if (e.i < 0 || e.j < 0 ||
                static_cast<size_t>(e.i) >= num_sites ||
                static_cast<size_t>(e.j) >= num_sites) {
                continue;
            }
            const size_t ii = static_cast<size_t>(e.i);
            const size_t jj = static_cast<size_t>(e.j);
            const Scalar ei = std::clamp<Scalar>(eta_evidence_gate[ii], Scalar(0.0), Scalar(1.0));
            const Scalar ej = std::clamp<Scalar>(eta_evidence_gate[jj], Scalar(0.0), Scalar(1.0));
            const Scalar g_ij = ei * ej;
            e.J_ij *= g_ij;
            e.frobenius *= g_ij;
            for (Scalar& a : e.alpha_sym) a *= g_ij;
            eta_sum[ii] += g_ij;
            deg[ii] += 1;
            eta_sum[jj] += g_ij;
            deg[jj] += 1;
        }

        for (size_t s = 0; s < num_sites; ++s) {
            const Scalar eta_bar = (deg[s] > 0) ? (eta_sum[s] / static_cast<Scalar>(deg[s])) : Scalar(0.0);
            const Eigen::Index es = static_cast<Eigen::Index>(s);
            Eigen::Matrix<Scalar, 1, 20> med_delta = Eigen::Matrix<Scalar, 1, 20>::Zero();
            if (es < w_eff_medoid.rows() && es < w_r4_unary.rows()) {
                med_delta = w_eff_medoid.row(es) - w_r4_unary.row(es);
            }
            const Scalar rho_old = (s < rho_i.size()) ? rho_i[s] : Scalar(1.0);
            const Scalar rho_new = Scalar(1.0) - eta_bar * (Scalar(1.0) - rho_old);
            if (s < rho_i.size()) {
                rho_i[s] = rho_new;
            }
            if (es < w_r4_unary.rows() && es < w_r3.rows()) {
                w_r4_unary.row(es) = rho_new * w_r3.row(es);
            }
            if (es < w_eff_medoid.rows() && es < w_r4_unary.rows()) {
                w_eff_medoid.row(es) = w_r4_unary.row(es) + eta_bar * med_delta;
            }
        }
        depth_gate_pairs_active = true;
        return true;
    }

    /**
     * Slice full-component landscape priors to match an alignment, resolving SQUINT orig_col_map subsets.
     */
    template <typename AlnT>
    LandscapePriors slice_for_alignment(const AlnT& aln) const {
        if (aln.hierarchical_meta != nullptr) {
            const auto& hm = *aln.hierarchical_meta;
            if (hm.orig_col_map.size() == aln.num_codons &&
                hm.num_columns > 0 &&
                num_sites >= hm.num_columns &&
                num_sites != aln.num_codons) {
                return slice_by_col_map(hm.orig_col_map, hm.num_columns);
            }
        }
        if (num_sites == aln.num_codons) {
            return *this;
        }
        throw std::invalid_argument(
            "Landscape priors length (" + std::to_string(num_sites) +
            ") does not match alignment codon count (" + std::to_string(aln.num_codons) + ")"
        );
    }
};

}  // namespace hyphy::core
