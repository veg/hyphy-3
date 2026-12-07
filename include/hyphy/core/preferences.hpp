#pragma once

#include "hyphy/core/types.hpp"
#include "nlohmann/json.hpp"
#include <string>
#include <vector>
#include <map>
#include <unordered_map>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <iostream>
#include <algorithm>
#include <cctype>
#include <cmath>
#include <limits>

namespace hyphy::core {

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

        std::string line;
        size_t line_num = 0;
        std::vector<std::vector<Scalar>> data;  // Temporary storage

        while (std::getline(file, line)) {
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
     * Parse site_priors_v1 JSON payload from an in-memory string (WASM-safe).
     */
    static Preferences from_site_priors_json_str(const std::string& json_str) {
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
        if (schema != "hyphy3_site_priors_v1") {
            throw std::runtime_error("Unsupported site priors JSON schema '" + schema +
                                     "'; expected 'hyphy3_site_priors_v1'");
        }
        const std::string alphabet = j.value("alphabet", std::string{});
        if (!alphabet.empty() && alphabet != "ACDEFGHIKLMNPQRSTVWY") {
            throw std::runtime_error("Unsupported site priors amino-acid alphabet '" + alphabet +
                                     "'; expected 'ACDEFGHIKLMNPQRSTVWY'");
        }
        if (!j.contains("log_potentials") || !j["log_potentials"].is_array()) {
            throw std::runtime_error("Site priors JSON missing 'log_potentials' array");
        }
        const auto& lp = j["log_potentials"];
        const size_t n_sites = j.contains("n_sites") ? j["n_sites"].get<size_t>() : lp.size();
        if (n_sites == 0 || lp.size() != n_sites) {
            throw std::runtime_error("Site priors JSON 'n_sites' (" + std::to_string(n_sites) +
                                     ") does not match log_potentials row count (" +
                                     std::to_string(lp.size()) + ")");
        }

        Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor> H(static_cast<Eigen::Index>(n_sites), N_AA);
        for (size_t r = 0; r < n_sites; ++r) {
            const auto& row_json = lp[r];
            if (row_json.is_null()) {
                H.row(static_cast<Eigen::Index>(r)).setZero();
                continue;
            }
            if (!row_json.is_array() || row_json.size() != N_AA) {
                throw std::runtime_error("Site priors JSON row " + std::to_string(r) +
                                         " must be a 20-element array (or null)");
            }
            for (size_t a = 0; a < N_AA; ++a) {
                if (row_json[a].is_null() || !row_json[a].is_number()) {
                    throw std::runtime_error("Site priors JSON row " + std::to_string(r) +
                                             " col " + std::to_string(a) + " must be finite number");
                }
                Scalar v = static_cast<Scalar>(row_json[a].get<double>());
                if (!std::isfinite(v)) {
                    throw std::runtime_error("Site priors JSON contains non-finite potential at site " +
                                             std::to_string(r));
                }
                H(static_cast<Eigen::Index>(r), static_cast<Eigen::Index>(a)) = v;
            }
        }

        SitePriorsMetadata m;
        m.schema = schema;
        m.model_name = j.value("model", std::string{});
        m.reference_mode = j.value("reference_mode", std::string{});
        m.reference_sequence_aa = j.value("reference_sequence_aa", std::string{});
        m.alignment_sha256 = j.value("alignment_sha256", std::string{});
        m.windowed_inference = j.value("windowed_inference", false);
        m.from_log_potentials = true;
        return from_log_potentials(H, std::move(m));
    }

    /**
     * Load site_priors_v1 JSON file from disk.
     */
    static Preferences from_site_priors_json(const std::string& filepath) {
        std::ifstream ifs(filepath);
        if (!ifs.is_open()) {
            throw std::runtime_error("Could not open site priors JSON file: " + filepath);
        }
        std::ostringstream ss;
        ss << ifs.rdbuf();
        return from_site_priors_json_str(ss.str());
    }

    /**
     * Auto-detect CSV vs site_priors_v1 JSON when loading a preferences/priors file.
     */
    static Preferences load_auto(const std::string& filepath, Scalar minpref = MIN_PREF_DEFAULT) {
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
                return from_site_priors_json_str(content);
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

}  // namespace hyphy::core
