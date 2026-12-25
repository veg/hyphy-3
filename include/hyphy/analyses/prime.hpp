#pragma once

#include "hyphy/core/types.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/core/rate_matrix.hpp"
#include "hyphy/core/likelihood.hpp"
#include "hyphy/core/progress_bar.hpp"
#include "hyphy/core/provenance.hpp"
#include "hyphy/core/json_output.hpp"
#include "hyphy/core/stats.hpp"
#include "hyphy/opt/nelder_mead.hpp"
#include "hyphy/opt/optimizer.hpp"
#include "hyphy/analyses/fel.hpp"
#include "hyphy/analyses/site_visualizer.hpp"
#include "nlohmann/json.hpp"

#include <vector>
#include <string>
#include <cmath>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <algorithm>
#include <memory>
#include <regex>
#include <unordered_set>
#include <unordered_map>
#include <map>
#include <set>
#include <sstream>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace hyphy::analyses {

using namespace hyphy::core;
using namespace hyphy::opt;

// ============================================================================
// Amino Acid & Property Definitions
// ============================================================================

inline int aa_char_to_index(char c) {
    switch (std::toupper(static_cast<unsigned char>(c))) {
        case 'A': return 0;
        case 'C': return 1;
        case 'D': return 2;
        case 'E': return 3;
        case 'F': return 4;
        case 'G': return 5;
        case 'H': return 6;
        case 'I': return 7;
        case 'K': return 8;
        case 'L': return 9;
        case 'M': return 10;
        case 'N': return 11;
        case 'P': return 12;
        case 'Q': return 13;
        case 'R': return 14;
        case 'S': return 15;
        case 'T': return 16;
        case 'V': return 17;
        case 'W': return 18;
        case 'Y': return 19;
        default: return -1;
    }
}

inline char aa_index_to_char(int idx) {
    static const char aa_list[20] = {
        'A', 'C', 'D', 'E', 'F', 'G', 'H', 'I', 'K', 'L',
        'M', 'N', 'P', 'Q', 'R', 'S', 'T', 'V', 'W', 'Y'
    };
    if (idx >= 0 && idx < 20) return aa_list[idx];
    return '?';
}

struct AminoAcidProperty {
    std::string name;
    std::string description;
    std::array<Scalar, 20> raw_values;
    std::array<Scalar, 20> z_scores;
    Scalar mean = 0.0;
    Scalar std_dev = 1.0;

    void standardize() {
        Scalar sum = 0.0;
        Scalar sum_sq = 0.0;
        for (int i = 0; i < 20; ++i) {
            sum += raw_values[i];
            sum_sq += raw_values[i] * raw_values[i];
        }
        mean = sum / 20.0;
        Scalar var = (sum_sq / 20.0) - (mean * mean);
        std_dev = (var > 1e-12) ? std::sqrt(var) : 1.0;
        for (int i = 0; i < 20; ++i) {
            z_scores[i] = (raw_values[i] - mean) / std_dev;
        }
    }
};

class PropertyDatabase {
public:
    static std::vector<AminoAcidProperty> get_predefined_properties(const std::string& set_name) {
        std::string lower_name = set_name;
        std::transform(lower_name.begin(), lower_name.end(), lower_name.begin(), ::tolower);

        if (lower_name == "atchley") {
            return get_atchley_properties();
        } else if (lower_name == "lcap") {
            return get_lcap_properties();
        } else if (lower_name == "2prop") {
            return get_2prop_properties();
        } else if (lower_name == "3prop") {
            return get_3prop_properties();
        } else if (lower_name == "4prop") {
            return get_4prop_properties();
        } else {
            // Default: 5PROP
            return get_5prop_properties();
        }
    }

    static std::vector<AminoAcidProperty> get_lcap_properties() {
        // Conant & Stadler (2009) LCAP properties [Mol Biol Evol 26(5): 1155-1161]
        // Strictly ordered in canonical alphabetical IUPAC order:
        // A, C, D, E, F, G, H, I, K, L, M, N, P, Q, R, S, T, V, W, Y
        std::vector<AminoAcidProperty> props;
        props.push_back({
            "Chemical Composition",
            "LCAP Chemical Composition (Grantham c)",
            {-0.5868451756885411, 3.342731546150394, 1.384845017074097, 0.7270716263181436, -0.5868927454579467,
              0.4699025925311998, 0.2419262642781204, -0.5868457923690357, -0.1156419909884284, -0.5868460291700075,
             -0.586845591345447,  1.312947120977898, -0.02935869926260699, 0.6848994365857728,  0.3415170202317384,
              1.442413127765356,  0.4272890876194427, -0.5868454280017823, -0.4010042423293907, -0.3012025870591999},
            {}, 0.0, 1.0
        });
        props.push_back({
            "Polarity",
            "LCAP Polarity (Grantham p)",
            { 0.08234475255665361, -0.8846717344020271, 1.904064473242525,  1.643233506555707, -0.9956290326072353,
              0.4163765565466709,   0.9376066737521076, -0.9956292005349376, 1.271792102330754, -1.107220007612595,
             -0.8100842857525447,   1.383229010106464,  0.04436400722996305, 0.9747140546900138, 0.9747140551029528,
              0.4912036016809371,   0.2672975016276415, -0.7357356892564315, -0.9219033329616851, -0.624379765568966},
            {}, 0.0, 1.0
        });
        props.push_back({
            "Volume",
            "LCAP Molecular Volume (Grantham v)",
            {-1.093771866791469, -0.535022037570798, -0.5583026469068318, 0.1168546775994032, 1.257637282334762,
             -1.745647766340383,  0.4195123000264476, 0.7687283894814801, 0.9549794083529999, 0.7687291690973896,
              0.6290409911059951, -0.5117403202399798, -1.058850814502372, 0.1634169621566906, 1.071384899476407,
             -1.070491916990394, -0.3953354747308322, 0.1401332510120709, 2.142318464323941,  1.350763381619076},
            {}, 0.0, 1.0
        });
        props.push_back({
            "Iso-electric Point",
            "LCAP Isoelectric Point (pI)",
            {-0.01141750903277056, -0.5378282523391487, -1.839706056109631, -1.584990785596673, -0.3057542421356372,
             -0.02839872447370546,  0.8885757410301605, -9.737035422433548e-05, 2.105545575730344, -0.02273844767848476,
             -0.1585867248775605,  -0.3453753360155064,  0.1583919144982974, -0.2095283729063603, 2.682902758933077,
             -0.192548376206011,    0.07914812431496633, -0.03405832632980638, -0.07368049231084244, -0.2038687480243035},
            {}, 0.0, 1.0
        });
        props.push_back({
            "Hydropathy",
            "LCAP Hydropathy Index",
            { 0.9671789981061145,  1.201528247390539, -0.8071943355554064, -0.8071934015198535, 1.301968439295016,
              0.2306464200526206, -0.7067573940958518, 1.871099553721135,  -0.9411095669881511, 1.636753002222122,
              1.000656143286975,  -0.807193639057381, -0.171098473395166,  -0.8071939952622403, -1.14198047362342,
              0.09673165440139944, 0.1302104025093898, 1.770671640107803,   0.06325356334516005, -0.0706624429784429},
            {}, 0.0, 1.0
        });
        for (auto& p : props) p.standardize();
        return props;
    }

    static std::vector<AminoAcidProperty> get_5prop_properties() {
        std::vector<AminoAcidProperty> props;

        // 1. AlphaHelix_Propensity_ChouFasman
        // Alphabetical ordering matches HyPhy 2.5 table indexing
        props.push_back({
            "AlphaHelix_Propensity_ChouFasman",
            "Chou-Fasman Alpha Helix Propensity",
            // A, C, D, E, F, G, H, I, K, L, M, N, P, Q, R, S, T, V, W, Y
            {1.42, 0.70, 1.01, 1.51, 1.13, 0.57, 1.00, 1.08, 1.16, 1.21,
             1.45, 0.67, 0.57, 1.11, 0.98, 0.77, 0.83, 1.06, 1.08, 0.69},
            {}, 0.0, 1.0
        });

        // 2. BetaSheet_Propensity_ChouFasman
        props.push_back({
            "BetaSheet_Propensity_ChouFasman",
            "Chou-Fasman Beta Sheet Propensity",
            {0.83, 1.19, 0.54, 0.37, 1.38, 0.75, 0.87, 1.60, 0.74, 1.30,
             1.05, 0.89, 0.55, 1.10, 0.93, 0.75, 1.19, 1.70, 1.37, 1.47},
            {}, 0.0, 1.0
        });

        // 3. Hydrophobicity_KyteDoolittle
        props.push_back({
            "Hydrophobicity_KyteDoolittle",
            "Kyte-Doolittle Hydropathy Index",
            {1.8, 2.5, -3.5, -3.5, 2.8, -0.4, -3.2, 4.5, -3.9, 3.8,
             1.9, -3.5, -1.6, -3.5, -4.5, -0.8, -0.7, 4.2, -0.9, -1.3},
            {}, 0.0, 1.0
        });

        // 4. Isoelectric_Point_pI
        props.push_back({
            "Isoelectric_Point_pI",
            "Isoelectric Point (pI)",
            {6.00, 5.07, 2.77, 3.22, 5.48, 5.97, 7.59, 6.02, 9.74, 5.98,
             5.74, 5.41, 6.30, 5.65, 10.76, 5.68, 5.60, 5.96, 5.89, 5.66},
            {}, 0.0, 1.0
        });

        // 5. Volume_Angstrom3
        props.push_back({
            "Volume_Angstrom3",
            "Residue Molecular Volume (Angstrom^3)",
            {88.6, 108.5, 111.1, 138.4, 189.9, 60.1, 153.2, 166.7, 168.6, 166.7,
             162.9, 114.1, 112.7, 143.8, 173.4, 89.0, 116.1, 140.0, 227.8, 193.6},
            {}, 0.0, 1.0
        });

        for (auto& p : props) p.standardize();
        return props;
    }

    static std::vector<AminoAcidProperty> get_3prop_properties() {
        std::vector<AminoAcidProperty> props;
        props.push_back({
            "Hydrophobicity_KyteDoolittle",
            "Kyte-Doolittle Hydropathy Index",
            {1.8, 2.5, -3.5, -3.5, 2.8, -0.4, -3.2, 4.5, -3.9, 3.8,
             1.9, -3.5, -1.6, -3.5, -4.5, -0.8, -0.7, 4.2, -0.9, -1.3},
            {}, 0.0, 1.0
        });
        props.push_back({
            "Isoelectric_Point_pI",
            "Isoelectric Point (pI)",
            {6.00, 5.07, 2.77, 3.22, 5.48, 5.97, 7.59, 6.02, 9.74, 5.98,
             5.74, 5.41, 6.30, 5.65, 10.76, 5.68, 5.60, 5.96, 5.89, 5.66},
            {}, 0.0, 1.0
        });
        props.push_back({
            "Volume_Angstrom3",
            "Residue Molecular Volume (Angstrom^3)",
            {88.6, 108.5, 111.1, 138.4, 189.9, 60.1, 153.2, 166.7, 168.6, 166.7,
             162.9, 114.1, 112.7, 143.8, 173.4, 89.0, 116.1, 140.0, 227.8, 193.6},
            {}, 0.0, 1.0
        });
        for (auto& p : props) p.standardize();
        return props;
    }

    static std::vector<AminoAcidProperty> get_4prop_properties() {
        auto props = get_5prop_properties();
        // Keep AlphaHelix, Hydrophobicity, pI, Volume
        props.erase(props.begin() + 1); // remove BetaSheet
        return props;
    }

    static std::vector<AminoAcidProperty> get_2prop_properties() {
        std::vector<AminoAcidProperty> props;
        props.push_back({
            "Hydrophobicity_KyteDoolittle",
            "Kyte-Doolittle Hydropathy Index",
            {1.8, 2.5, -3.5, -3.5, 2.8, -0.4, -3.2, 4.5, -3.9, 3.8,
             1.9, -3.5, -1.6, -3.5, -4.5, -0.8, -0.7, 4.2, -0.9, -1.3},
            {}, 0.0, 1.0
        });
        props.push_back({
            "Volume_Angstrom3",
            "Residue Molecular Volume (Angstrom^3)",
            {88.6, 108.5, 111.1, 138.4, 189.9, 60.1, 153.2, 166.7, 168.6, 166.7,
             162.9, 114.1, 112.7, 143.8, 173.4, 89.0, 116.1, 140.0, 227.8, 193.6},
            {}, 0.0, 1.0
        });
        for (auto& p : props) p.standardize();
        return props;
    }

    static std::vector<AminoAcidProperty> get_atchley_properties() {
        std::vector<AminoAcidProperty> props;
        props.push_back({
            "Factor I bipolar",
            "Atchley Factor I: Bipolar (Hydrophobicity / Polarity)",
            {-0.591, -1.343, 1.050, 1.357, -1.006, -0.384, 0.336, -1.239, 1.831, -1.019,
             -0.663, 0.945, 0.189, 0.931, 1.538, -0.228, -0.032, -1.337, -0.595, 0.260},
            {}, 0.0, 1.0
        });
        props.push_back({
            "Factor II secondary structure",
            "Atchley Factor II: Secondary Structure (Helix / Beta-turn)",
            {-1.302, 0.465, 0.302, -1.453, -0.590, 1.652, -0.417, -0.547, -0.561, -0.987,
             -1.524, 0.828, 2.081, -0.179, -0.055, 1.399, 0.326, -0.279, 0.009, 0.830},
            {}, 0.0, 1.0
        });
        props.push_back({
            "Factor III volume",
            "Atchley Factor III: Molecular Size / Volume",
            {-0.733, -0.862, -3.656, 1.477, 1.891, 1.330, -1.673, 2.131, 0.533, -1.505,
              2.219, 1.299, -1.628, -3.005, 1.502, -4.760, 2.213, -0.544, 0.672, 3.097},
            {}, 0.0, 1.0
        });
        props.push_back({
            "Factor IV composition",
            "Atchley Factor IV: Amino Acid Composition",
            {1.570, -1.020, -0.259, 0.113, -0.397, 1.045, -1.474, 0.393, -0.277, 1.266,
             -1.005, -0.169, 0.421, -0.503, 0.440, 0.670, 0.908, 1.242, -2.128, -0.838},
            {}, 0.0, 1.0
        });
        props.push_back({
            "Factor V charge",
            "Atchley Factor V: Electrostatic Net Charge",
            {-0.146, -0.255, -3.242, -0.837, 0.412, 2.064, -0.078, 0.816, 1.648, -0.912,
              1.212, 0.933, -1.392, -1.853, 2.897, -2.647, 1.313, -1.262, -0.184, 1.512},
            {}, 0.0, 1.0
        });
        for (auto& p : props) p.standardize();
        return props;
    }

    static std::vector<AminoAcidProperty> from_json_file(const std::string& filepath) {
        std::ifstream f(filepath);
        if (!f.is_open()) {
            throw std::runtime_error("Cannot open amino acid properties JSON file: " + filepath);
        }
        nlohmann::json j;
        f >> j;

        std::vector<AminoAcidProperty> props;
        for (auto& [prop_name, prop_val] : j.items()) {
            AminoAcidProperty p;
            p.name = prop_name;
            p.description = prop_name;
            if (prop_val.is_object()) {
                for (int i = 0; i < 20; ++i) {
                    char aa = aa_index_to_char(i);
                    std::string key(1, aa);
                    if (prop_val.contains(key)) {
                        p.raw_values[i] = prop_val[key].get<Scalar>();
                    } else {
                        throw std::runtime_error("Property " + prop_name + " missing value for amino acid " + key);
                    }
                }
            } else if (prop_val.is_array() && prop_val.size() == 20) {
                for (int i = 0; i < 20; ++i) {
                    p.raw_values[i] = prop_val[i].get<Scalar>();
                }
            } else {
                throw std::runtime_error("Invalid property format for " + prop_name);
            }
            p.standardize();
            props.push_back(p);
        }
        std::sort(props.begin(), props.end(), [](const AminoAcidProperty& a, const AminoAcidProperty& b) {
            return a.name < b.name;
        });
        return props;
    }
};

// ============================================================================
// PRIMEMatrix: Numerically Stabilized Property-Informed Codon Substitution Matrix
// ============================================================================

// Precomputed 1-step codon topology and unordered AA-pair template for fast PRIMEMatrix updates
struct PRIMESparseTemplate {
    struct SynEdge {
        int16_t u = 0;
        int16_t v = 0;
        Scalar q_uv = 0.0;
        Scalar q_vu = 0.0;
        Scalar sym_uv = 0.0;
    };

    struct NonsynEdge {
        int16_t u = 0;
        int16_t v = 0;
        int16_t group_id = 0;
        Scalar q_uv = 0.0;
        Scalar q_vu = 0.0;
        Scalar sym_uv = 0.0;
    };

    int S = 0;
    size_t K = 0;
    size_t num_diff_groups = 0;
    bool symmetric_props = true;
    Scalar max_sym_scale = 1.0;

    Vector pi;
    Vector sqrt_pi;
    Vector inv_sqrt_pi;
    Matrix S_syn;
    Vector diag_syn;
    std::vector<SynEdge> syn_edges;
    std::vector<NonsynEdge> nonsyn_edges;
    std::vector<Scalar> group_diffs_flat; // [num_diff_groups * K]

    void build(
        const GTRParameters& gtr,
        const Eigen::Matrix<Scalar, 3, 4>& pos_nuc_freqs,
        const Vector& codon_freqs,
        const std::vector<Matrix>& codon_prop_diffs,
        const GeneticCode& code
    ) {
        S = code.num_sense_codons;
        K = codon_prop_diffs.size();
        pi = codon_freqs;
        sqrt_pi.resize(S);
        inv_sqrt_pi.resize(S);
        for (int i = 0; i < S; ++i) {
            sqrt_pi(i) = std::sqrt(std::max(pi(i), Scalar(1e-12)));
            inv_sqrt_pi(i) = 1.0 / sqrt_pi(i);
        }
        max_sym_scale = (S > 0) ? (sqrt_pi.maxCoeff() * inv_sqrt_pi.maxCoeff()) : Scalar(1.0);

        const Scalar r_nuc[4][4] = {
            {0.0, gtr.theta_AC, 1.0, gtr.theta_AT},
            {gtr.theta_AC, 0.0, gtr.theta_CG, gtr.theta_CT},
            {1.0, gtr.theta_CG, 0.0, gtr.theta_GT},
            {gtr.theta_AT, gtr.theta_CT, gtr.theta_GT, 0.0}
        };

        S_syn = Matrix::Zero(S, S);
        diag_syn = Vector::Zero(S);
        syn_edges.clear();
        nonsyn_edges.clear();
        group_diffs_flat.clear();
        num_diff_groups = 0;
        symmetric_props = true;

        int aa_pair_group[20][20];
        for (int a = 0; a < 20; ++a) {
            for (int b = 0; b < 20; ++b) aa_pair_group[a][b] = -1;
        }

        std::vector<int> cod_aa(static_cast<size_t>(S), -1);
        for (int u = 0; u < S; ++u) {
            cod_aa[static_cast<size_t>(u)] = aa_char_to_index(code.sense_codon_aa[static_cast<size_t>(u)]);
        }

        for (int u = 0; u < S; ++u) {
            for (int v = u + 1; v < S; ++v) {
                const auto& diff_uv = code.diff_matrix[u][v];
                if (diff_uv.num_diffs != 1) continue;
                const auto& diff_vu = code.diff_matrix[v][u];

                const Scalar q_uv = r_nuc[diff_uv.diff_from[0]][diff_uv.diff_to[0]] *
                                    pos_nuc_freqs(diff_uv.diff_pos[0], diff_uv.diff_to[0]);
                const Scalar q_vu = r_nuc[diff_vu.diff_from[0]][diff_vu.diff_to[0]] *
                                    pos_nuc_freqs(diff_vu.diff_pos[0], diff_vu.diff_to[0]);
                const Scalar sym_uv = 0.5 * (sqrt_pi(u) * q_uv * inv_sqrt_pi(v) +
                                             sqrt_pi(v) * q_vu * inv_sqrt_pi(u));

                if (diff_uv.synonymous) {
                    S_syn(u, v) = sym_uv;
                    S_syn(v, u) = sym_uv;
                    diag_syn(u) -= q_uv;
                    diag_syn(v) -= q_vu;
                    syn_edges.push_back({static_cast<int16_t>(u), static_cast<int16_t>(v), q_uv, q_vu, sym_uv});
                } else {
                    for (size_t k = 0; k < K; ++k) {
                        if (std::abs(codon_prop_diffs[k](u, v) - codon_prop_diffs[k](v, u)) > 1e-12) {
                            symmetric_props = false;
                        }
                    }

                    int au = cod_aa[static_cast<size_t>(u)];
                    int av = cod_aa[static_cast<size_t>(v)];
                    int lo_a = (au >= 0 && av >= 0) ? std::min(au, av) : -1;
                    int hi_a = (au >= 0 && av >= 0) ? std::max(au, av) : -1;

                    int gid = -1;
                    if (lo_a >= 0 && hi_a >= 0 && aa_pair_group[lo_a][hi_a] >= 0) {
                        int existing = aa_pair_group[lo_a][hi_a];
                        bool matches = true;
                        for (size_t k = 0; k < K; ++k) {
                            if (std::abs(group_diffs_flat[static_cast<size_t>(existing) * K + k] - codon_prop_diffs[k](u, v)) > 1e-12) {
                                matches = false;
                                break;
                            }
                        }
                        if (matches) gid = existing;
                    }
                    if (gid < 0) {
                        gid = static_cast<int>(num_diff_groups++);
                        for (size_t k = 0; k < K; ++k) {
                            group_diffs_flat.push_back(codon_prop_diffs[k](u, v));
                        }
                        if (lo_a >= 0 && hi_a >= 0 && aa_pair_group[lo_a][hi_a] < 0) {
                            aa_pair_group[lo_a][hi_a] = gid;
                        }
                    }

                    nonsyn_edges.push_back({
                        static_cast<int16_t>(u), static_cast<int16_t>(v),
                        static_cast<int16_t>(gid), q_uv, q_vu, sym_uv
                    });
                }
            }
        }
        S_syn.diagonal() = diag_syn;
    }
};

// PRIMEMatrix extends MG94Matrix with the property-informed rate model. It
// inherits the whole eigensystem layout (Q, pi, eigen*, U_pi, V_pi,
// scale_factor, transition_matrix) so it can be passed to likelihood routines
// as a const MG94Matrix& — a plain upcast, not a layout-dependent
// reinterpret_cast.
class PRIMEMatrix : public MG94Matrix {
public:
    bool update_from_template(
        Scalar alpha,
        Scalar beta,
        const std::vector<Scalar>& lambdas,
        const PRIMESparseTemplate& tpl,
        Scalar max_bound = 8.0
    ) {
        if (!tpl.symmetric_props || lambdas.size() != tpl.K) {
            return false;
        }
        const size_t K = tpl.K;
        pi = tpl.pi;
        sqrt_pi = tpl.sqrt_pi;
        inv_sqrt_pi = tpl.inv_sqrt_pi;
        max_sym_scale = tpl.max_sym_scale;

        thread_local std::vector<Scalar> tl_psi;
        tl_psi.resize(tpl.num_diff_groups);
        for (size_t g = 0; g < tpl.num_diff_groups; ++g) {
            Scalar eta = 0.0;
            const Scalar* dptr = tpl.group_diffs_flat.data() + g * K;
            for (size_t k = 0; k < K; ++k) {
                eta += lambdas[k] * dptr[k];
            }
            Scalar eta_eff = max_bound * std::tanh(eta / max_bound);
            tl_psi[g] = std::exp(-eta_eff);
        }

        thread_local Matrix tl_S_mat;
        thread_local Vector tl_diag;
        tl_S_mat = alpha * tpl.S_syn;
        tl_diag = alpha * tpl.diag_syn;

        for (const auto& e : tpl.nonsyn_edges) {
            const Scalar mod = beta * tl_psi[static_cast<size_t>(e.group_id)];
            const Scalar off = mod * e.sym_uv;
            tl_S_mat(e.u, e.v) = off;
            tl_S_mat(e.v, e.u) = off;
            tl_diag(e.u) -= mod * e.q_uv;
            tl_diag(e.v) -= mod * e.q_vu;
        }
        tl_S_mat.diagonal() = tl_diag;

        scale_factor = -pi.dot(tl_diag);

        thread_local Eigen::SelfAdjointEigenSolver<Matrix> tl_solver;
        tl_solver.compute(tl_S_mat);
        if (tl_solver.info() != Eigen::Success) {
            throw std::runtime_error("PRIMEMatrix eigendecomposition failed");
        }

        eigenvalues = tl_solver.eigenvalues().cwiseMin(0.0);
        eigenvectors = tl_solver.eigenvectors();
        inv_eigenvectors = eigenvectors.transpose();
        U_pi = inv_sqrt_pi.asDiagonal() * eigenvectors;
        V_pi = inv_eigenvectors * sqrt_pi.asDiagonal();
        return true;
    }

    // Updates Q and performs exact self-adjoint eigendecomposition
    void update(
        Scalar alpha,
        Scalar beta,
        const std::vector<Scalar>& lambdas,
        const std::vector<Matrix>& codon_prop_diffs, // [K] each (S, S)
        const GTRParameters& gtr,
        const Eigen::Matrix<Scalar, 3, 4>& pos_nuc_freqs,
        const Vector& codon_freqs,
        const GeneticCode& code = *GeneticCode::universal(),
        Scalar max_bound = 8.0
    ) {
        int S = code.num_sense_codons;
        size_t K = lambdas.size();
        pi = codon_freqs;
        sqrt_pi.resize(S);
        inv_sqrt_pi.resize(S);
        for (int i = 0; i < S; ++i) {
            sqrt_pi(i) = std::sqrt(std::max(pi(i), 1e-12));
            inv_sqrt_pi(i) = 1.0 / sqrt_pi(i);
        }
        max_sym_scale = (S > 0) ? (sqrt_pi.maxCoeff() * inv_sqrt_pi.maxCoeff()) : Scalar(1.0);

        Scalar r_nuc[4][4] = {
            {0.0, gtr.theta_AC, 1.0, gtr.theta_AT},
            {gtr.theta_AC, 0.0, gtr.theta_CG, gtr.theta_CT},
            {1.0, gtr.theta_CG, 0.0, gtr.theta_GT},
            {gtr.theta_AT, gtr.theta_CT, gtr.theta_GT, 0.0}
        };

        Q.resize(S, S);
        Q.setZero();

        for (int i = 0; i < S; ++i) {
            for (int j = 0; j < S; ++j) {
                if (i == j) continue;
                const auto& diff = code.diff_matrix[i][j];
                if (diff.num_diffs != 1) continue;

                Scalar nuc_rate = r_nuc[diff.diff_from[0]][diff.diff_to[0]];
                Scalar target_nuc_freq = pos_nuc_freqs(diff.diff_pos[0], diff.diff_to[0]);

                Scalar rate_modifier;
                if (diff.synonymous) {
                    rate_modifier = alpha;
                } else {
                    // Property-informed non-synonymous rate modifier:
                    // psi = exp(-M * tanh(sum_k lambda_k * Delta_k / M))
                    Scalar eta = 0.0;
                    for (size_t k = 0; k < K; ++k) {
                        eta += lambdas[k] * codon_prop_diffs[k](i, j);
                    }
                    Scalar eta_eff = max_bound * std::tanh(eta / max_bound);
                    Scalar psi = std::exp(-eta_eff);
                    rate_modifier = beta * psi;
                }

                Q(i, j) = rate_modifier * nuc_rate * target_nuc_freq;
            }
        }

        // Row diagonals
        for (int i = 0; i < S; ++i) {
            Q(i, i) = -Q.row(i).sum();
        }

        // Average substitution rate
        Scalar avg_rate = 0.0;
        for (int i = 0; i < S; ++i) {
            avg_rate -= pi(i) * Q(i, i);
        }
        scale_factor = avg_rate;

        // Symmetric transform S = diag(sqrt(pi)) * Q * diag(1/sqrt(pi))
        Matrix S_mat = sqrt_pi.asDiagonal() * Q * inv_sqrt_pi.asDiagonal();
        S_mat = 0.5 * (S_mat + S_mat.transpose());

        thread_local Eigen::SelfAdjointEigenSolver<Matrix> tl_solver;
        tl_solver.compute(S_mat);
        if (tl_solver.info() != Eigen::Success) {
            throw std::runtime_error("PRIMEMatrix eigendecomposition failed");
        }

        eigenvalues = tl_solver.eigenvalues().cwiseMin(0.0);
        eigenvectors = tl_solver.eigenvectors();
        inv_eigenvectors = eigenvectors.transpose();
        U_pi = inv_sqrt_pi.asDiagonal() * eigenvectors;
        V_pi = inv_eigenvectors * sqrt_pi.asDiagonal();
    }
};

// ============================================================================
// Data Structures for PRIME Results
// ============================================================================

struct PropertySiteInference {
    std::string property_name;
    Scalar lambda = 0.0;
    Scalar lrt = 0.0;
    Scalar p_value = 1.0;
    Scalar adjusted_p_value = 1.0;
    Scalar log_l_null = 0.0; // LogL when lambda_k = 0
    std::string classification = "Neutral"; // "Conserved", "Changing", "Neutral"
};

struct PRIMESiteResult {
    size_t site_index = 0;
    Scalar alpha = 0.0;
    Scalar beta = 0.0;
    Scalar beta_nuisance = 0.0; // on background branches
    Scalar fel_alpha = 0.0;
    Scalar fel_beta = 0.0;
    Scalar log_l_alt = 0.0;
    Scalar log_l_fel = 0.0;
    Scalar omnibus_lrt = 0.0;
    Scalar omnibus_p_value = 1.0;
    Scalar omnibus_q_value = 1.0;
    Scalar total_branch_length = 0.0;

    std::vector<PropertySiteInference> properties;

    // Ancestral & substitution diagnostics
    size_t nonsyn_subs = 0;
    size_t unique_aa = 0;
    Scalar redundancy_ratio = 0.0;
    SiteSubstitutions subs;

    bool is_significant(Scalar threshold = 0.10) const {
        return omnibus_q_value <= threshold;
    }
};

struct PRIMEGlobalResult {
    Scalar log_likelihood = 0.0;
    Scalar aicc = 0.0;
    Scalar alpha = 1.0;
    Scalar beta = 1.0;
    std::vector<Scalar> lambdas;
    std::vector<std::string> property_names;
    Scalar baseline_tree_length = 0.0;
    Scalar gtr_log_l = 0.0;
};

struct PRIMESettings {
    Scalar p_value_threshold = 0.10;
    Scalar stage2_p_value = 0.10;
    std::string property_set = "5PROP"; // "5PROP", "LCAP", "Atchley", "3PROP", "4PROP", "2PROP", or JSON file
    std::string custom_property_file = "";
    Scalar shrinkage_lambda = 0.5;      // L2 Ridge regularization parameter
    std::string shrinkage_prior = "zero"; // "zero" (null-centered) or "global" (G-PRIME-centered Empirical Bayes)
    Scalar max_bound = 8.0;             // Soft tanh bounding ceiling
    bool full_model = true;
    bool fit_global = true;             // Run G-PRIME before S-PRIME
    bool impute_states = false;
    bool compute_property_lrts = true;  // Set false (e.g. Forecast) when only omnibus/lambdas are needed
    bool reconstruct_ancestors = true;  // Set false (e.g. Forecast) when FEL ASR is unused
    bool weight_homology = false;       // Weight site LRTs by alignment homology posteriors
    std::string test_branches = "All";  // "All", "Internal", "Leaves", or specific tags
    std::string test_branch_regex = "";
    std::vector<std::string> test_branch_names = {};

    bool uses_global_prior() const {
        std::string p = shrinkage_prior;
        std::transform(p.begin(), p.end(), p.begin(), ::tolower);
        return (p == "global" || p == "g-prime" || p == "gprime");
    }
};

struct PRIMEResult {
    PRIMESettings settings;
    std::vector<AminoAcidProperty> properties;
    PRIMEGlobalResult global_fit;
    std::vector<PRIMESiteResult> site_results;

    size_t total_sites = 0;
    size_t invariant_sites = 0;
    size_t significant_sites = 0;
    std::map<std::string, size_t> conserved_counts;
    std::map<std::string, size_t> changing_counts;

    Scalar runtime_seconds = 0.0;

    nlohmann::json to_legacy_json(const Tree& tree, const Alignment& aln, const std::string& input_filepath = "") const;
    nlohmann::json to_modern_json(const Tree& tree, const Alignment& aln, const std::string& cli_cmd = "hyphy3 prime", const std::string& input_filepath = "") const;
};

// ============================================================================
// PRIMEAnalyzer: Main Analysis Engine
// ============================================================================

class PRIMEAnalyzer {
public:
    Tree tree;
    Alignment aln;
    MG94Parameters base_params;
    PRIMESettings settings;

    std::vector<AminoAcidProperty> properties;
    size_t K = 0; // Number of properties

    // Precomputed codon pairwise property difference matrices: [K] each (S, S)
    std::vector<Matrix> codon_prop_diffs;

    // Branch partitioning:
    std::vector<bool> is_test_branch;
    std::vector<std::string> test_branch_names;
    std::vector<std::string> bg_branch_names;
    size_t num_tested = 0;
    size_t num_background = 0;

    Scalar baseline_tree_length = 0.0;
    Scalar baseline_tested_tree_length = 0.0;
    Scalar baseline_bg_tree_length = 0.0;
    Scalar conversion_factor = 1.0;

    bool has_gtr_fit = false;
    GTRParameters gtr_rates;
    std::unordered_map<std::string, Scalar> gtr_branch_lengths;
    Scalar gtr_log_l = 0.0;
    Scalar gtr_aicc = 0.0;

    PRIMEGlobalResult global_fit;

    PRIMEAnalyzer(Tree t, Alignment a, MG94Parameters params = MG94Parameters{}, PRIMESettings s = PRIMESettings{})
        : tree(std::move(t)), aln(std::move(a)), base_params(params), settings(std::move(s)) {
        init_properties();
        prepare_branch_lengths();
        precompute_codon_differences();
    }

    static PRIMEAnalyzer create_and_fit(Tree tree, Alignment aln, const PRIMESettings& settings = PRIMESettings{}) {
        PRIMEAnalyzer analyzer(std::move(tree), std::move(aln), MG94Parameters{}, settings);
        analyzer.fit_nucleotide_and_codon_baselines();
        return analyzer;
    }

    void init_properties() {
        if (!settings.custom_property_file.empty()) {
            properties = PropertyDatabase::from_json_file(settings.custom_property_file);
        } else {
            properties = PropertyDatabase::get_predefined_properties(settings.property_set);
        }
        K = properties.size();
    }

    void prepare_branch_lengths() {
        auto sel = tree.select_branches(
            settings.test_branches,
            settings.test_branch_regex,
            settings.test_branch_names,
            /*auto_detect_test_tags_when_all=*/true,
            /*throw_on_empty=*/true
        );
        is_test_branch = std::move(sel.is_selected);
        test_branch_names = std::move(sel.selected_names);
        bg_branch_names = std::move(sel.unselected_names);
        num_tested = sel.num_selected;
        num_background = sel.num_unselected;

        baseline_tree_length = 0.0;
        baseline_tested_tree_length = 0.0;
        baseline_bg_tree_length = 0.0;
        for (size_t i = 0; i < tree.num_nodes(); ++i) {
            if (tree.nodes[i].id != tree.root_id) {
                Scalar bl = tree.nodes[i].branch_length;
                baseline_tree_length += bl;
                if (is_test_branch[i]) {
                    baseline_tested_tree_length += bl;
                } else {
                    baseline_bg_tree_length += bl;
                }
            }
        }
    }

    void precompute_codon_differences() {
        const auto& code = *(aln.code ? aln.code : GeneticCode::universal());
        int S = code.num_sense_codons;
        codon_prop_diffs.resize(K);

        for (size_t k = 0; k < K; ++k) {
            codon_prop_diffs[k].resize(S, S);
            codon_prop_diffs[k].setZero();
            for (int u = 0; u < S; ++u) {
                char aa_u = code.sense_codon_aa[u];
                int idx_u = aa_char_to_index(aa_u);
                for (int v = 0; v < S; ++v) {
                    char aa_v = code.sense_codon_aa[v];
                    int idx_v = aa_char_to_index(aa_v);
                    if (idx_u >= 0 && idx_v >= 0) {
                        Scalar diff = std::abs(properties[k].z_scores[idx_u] - properties[k].z_scores[idx_v]);
                        codon_prop_diffs[k](u, v) = diff;
                    }
                }
            }
        }
    }

    void fit_nucleotide_and_codon_baselines() {
        // Step 1: Fit GTR
        GTRFitter gtr_fitter(tree, aln);
        auto gtr_res = gtr_fitter.fit();
        has_gtr_fit = true;
        gtr_rates = gtr_res.params;
        gtr_log_l = gtr_res.log_likelihood;
        gtr_aicc = gtr_res.aicc;

        if (gtr_res.tree.num_nodes() == tree.num_nodes()) {
            for (size_t i = 0; i < tree.nodes.size(); ++i) {
                if (tree.nodes[i].id != tree.root_id) {
                    tree.nodes[i].branch_length = gtr_res.tree.nodes[i].branch_length;
                }
                if (!tree.nodes[i].name.empty()) {
                    gtr_branch_lengths[tree.nodes[i].name] = tree.nodes[i].branch_length;
                }
            }
            if (gtr_res.tree.bridges.size() == tree.bridges.size()) {
                tree.bridges = gtr_res.tree.bridges;
            }
        } else {
            for (const auto& node : gtr_res.tree.nodes) {
                if (node.id != gtr_res.tree.root_id && !node.name.empty()) {
                    gtr_branch_lengths[node.name] = node.branch_length;
                }
            }

            // Update tree branch lengths from GTR fit
            for (auto& node : tree.nodes) {
                if (node.id != tree.root_id && !node.name.empty()) {
                    auto it = gtr_branch_lengths.find(node.name);
                    if (it != gtr_branch_lengths.end()) {
                        node.branch_length = it->second;
                    }
                }
            }
        }
        prepare_branch_lengths();

        // Step 2: Global MG94 Baseline Fit
        MG94Parameters base_p;
        base_p.theta_AC = gtr_rates.theta_AC;
        base_p.theta_AT = gtr_rates.theta_AT;
        base_p.theta_CG = gtr_rates.theta_CG;
        base_p.theta_CT = gtr_rates.theta_CT;
        base_p.theta_GT = gtr_rates.theta_GT;

        MG94Fitter mg_fitter(tree, aln);
        auto mg_res = mg_fitter.fit_omega_and_scale(1.0, base_p);
        base_p.alpha = 1.0;
        base_p.beta = mg_res.x_opt(0);
        base_params = base_p;
        conversion_factor = (mg_res.x_opt.size() >= 2) ? mg_res.x_opt(1) : 1.0;
        tree = mg_res.tree;
        prepare_branch_lengths();
        global_fit.gtr_log_l = gtr_log_l;

        // Step 3: Global G-PRIME Fit (if enabled)
        if (settings.fit_global) {
            fit_global_g_prime();
        }
    }

    PRIMESparseTemplate build_sparse_template() const {
        const auto& code = *(aln.code ? aln.code : GeneticCode::universal());
        PRIMESparseTemplate tpl;
        tpl.build(gtr_rates, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, codon_prop_diffs, code);
        return tpl;
    }

    void fit_global_g_prime() {
        const auto& code = *(aln.code ? aln.code : GeneticCode::universal());
        int S = code.num_sense_codons;
        size_t num_nodes = tree.num_nodes();
        bool has_bg = (num_background > 0 && num_tested > 0);

        std::vector<size_t> leaf_to_taxon(num_nodes, static_cast<size_t>(-1));
        for (size_t i = 0; i < num_nodes; ++i) {
            if (tree.nodes[i].is_leaf) {
                auto it = aln.taxon_to_index.find(tree.nodes[i].name);
                if (it != aln.taxon_to_index.end()) {
                    leaf_to_taxon[i] = it->second;
                }
            }
        }

        PRIMESparseTemplate tpl = build_sparse_template();
        PRIMEMatrix pm;
        MG94Matrix pm_bg;
        Scalar cached_omega_bg = -1.0;
        std::vector<Scalar> lams(K, 0.0);
        std::vector<Matrix> P_branches(num_nodes, Matrix::Identity(S, S));
        std::vector<std::array<Matrix, 3>> P_bridges(tree.bridges.size());

        // Parameter vector: [omega_test, (omega_bg), lambda_0, ..., lambda_{K-1}]
        size_t lam_offset = has_bg ? 2 : 1;
        size_t dim = lam_offset + K;
        std::vector<Scalar> init_x(dim, 0.0);
        init_x[0] = std::clamp(base_params.beta, 0.05, 5.0);
        if (has_bg) init_x[1] = std::clamp(base_params.beta, 0.05, 5.0);

        std::vector<Scalar> lb(dim, -5.0);
        std::vector<Scalar> ub(dim, 5.0);
        lb[0] = 0.01; ub[0] = 20.0;
        if (has_bg) {
            lb[1] = 0.01; ub[1] = 20.0;
        }

        auto eval_alignment_lnl = [&](const std::vector<Scalar>& x) -> Scalar {
            Scalar omega = x[0];
            Scalar omega_bg = has_bg ? x[1] : omega;
            for (size_t k = 0; k < K; ++k) lams[k] = x[lam_offset + k];

            if (!pm.update_from_template(1.0, omega, lams, tpl, settings.max_bound)) {
                pm.update(1.0, omega, lams, codon_prop_diffs, gtr_rates, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, code, settings.max_bound);
            }

            if (has_bg && std::abs(omega_bg - cached_omega_bg) > 1e-12) {
                MG94Parameters p_bg;
                p_bg.alpha = 1.0;
                p_bg.beta = omega_bg;
                p_bg.theta_AC = gtr_rates.theta_AC;
                p_bg.theta_AT = gtr_rates.theta_AT;
                p_bg.theta_CG = gtr_rates.theta_CG;
                p_bg.theta_CT = gtr_rates.theta_CT;
                p_bg.theta_GT = gtr_rates.theta_GT;
                pm_bg.update(p_bg, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, code);
                cached_omega_bg = omega_bg;
            }

            for (size_t i = 0; i < num_nodes; ++i) {
                if (tree.nodes[i].id != tree.root_id) {
                    if (is_test_branch[i] || !has_bg) {
                        pm.transition_matrix_into(tree.nodes[i].branch_length, P_branches[i]);
                    } else {
                        pm_bg.transition_matrix_into(tree.nodes[i].branch_length, P_branches[i]);
                    }
                }
            }

            const std::vector<std::array<Matrix, 3>>* p_bridges_ptr = nullptr;
            if (!tree.bridges.empty()) {
                for (size_t k = 0; k < tree.bridges.size(); ++k) {
                    const auto& wb = tree.bridges[k];
                    int32_t bid = (wb.bridge_node_id >= 0 && wb.bridge_node_id != wb.hub_node_id) ? wb.bridge_node_id : wb.hub_node_id;
                    const bool br_is_test = (!has_bg || (bid >= 0 && static_cast<size_t>(bid) < is_test_branch.size() && is_test_branch[bid]));
                    const MG94Matrix& br_model = br_is_test ? static_cast<const MG94Matrix&>(pm) : pm_bg;
                    for (int r = 0; r < 3; ++r) {
                        if (wb.weights[r] > 0.0 || r == 0) {
                            br_model.transition_matrix_into(wb.branch_lengths[r], P_bridges[k][r]);
                        } else {
                            P_bridges[k][r] = Matrix::Identity(S, S);
                        }
                    }
                }
                p_bridges_ptr = &P_bridges;
            }

            return LikelihoodEngine::compute_tree_log_likelihood_from_P(
                tree, aln, P_branches, pm.pi, S, &leaf_to_taxon, p_bridges_ptr
            );
        };

        auto obj = [&](const std::vector<Scalar>& x) -> Scalar {
            return -eval_alignment_lnl(x);
        };

        // Evaluate exact nested MG94 point (lambda = 0) to guarantee G-PRIME log-L >= MG94 log-L
        const Scalar ll_null_init = eval_alignment_lnl(init_x);

        // Quick optimization using Nelder-Mead Dynamic
        auto pt = NelderMeadDynamic::minimize(obj, init_x, lb, ub, 1e-3, 60);
        if (!std::isfinite(pt.f) || -pt.f < ll_null_init) {
            pt.x = init_x;
            pt.f = -ll_null_init;
        }

        global_fit.beta = pt.x[0];
        global_fit.alpha = 1.0;
        global_fit.lambdas.assign(pt.x.begin() + static_cast<std::ptrdiff_t>(lam_offset), pt.x.end());
        global_fit.log_likelihood = -pt.f;
        size_t total_params = 5 + (num_nodes - 1) + dim;
        global_fit.aicc = hyphy::core::stats::compute_aicc(global_fit.log_likelihood, total_params, aln.num_codons * aln.num_taxa);
        global_fit.baseline_tree_length = baseline_tree_length;
        global_fit.property_names.clear();
        for (const auto& p : properties) {
            global_fit.property_names.push_back(p.name);
        }
    }

    using SiteProgressCallback = std::function<void(size_t site_idx, const PRIMESiteResult& res)>;
    using LiveSiteProgressCallback = std::function<void(size_t site_idx, size_t completed_sites, size_t total_sites, const PRIMESiteResult& res)>;

    // Runs Site-Level Property Inference (S-PRIME)
    PRIMEResult run(
        ProgressBar* /* progress */ = nullptr,
        bool show_progress = true,
        bool force_progress = false,
        SiteProgressCallback site_callback = nullptr,
        LiveSiteProgressCallback live_site_callback = nullptr
    ) {
        auto start_time = std::chrono::high_resolution_clock::now();
        size_t num_patterns = aln.patterns.size();
        size_t num_codons = aln.num_codons;
        size_t num_nodes = tree.num_nodes();
        const auto& code = *(aln.code ? aln.code : GeneticCode::universal());
        int S = code.num_sense_codons;

        std::vector<size_t> leaf_to_taxon(num_nodes, static_cast<size_t>(-1));
        for (size_t i = 0; i < num_nodes; ++i) {
            if (tree.nodes[i].is_leaf) {
                auto it = aln.taxon_to_index.find(tree.nodes[i].name);
                if (it != aln.taxon_to_index.end()) {
                    leaf_to_taxon[i] = it->second;
                }
            }
        }

        // First: Compute site-level FEL baseline for all patterns on the matching branch partition
        FELSettings fel_settings;
        fel_settings.p_value_threshold = settings.p_value_threshold;
        fel_settings.full_model = settings.full_model;
        fel_settings.srv = true;
        fel_settings.test_branches = settings.test_branches;
        fel_settings.test_branch_regex = settings.test_branch_regex;
        fel_settings.test_branch_names = settings.test_branch_names;

        FELAnalyzer fel_analyzer(tree, aln, base_params, fel_settings);
        fel_analyzer.gtr_rates = gtr_rates;
        const Scalar fel_to_prime_scale = fel_analyzer.conversion_factor;

        std::vector<SiteResult> fel_pattern_results(num_patterns);
        int fel_threads = LikelihoodEngine::optimal_omp_threads(num_patterns, 16);
        (void)fel_threads;
        #pragma omp parallel for schedule(dynamic, 1) num_threads(fel_threads)
        for (size_t p = 0; p < num_patterns; ++p) {
            fel_pattern_results[p] = fel_analyzer.analyze_pattern(p, leaf_to_taxon);
        }

        SiteVisualizer viz(num_codons, num_patterns, SiteVisualizerConfig{
            .method_name = "S-PRIME",
            .p_value_threshold = settings.p_value_threshold,
            .pos_label = "changing",
            .neg_label = "conserved",
            .sig_label = "omnibus sig",
            .quiet = !show_progress,
            .force_tty = force_progress,
            .enable_chart = true
        });

        const PRIMESparseTemplate tpl = build_sparse_template();
        std::vector<PRIMESiteResult> pattern_prime_results(num_patterns);
        std::atomic<size_t> completed_sites{0};
        std::mutex callback_mutex;

        int prime_threads = LikelihoodEngine::optimal_omp_threads(num_patterns, 16);
        (void)prime_threads;
        #pragma omp parallel num_threads(prime_threads)
        {
            PRIMEThreadWorkspace ws;
            ws.init(num_nodes, tree.bridges.size(), S, K);

            #pragma omp for schedule(dynamic, 1)
            for (size_t p = 0; p < num_patterns; ++p) {
                pattern_prime_results[p] = analyze_pattern(
                    p, leaf_to_taxon, fel_pattern_results[p], fel_to_prime_scale, tpl, ws
                );

                const auto& pat_res = pattern_prime_results[p];
                size_t w = aln.patterns[p].weight;
                size_t cur_done = completed_sites.fetch_add(w, std::memory_order_relaxed) + w;

                SiteSelectionType type = SiteSelectionType::Neutral;
                std::string detail;
                if (pat_res.omnibus_p_value <= settings.p_value_threshold) {
                    std::string cons_names, chg_names;
                    for (const auto& pr : pat_res.properties) {
                        if (pr.p_value <= settings.stage2_p_value) {
                            std::string short_name = pr.property_name.substr(0, std::min<size_t>(5, pr.property_name.size()));
                            if (pr.lambda > 0.0) {
                                cons_names += (cons_names.empty() ? "" : ",") + short_name;
                            } else if (pr.lambda < 0.0) {
                                chg_names += (chg_names.empty() ? "" : ",") + short_name;
                            }
                        }
                    }
                    if (!chg_names.empty() && cons_names.empty()) {
                        type = SiteSelectionType::Positive;
                        detail = "▲ Chg:" + chg_names + ", p=" + SiteVisualizer::format_pvalue(pat_res.omnibus_p_value);
                    } else if (!cons_names.empty() && chg_names.empty()) {
                        type = SiteSelectionType::Negative;
                        detail = "▼ Cons:" + cons_names + ", p=" + SiteVisualizer::format_pvalue(pat_res.omnibus_p_value);
                    } else {
                        type = SiteSelectionType::Significant;
                        detail = "★ p=" + SiteVisualizer::format_pvalue(pat_res.omnibus_p_value);
                        if (!cons_names.empty()) detail += " (Cons:" + cons_names + ")";
                        if (!chg_names.empty()) detail += " (Chg:" + chg_names + ")";
                    }
                }

                viz.record_pattern(p, aln.patterns[p].sites, type, pat_res.omnibus_p_value, pat_res.omnibus_lrt, detail);

                if (live_site_callback) {
                    std::lock_guard<std::mutex> lock(callback_mutex);
                    for (size_t site : aln.patterns[p].sites) {
                        PRIMESiteResult site_res = pat_res;
                        site_res.site_index = site;
                        live_site_callback(site, cur_done, num_codons, site_res);
                    }
                }
            }
        }

        viz.finish();

        // Precompute pattern-level unique AA count (bitmask) and optional FEL ASR once per pattern
        std::vector<size_t> pattern_unique_aa(num_patterns, 0);
        for (size_t p = 0; p < num_patterns; ++p) {
            uint32_t aa_mask = 0;
            for (int8_t st : aln.patterns[p].states) {
                if (st >= 0 && st < S) {
                    int idx = aa_char_to_index(code.sense_codon_aa[static_cast<size_t>(st)]);
                    if (idx >= 0 && idx < 20) {
                        aa_mask |= (uint32_t(1) << idx);
                    }
                }
            }
            pattern_unique_aa[p] = static_cast<size_t>(std::popcount(aa_mask));
        }

        std::vector<SiteSubstitutions> pattern_subs;
        if (settings.reconstruct_ancestors) {
            pattern_subs.resize(num_patterns);
            int asr_threads = LikelihoodEngine::optimal_omp_threads(num_patterns, 16);
            (void)asr_threads;
            #pragma omp parallel for schedule(dynamic, 4) num_threads(asr_threads)
            for (size_t p = 0; p < num_patterns; ++p) {
                pattern_subs[p] = fel_analyzer.reconstruct_ancestral_pattern(p, leaf_to_taxon);
            }
        }

        // Map pattern results to site results
        std::vector<PRIMESiteResult> site_results(num_codons);
        for (size_t site = 0; site < num_codons; ++site) {
            size_t p_idx = aln.site_to_pattern[site];
            site_results[site] = pattern_prime_results[p_idx];
            site_results[site].site_index = site;
            site_results[site].unique_aa = pattern_unique_aa[p_idx];

            if (settings.weight_homology && site < aln.site_homology_posteriors.size()) {
                const Scalar ws = LikelihoodEngine::effective_site_weight(aln, site, true);
                if (ws < 1.0) {
                    auto& sr = site_results[site];
                    sr.omnibus_lrt *= ws;
                    sr.omnibus_p_value = (sr.omnibus_lrt > 0.0)
                        ? hyphy::core::stats::chi2_p_value(sr.omnibus_lrt, static_cast<Scalar>(K))
                        : 1.0;
                    if (settings.compute_property_lrts) {
                        for (size_t k = 0; k < sr.properties.size(); ++k) {
                            sr.properties[k].lrt *= ws;
                            sr.properties[k].p_value = (sr.properties[k].lrt > 0.0)
                                ? std::erfc(std::sqrt(sr.properties[k].lrt / 2.0))
                                : 1.0;
                        }
                    }
                }
            }

            if (settings.reconstruct_ancestors) {
                site_results[site].subs = pattern_subs[p_idx];
                site_results[site].subs.site_index = site;
                site_results[site].nonsyn_subs = site_results[site].subs.nonsyn_test + site_results[site].subs.nonsyn_bg;
                if (site_results[site].unique_aa > 0) {
                    site_results[site].redundancy_ratio = static_cast<Scalar>(site_results[site].nonsyn_subs) /
                                                         static_cast<Scalar>(site_results[site].unique_aa);
                }
            }
        }

        // Hierarchical False Discovery Rate (HRFDR) Corrections
        // Stage 1: Benjamini-Hochberg FDR on Omnibus p-values
        std::vector<Scalar> omnibus_p_vals(num_codons);
        for (size_t site = 0; site < num_codons; ++site) {
            omnibus_p_vals[site] = site_results[site].omnibus_p_value;
        }
        std::vector<Scalar> omnibus_q_vals = hyphy::core::stats::benjamini_hochberg_fdr(omnibus_p_vals);
        for (size_t site = 0; site < num_codons; ++site) {
            site_results[site].omnibus_q_value = omnibus_q_vals[site];
        }

        // Stage 2: Holm-Bonferroni correction on individual property p-values
        size_t sig_site_count = 0;
        for (size_t site = 0; site < num_codons; ++site) {
            if (site_results[site].is_significant(settings.p_value_threshold)) {
                sig_site_count++;
            }
        }

        Scalar stage2_alpha = settings.stage2_p_value;
        if (num_codons > 0 && sig_site_count > 0) {
            // Hierarchical FDR threshold
            stage2_alpha = settings.stage2_p_value * (static_cast<Scalar>(sig_site_count) / static_cast<Scalar>(num_codons));
        }

        for (size_t site = 0; site < num_codons; ++site) {
            auto& sr = site_results[site];
            std::vector<Scalar> prop_p_vals(K);
            for (size_t k = 0; k < K; ++k) {
                prop_p_vals[k] = sr.properties[k].p_value;
            }
            std::vector<Scalar> prop_adj_p = hyphy::core::stats::holm_bonferroni(prop_p_vals);
            for (size_t k = 0; k < K; ++k) {
                sr.properties[k].adjusted_p_value = prop_adj_p[k];
            }

            // Classify each property
            for (size_t k = 0; k < K; ++k) {
                auto& p_inf = sr.properties[k];
                // Significant if omnibus passes Stage 1 AND property adjusted p-value <= stage2_alpha
                if (sr.is_significant(settings.p_value_threshold) && p_inf.adjusted_p_value <= stage2_alpha) {
                    if (p_inf.lambda > 0.0) {
                        p_inf.classification = "Conserved";
                    } else if (p_inf.lambda < 0.0) {
                        p_inf.classification = "Changing";
                    } else {
                        p_inf.classification = "Neutral";
                    }
                } else {
                    p_inf.classification = "Neutral";
                }
            }
        }

        // Invoke site_callback with finalized site results
        if (site_callback) {
            for (size_t site = 0; site < num_codons; ++site) {
                site_callback(site, site_results[site]);
            }
        }

        auto end_time = std::chrono::high_resolution_clock::now();
        Scalar elapsed = std::chrono::duration<Scalar>(end_time - start_time).count();

        // Compile Final Result Summary
        PRIMEResult res;
        res.settings = settings;
        res.properties = properties;
        res.global_fit = global_fit;
        res.site_results = std::move(site_results);
        res.total_sites = num_codons;
        res.runtime_seconds = elapsed;

        for (const auto& p : properties) {
            res.conserved_counts[p.name] = 0;
            res.changing_counts[p.name] = 0;
        }

        for (const auto& sr : res.site_results) {
            if (sr.alpha == 0.0 && sr.beta == 0.0 && sr.omnibus_lrt == 0.0) {
                res.invariant_sites++;
            }
            if (sr.is_significant(settings.p_value_threshold)) {
                res.significant_sites++;
                for (const auto& p_inf : sr.properties) {
                    if (p_inf.classification == "Conserved") {
                        res.conserved_counts[p_inf.property_name]++;
                    } else if (p_inf.classification == "Changing") {
                        res.changing_counts[p_inf.property_name]++;
                    }
                }
            }
        }

        return res;
    }

private:
    struct PRIMEThreadWorkspace {
        std::vector<Vector> node_L;
        std::vector<double> node_scale;
        std::vector<int8_t> exact_st;
        Vector spec_tmp;
        Vector spec_msg;
        std::vector<Matrix> P_branches;
        std::vector<std::array<Matrix, 3>> P_bridges;
        PRIMEMatrix pm;
        MG94Matrix pm_bg;
        Scalar cached_omega_test = -1.0;
        std::vector<Scalar> cached_lams;
        bool has_pm = false;
        Scalar cached_omega_bg = -1.0;
        bool has_bg_pm = false;
        std::vector<Scalar> lams_buf;

        void init(size_t num_nodes, size_t num_bridges, int S, size_t K) {
            node_L.assign(num_nodes, Vector::Zero(S));
            node_scale.assign(num_nodes, 0.0);
            exact_st.assign(num_nodes, -1);
            spec_tmp.resize(S);
            spec_msg.resize(S);
            P_branches.resize(num_nodes);
            P_bridges.resize(num_bridges);
            cached_lams.assign(K, 0.0);
            lams_buf.assign(K, 0.0);
            has_pm = false;
            has_bg_pm = false;
        }
    };

    PRIMESiteResult analyze_pattern(
        size_t p_idx,
        const std::vector<size_t>& leaf_to_taxon,
        const SiteResult& fel_res,
        Scalar fel_to_prime_scale,
        const PRIMESparseTemplate& tpl,
        PRIMEThreadWorkspace& ws
    ) const {
        const auto& pattern = aln.patterns[p_idx];
        const auto& code = *(aln.code ? aln.code : GeneticCode::universal());
        const int S = code.num_sense_codons;
        size_t num_nodes = tree.num_nodes();
        bool has_bg = (num_background > 0);

        PRIMESiteResult res;
        res.site_index = p_idx;
        res.fel_alpha = fel_res.alpha;
        res.fel_beta = fel_res.beta;
        res.log_l_fel = fel_res.log_l_alt;
        res.properties.resize(K);
        for (size_t k = 0; k < K; ++k) {
            res.properties[k].property_name = properties[k].name;
        }

        const bool use_global_prior = settings.uses_global_prior() && (global_fit.lambdas.size() == K);

        // Fast path: Invariant site or no non-synonymous substitutions
        if ((fel_res.alpha == 0.0 && fel_res.beta == 0.0) || fel_res.beta <= 1e-4) {
            res.alpha = fel_res.alpha;
            res.beta = fel_res.beta;
            res.beta_nuisance = fel_res.beta_nuisance;
            res.log_l_alt = fel_res.log_l_alt;
            res.omnibus_lrt = 0.0;
            res.omnibus_p_value = 1.0;
            res.omnibus_q_value = 1.0;
            res.total_branch_length = 0.0;
            for (size_t k = 0; k < K; ++k) {
                // Under G-PRIME-centered Empirical Bayes prior with zero nonsynonymous signal,
                // the exact posterior MAP equals global_fit.lambdas[k] while LRT vs FEL stays 0.
                res.properties[k].lambda = (use_global_prior && settings.shrinkage_lambda > 0.0)
                    ? global_fit.lambdas[k]
                    : 0.0;
                res.properties[k].lrt = 0.0;
                res.properties[k].p_value = 1.0;
                res.properties[k].log_l_null = fel_res.log_l_alt;
            }
            return res;
        }

        // Likelihood evaluation function for pattern (factoring alpha: Q(a, b, lams) = a * Q(1, b/a, lams))
        auto eval_pattern_lnl = [&](Scalar a, Scalar b, Scalar b_bg, const std::vector<Scalar>& lams) -> Scalar {
            const Scalar a_safe = std::max<Scalar>(a, 1e-12);
            const Scalar w_test = b / a_safe;
            const Scalar w_bg = b_bg / a_safe;

            bool lams_changed = !ws.has_pm || (std::abs(w_test - ws.cached_omega_test) > 1e-12);
            if (!lams_changed) {
                for (size_t k = 0; k < K; ++k) {
                    if (std::abs(lams[k] - ws.cached_lams[k]) > 1e-12) {
                        lams_changed = true;
                        break;
                    }
                }
            }
            if (lams_changed) {
                if (!ws.pm.update_from_template(1.0, w_test, lams, tpl, settings.max_bound)) {
                    ws.pm.update(1.0, w_test, lams, codon_prop_diffs, gtr_rates, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, code, settings.max_bound);
                }
                ws.cached_omega_test = w_test;
                for (size_t k = 0; k < K; ++k) ws.cached_lams[k] = lams[k];
                ws.has_pm = true;
            }

            if (has_bg && (!ws.has_bg_pm || std::abs(w_bg - ws.cached_omega_bg) > 1e-12)) {
                MG94Parameters p_bg;
                p_bg.alpha = 1.0;
                p_bg.beta = w_bg;
                p_bg.theta_AC = gtr_rates.theta_AC;
                p_bg.theta_AT = gtr_rates.theta_AT;
                p_bg.theta_CG = gtr_rates.theta_CG;
                p_bg.theta_CT = gtr_rates.theta_CT;
                p_bg.theta_GT = gtr_rates.theta_GT;
                ws.pm_bg.update(p_bg, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, code);
                ws.cached_omega_bg = w_bg;
                ws.has_bg_pm = true;
            }

            if (tree.bridges.empty()) {
                auto apply_br = [&](int32_t cid, const Vector& v, int8_t leaf_st, Vector& out) {
                    const Scalar eff_t = a_safe * tree.nodes[static_cast<size_t>(cid)].branch_length;
                    if (!has_bg || is_test_branch[static_cast<size_t>(cid)]) {
                        ws.pm.apply_transition_to_vec(eff_t, v, leaf_st, ws.spec_tmp, out, 0.0);
                    } else {
                        ws.pm_bg.apply_transition_to_vec(eff_t, v, leaf_st, ws.spec_tmp, out, 0.0);
                    }
                };
                return LikelihoodEngine::compute_pattern_log_likelihood_spectral(
                    tree, pattern, leaf_to_taxon, ws.pm.pi, apply_br,
                    ws.node_L, ws.node_scale, ws.exact_st, ws.spec_msg
                );
            }

            for (size_t i = 0; i < num_nodes; ++i) {
                if (tree.nodes[i].id != tree.root_id) {
                    if (is_test_branch[i] || !has_bg) {
                        ws.pm.transition_matrix_into(a_safe * tree.nodes[i].branch_length, ws.P_branches[i]);
                    } else {
                        ws.pm_bg.transition_matrix_into(a_safe * tree.nodes[i].branch_length, ws.P_branches[i]);
                    }
                }
            }
            for (size_t k = 0; k < tree.bridges.size(); ++k) {
                const auto& wb = tree.bridges[k];
                int32_t bid = (wb.bridge_node_id >= 0 && wb.bridge_node_id != wb.hub_node_id) ? wb.bridge_node_id : wb.hub_node_id;
                const bool br_is_test = (!has_bg || (bid >= 0 && static_cast<size_t>(bid) < is_test_branch.size() && is_test_branch[bid]));
                const MG94Matrix& br_model = br_is_test ? static_cast<const MG94Matrix&>(ws.pm) : ws.pm_bg;
                for (int r = 0; r < 3; ++r) {
                    if (wb.weights[r] > 0.0 || r == 0) {
                        br_model.transition_matrix_into(a_safe * wb.branch_lengths[r], ws.P_bridges[k][r]);
                    } else {
                        ws.P_bridges[k][r] = Matrix::Identity(S, S);
                    }
                }
            }

            return FELAnalyzer::compute_pattern_log_likelihood(
                tree, pattern, leaf_to_taxon,
                static_cast<const MG94Matrix&>(ws.pm),
                ws.P_branches, ws.node_L, ws.node_scale, &ws.P_bridges
            );
        };

        // L2 Ridge Shrinkage Penalty: (gamma / 2) * sum_k (lambda_k - mu_k)^2
        // where mu_k = global_fit.lambdas[k] under --prior global, or 0 under --prior zero.
        auto calc_shrinkage_penalty = [&](const std::vector<Scalar>& lams) -> Scalar {
            if (settings.shrinkage_lambda <= 0.0) return 0.0;
            Scalar sum_sq = 0.0;
            for (size_t k = 0; k < K; ++k) {
                Scalar mu = use_global_prior ? global_fit.lambdas[k] : 0.0;
                Scalar diff = lams[k] - mu;
                sum_sq += diff * diff;
            }
            return 0.5 * settings.shrinkage_lambda * sum_sq;
        };

        // --------------------------------------------------------------------
        // 1. Fit Alternative Model (Nelder-Mead ND)
        // Parameter vector x: [alpha, beta_test, (beta_bg), lambda_0, ..., lambda_{K-1}]
        // --------------------------------------------------------------------
        size_t alt_dim = 2 + (has_bg ? 1 : 0) + K;
        std::vector<Scalar> lb_alt(alt_dim, -10.0);
        std::vector<Scalar> ub_alt(alt_dim, 10.0);
        lb_alt[0] = 1e-4; ub_alt[0] = 100.0;  // alpha
        lb_alt[1] = 1e-4; ub_alt[1] = 1000.0; // beta
        if (has_bg) {
            lb_alt[2] = 1e-4; ub_alt[2] = 1000.0; // beta_bg
        }

        const size_t ls = 2 + (has_bg ? 1 : 0);
        auto obj_alt = [&](const std::vector<Scalar>& x) -> Scalar {
            Scalar a = x[0];
            Scalar b = x[1];
            Scalar b_bg = has_bg ? x[2] : 1.0;
            for (size_t k = 0; k < K; ++k) ws.lams_buf[k] = x[ls + k];

            Scalar lnl = eval_pattern_lnl(a, b, b_bg, ws.lams_buf);
            Scalar penalty = calc_shrinkage_penalty(ws.lams_buf);
            return -(lnl - penalty);
        };

        // Simplex Grid Initialization
        std::vector<std::vector<Scalar>> grid_pts;

        // Point 0: The nested FEL point (lambdas = 0) mapped onto PRIME's tree branch-length scale
        std::vector<Scalar> pt_fel(alt_dim, 0.0);
        pt_fel[0] = std::clamp(fel_res.alpha * fel_to_prime_scale, 1e-4, 100.0);
        pt_fel[1] = std::clamp(fel_res.beta * fel_to_prime_scale, 1e-4, 1000.0);
        if (has_bg) pt_fel[2] = std::clamp(fel_res.beta_nuisance * fel_to_prime_scale, 1e-4, 1000.0);
        grid_pts.push_back(pt_fel);

        // Point 1: Global G-PRIME parameters
        if (!global_fit.lambdas.empty() && global_fit.lambdas.size() == K) {
            std::vector<Scalar> pt_glob = pt_fel;
            for (size_t k = 0; k < K; ++k) pt_glob[ls + k] = global_fit.lambdas[k];
            grid_pts.push_back(pt_glob);
        }

        // Coordinate test vertices: +/- 1.0 around prior center on each lambda
        for (size_t k = 0; k < K; ++k) {
            Scalar center_k = use_global_prior ? global_fit.lambdas[k] : 0.0;
            std::vector<Scalar> p_pos = pt_fel;
            if (use_global_prior) {
                for (size_t j = 0; j < K; ++j) p_pos[ls + j] = global_fit.lambdas[j];
            }
            p_pos[ls + k] = std::clamp(center_k + 1.0, -10.0, 10.0);
            grid_pts.push_back(p_pos);

            std::vector<Scalar> p_neg = pt_fel;
            if (use_global_prior) {
                for (size_t j = 0; j < K; ++j) p_neg[ls + j] = global_fit.lambdas[j];
            }
            p_neg[ls + k] = std::clamp(center_k - 1.0, -10.0, 10.0);
            grid_pts.push_back(p_neg);
        }

        std::vector<std::vector<Scalar>> extra_grid_pts(grid_pts.begin() + 1, grid_pts.end());
        auto pt_alt = NelderMeadDynamic::minimize(obj_alt, grid_pts[0], lb_alt, ub_alt, 1e-4, 120, extra_grid_pts);

        res.alpha = pt_alt.x[0];
        res.beta = pt_alt.x[1];
        if (has_bg) res.beta_nuisance = pt_alt.x[2];
        std::vector<Scalar> mle_lambdas(K);
        for (size_t k = 0; k < K; ++k) {
            mle_lambdas[k] = pt_alt.x[ls + k];
            res.properties[k].lambda = mle_lambdas[k];
        }

        Scalar raw_alt_lnl = (-pt_alt.f) + calc_shrinkage_penalty(mle_lambdas);
        res.log_l_alt = raw_alt_lnl;

        // Under zero-centered prior, Alt is nested around FEL (lambda = 0).
        // Under G-PRIME-centered prior, preserve the hierarchical MAP lambdas while ensuring
        // unpenalized LRT vs FEL never turns negative.
        if (res.log_l_alt < res.log_l_fel && !use_global_prior) {
            res.log_l_alt = res.log_l_fel;
            res.alpha = pt_fel[0];
            res.beta = pt_fel[1];
            if (has_bg) res.beta_nuisance = pt_fel[2];
            for (size_t k = 0; k < K; ++k) {
                res.properties[k].lambda = 0.0;
                mle_lambdas[k] = 0.0;
            }
        }

        // --------------------------------------------------------------------
        // 2. Fit Constrained Null Model for each Property k (lambda_k = 0)
        // --------------------------------------------------------------------
        if (settings.compute_property_lrts) {
            if (!use_global_prior && res.log_l_alt <= res.log_l_fel + Scalar(1e-9)) {
                for (size_t k = 0; k < K; ++k) {
                    res.properties[k].log_l_null = res.log_l_alt;
                }
            } else {
                Scalar max_null_lnl = res.log_l_alt;
                for (size_t k = 0; k < K; ++k) {
                    // Null model parameter vector: [alpha, beta, (beta_bg), lambda_{j != k}]
                    // Dimension: alt_dim - 1
                    size_t null_dim = alt_dim - 1;
                    std::vector<Scalar> lb_null(null_dim, -10.0);
                    std::vector<Scalar> ub_null(null_dim, 10.0);
                    lb_null[0] = 1e-4; ub_null[0] = 100.0;
                    lb_null[1] = 1e-4; ub_null[1] = 1000.0;
                    if (has_bg) {
                        lb_null[2] = 1e-4; ub_null[2] = 1000.0;
                    }

                    auto fill_null_lams = [&](const std::vector<Scalar>& x, std::vector<Scalar>& out_lams) {
                        size_t src_idx = 2 + (has_bg ? 1 : 0);
                        for (size_t j = 0; j < K; ++j) {
                            out_lams[j] = (j == k) ? 0.0 : x[src_idx++];
                        }
                    };

                    auto obj_null_k = [&](const std::vector<Scalar>& x) -> Scalar {
                        Scalar a = x[0];
                        Scalar b = x[1];
                        Scalar b_bg = has_bg ? x[2] : 1.0;
                        fill_null_lams(x, ws.lams_buf);

                        Scalar lnl = eval_pattern_lnl(a, b, b_bg, ws.lams_buf);
                        Scalar penalty = calc_shrinkage_penalty(ws.lams_buf);
                        return -(lnl - penalty);
                    };

                    // Start vector 0: MLE from alternative with lambda_k clamped to 0
                    std::vector<Scalar> init_null(null_dim, 0.0);
                    init_null[0] = res.alpha;
                    init_null[1] = res.beta;
                    if (has_bg) init_null[2] = res.beta_nuisance;
                    size_t dst_idx = 2 + (has_bg ? 1 : 0);
                    for (size_t j = 0; j < K; ++j) {
                        if (j != k) init_null[dst_idx++] = mle_lambdas[j];
                    }

                    if (std::abs(mle_lambdas[k]) <= Scalar(1e-5)) {
                        Scalar raw_init_null = (-obj_null_k(init_null)) + calc_shrinkage_penalty(ws.lams_buf);
                        if (raw_init_null >= res.log_l_alt - Scalar(1e-6)) {
                            res.properties[k].log_l_null = raw_init_null;
                            if (raw_init_null > max_null_lnl) {
                                max_null_lnl = raw_init_null;
                            }
                            continue;
                        }
                    }

                    // Start vector 1: All lambdas = 0 (FEL point)
                    std::vector<Scalar> init_null_fel(null_dim, 0.0);
                    init_null_fel[0] = pt_fel[0];
                    init_null_fel[1] = pt_fel[1];
                    if (has_bg) init_null_fel[2] = pt_fel[2];

                    std::vector<std::vector<Scalar>> null_grid = {init_null_fel};
                    auto pt_null_k = NelderMeadDynamic::minimize(obj_null_k, init_null, lb_null, ub_null, 1e-4, 80, null_grid);

                    fill_null_lams(pt_null_k.x, ws.lams_buf);
                    Scalar raw_null_lnl = (-pt_null_k.f) + calc_shrinkage_penalty(ws.lams_buf);
                    res.properties[k].log_l_null = raw_null_lnl;
                    if (raw_null_lnl > max_null_lnl) {
                        max_null_lnl = raw_null_lnl;
                    }
                }

                // Order-independent strict nesting enforcement after all K null fits complete
                if (max_null_lnl > res.log_l_alt) {
                    res.log_l_alt = max_null_lnl;
                    if (!use_global_prior) {
                        for (size_t k = 0; k < K; ++k) {
                            if (res.properties[k].log_l_null >= max_null_lnl - 1e-12) {
                                res.properties[k].lambda = 0.0;
                            }
                        }
                    }
                }
            }
        }

        // Omnibus LRT & p-value vs FEL (df = K) using finalized log_l_alt
        bool valid_omnibus = (res.log_l_alt > -1e10 && res.log_l_fel > -1e10 &&
                              std::isfinite(res.log_l_alt) && std::isfinite(res.log_l_fel));
        Scalar omnibus_lrt = 0.0;
        if (valid_omnibus) {
            omnibus_lrt = 2.0 * (res.log_l_alt - res.log_l_fel);
            if (omnibus_lrt < 0.0) omnibus_lrt = 0.0;
        }
        res.omnibus_lrt = omnibus_lrt;
        res.omnibus_p_value = valid_omnibus
            ? hyphy::core::stats::chi2_p_value(omnibus_lrt, static_cast<Scalar>(K))
            : 1.0;

        // Per-property LRT & p-value using finalized log_l_alt
        if (settings.compute_property_lrts) {
            for (size_t k = 0; k < K; ++k) {
                bool valid_prop = (res.log_l_alt > -1e10 && res.properties[k].log_l_null > -1e10 &&
                                   std::isfinite(res.log_l_alt) && std::isfinite(res.properties[k].log_l_null));
                Scalar prop_lrt = 0.0;
                if (valid_prop) {
                    prop_lrt = 2.0 * (res.log_l_alt - res.properties[k].log_l_null);
                    if (prop_lrt < 0.0) prop_lrt = 0.0;
                }
                res.properties[k].lrt = prop_lrt;
                res.properties[k].p_value = valid_prop ? std::erfc(std::sqrt(prop_lrt / 2.0)) : 1.0;
            }
        }

        res.total_branch_length = res.alpha * baseline_tested_tree_length;
        return res;
    }
};

// ============================================================================
// JSON Serialization Implementations
// ============================================================================

} // namespace hyphy::analyses
