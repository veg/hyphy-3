#pragma once

#include "hyphy/core/types.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/core/rate_matrix.hpp"
#include "hyphy/core/likelihood.hpp"
#include "hyphy/core/ohmic_network.hpp"
#include "hyphy/core/wheatstone_likelihood.hpp"
#include "hyphy/core/provenance.hpp"
#include "hyphy/core/json_output.hpp"
#include "hyphy/core/stats.hpp"
#include "hyphy/opt/optimizer.hpp"
#include "LBFGSB.h"
#include <nlohmann/json.hpp>

#include <chrono>
#include <cmath>
#include <string>
#include <vector>
#include <algorithm>

namespace hyphy::analyses {

using namespace hyphy::core;

struct OhmicAnalysisSettings {
    OhmicSettings network_settings;
    bool use_codon_model = false;          // true: MG94xREV codon model; false: GTR nucleotide model
    bool optimize_bridge_weights = true;   // Refine shunt weights w_{k,r} during ML optimization
    bool optimize_branch_lengths = true;   // Refine backbone & bridge branch lengths
    bool quiet = false;
    std::string input_file;
    std::string output_file;
};

struct OhmicBridgeSummary {
    size_t bridge_index = 0;
    std::string hub_name;
    std::string bridge_name;
    std::array<std::string, 3> child_names;
    std::array<std::vector<std::string>, 4> quartet_clades; // [A, B, C, D] leaf taxon names
    std::array<Scalar, 3> initial_weights{1.0, 0.0, 0.0};
    std::array<Scalar, 3> fitted_weights{1.0, 0.0, 0.0};
    std::array<Scalar, 3> fitted_branch_lengths{0.01, 0.01, 0.01};
    Scalar ohmic_support = 1.0;
    Scalar shunt_stress = 0.0;
};

struct OhmicResult {
    OhmicAnalysisSettings settings;
    OhmicNetwork network;
    std::vector<std::string> taxon_names;
    size_t num_taxa = 0;
    size_t num_sites = 0;
    size_t num_patterns = 0;
    size_t num_super_nodes = 0;
    size_t num_bridges = 0;
    size_t num_collapsed_polytomies = 0;
    Scalar foster_sum = 0.0;

    Scalar single_tree_log_l = 0.0;
    Scalar single_tree_aicc = 0.0;
    Scalar ohmic_log_l = 0.0;
    Scalar ohmic_aicc = 0.0;
    Scalar delta_log_l = 0.0;
    Scalar delta_aicc = 0.0;

    GTRParameters gtr_params;
    MG94Parameters mg94_params;
    std::vector<OhmicBridgeSummary> bridge_summaries;
    std::vector<Scalar> site_single_tree_log_l;
    std::vector<Scalar> site_ohmic_log_l;
    std::vector<Scalar> site_delta_log_l;
    double runtime_seconds = 0.0;
    // Execution provenance captured around run(); empty/0 for hand-built results.
    std::string start_time_iso;
    std::string end_time_iso;
    int cpu_threads = 0;

nlohmann::json to_modern_json(const std::string& filepath = "") const;

nlohmann::json to_legacy_json(const std::string& filepath = "") const;
};

class OhmicAnalyzer {
public:
    Alignment aln;
    OhmicAnalysisSettings settings;

    OhmicAnalyzer(Alignment a, OhmicAnalysisSettings s = {})
        : aln(std::move(a)), settings(std::move(s)) {}

    OhmicResult run(const Matrix* external_embeddings = nullptr) {
        auto t_start = std::chrono::steady_clock::now();

        OhmicResult result;
        result.start_time_iso = Provenance::current_iso8601();
#ifdef _OPENMP
        result.cpu_threads = omp_get_max_threads();
#else
        result.cpu_threads = 1;
#endif
        result.settings = settings;
        result.taxon_names = aln.taxon_names;
        result.num_taxa = aln.num_taxa;
        result.num_sites = settings.use_codon_model ? aln.num_codons : aln.num_nucleotides;
        if (result.num_sites == 0) {
            result.num_sites = aln.num_nucleotides > 0 ? aln.num_nucleotides : aln.num_codons;
        }
        result.num_patterns = aln.patterns.size();

        // 1. Infer Ohmic electrical network and Wheatstone bridges
        result.network = OhmicNetwork::infer(aln, settings.network_settings, external_embeddings);
        result.num_super_nodes = result.network.num_super_nodes;
        result.num_bridges = result.network.bridges.size();
        result.num_collapsed_polytomies = result.network.num_collapsed_polytomies;
        result.foster_sum = result.network.foster_sum;

        init_bridge_summaries(result);

        if (settings.use_codon_model && aln.num_codons > 0) {
            fit_codon_network(result);
        } else {
            fit_nucleotide_network(result);
        }

        for (size_t k = 0; k < result.num_bridges; ++k) {
            result.bridge_summaries[k].fitted_weights = result.network.bridges[k].weights;
            result.bridge_summaries[k].fitted_branch_lengths = result.network.bridges[k].branch_lengths;
        }
        result.network.collapsed_tree.bridges = result.network.bridges;
        result.network.collapsed_tree.node_to_bridge_idx = result.network.node_to_bridge_idx;

        auto t_end = std::chrono::steady_clock::now();
        result.runtime_seconds = std::chrono::duration<double>(t_end - t_start).count();
        result.end_time_iso = Provenance::current_iso8601();
        return result;
    }

private:
    void init_bridge_summaries(OhmicResult& result) const {
        auto collect_clade_leaves = [&](int32_t root_nid) -> std::vector<std::string> {
            std::vector<std::string> leaves;
            if (root_nid < 0 || static_cast<size_t>(root_nid) >= result.network.collapsed_tree.nodes.size()) return leaves;
            std::vector<int32_t> stack = {root_nid};
            while (!stack.empty()) {
                int32_t curr = stack.back();
                stack.pop_back();
                const auto& node = result.network.collapsed_tree.nodes[curr];
                if (node.is_leaf) {
                    leaves.push_back(node.name);
                } else {
                    for (int32_t c : node.children) stack.push_back(c);
                }
            }
            return leaves;
        };

        result.bridge_summaries.clear();
        result.bridge_summaries.resize(result.num_bridges);
        for (size_t k = 0; k < result.num_bridges; ++k) {
            const auto& wb = result.network.bridges[k];
            auto& bs = result.bridge_summaries[k];
            bs.bridge_index = k;
            bs.hub_name = (wb.hub_node_id >= 0) ? result.network.collapsed_tree.nodes[wb.hub_node_id].name : "";
            bs.bridge_name = (wb.bridge_node_id >= 0) ? result.network.backbone_tree.nodes[wb.bridge_node_id].name : "";
            std::unordered_set<std::string> in_abc;
            for (int r = 0; r < 3; ++r) {
                int32_t cid = wb.children[r];
                bs.child_names[r] = (cid >= 0) ? result.network.collapsed_tree.nodes[cid].name : "";
                bs.quartet_clades[r] = collect_clade_leaves(cid);
                for (const auto& nm : bs.quartet_clades[r]) in_abc.insert(nm);
            }
            for (const auto& nm : aln.taxon_names) {
                if (in_abc.find(nm) == in_abc.end()) {
                    bs.quartet_clades[3].push_back(nm);
                }
            }
            bs.initial_weights = wb.weights;
            bs.fitted_weights = wb.weights;
            bs.fitted_branch_lengths = wb.branch_lengths;
            bs.ohmic_support = wb.ohmic_support;
            bs.shunt_stress = wb.shunt_stress;
        }
    }

    static Scalar compute_aicc(Scalar log_l, size_t k_params, size_t n_obs) {
        size_t n_clamped = std::max<size_t>(n_obs, k_params + 2);
        return hyphy::core::stats::compute_aicc(log_l, k_params, n_clamped);
    }

    void fit_nucleotide_network(OhmicResult& result) {
        Alignment nuc_aln = (aln.num_nucleotides > 0 && aln.num_codons == 0)
            ? aln
            : aln.to_nucleotide_alignment();

        // 1. Fit baseline single tree (GTR) + Ohmic-regularized Spectral-Cavity NNI
        opt::GTRFitter gtr_fitter(result.network.backbone_tree, nuc_aln);
        auto base_fit = gtr_fitter.fit();
        result.gtr_params = base_fit.params;
        result.network.backbone_tree = base_fit.tree;

        GTRMatrix gtr;
        gtr.update(result.gtr_params, nuc_aln.nuc_frequencies);
        auto bb_leaf_map = LikelihoodEngine::build_leaf_to_taxon_map(result.network.backbone_tree, nuc_aln);

        int total_nni_swaps = 0;
        const Matrix* d_syn_ptr = (result.network.D_backbone.rows() > 0) ? &result.network.D_backbone : nullptr;
        for (int nni_pass = 0; nni_pass < 4; ++nni_pass) {
            int sw = opt::GTRFitter::sweep_gtr_nni_cavity(
                result.network.backbone_tree, nuc_aln, gtr, bb_leaf_map, d_syn_ptr
            );
            total_nni_swaps += sw;
            if (sw == 0) break;
            opt::GTRFitter::sweep_gtr_branches_cavity(
                result.network.backbone_tree, nuc_aln, gtr, bb_leaf_map, 1e-3, 10
            );
            if (sw <= 1) break;
        }

        if (total_nni_swaps > 0) {
            result.single_tree_log_l = LikelihoodEngine::compute_gtr_log_likelihood(
                result.network.backbone_tree, nuc_aln, gtr, &bb_leaf_map
            );
            OhmicNetwork::rebuild_bridges(result.network, aln, settings.network_settings);
            result.num_bridges = result.network.bridges.size();
            result.num_collapsed_polytomies = result.network.num_collapsed_polytomies;
            init_bridge_summaries(result);
        } else {
            result.single_tree_log_l = base_fit.log_likelihood;
        }

        // Transfer optimized backbone branch lengths onto collapsed_tree and bridges
        for (size_t nid = 0; nid < result.network.collapsed_tree.nodes.size(); ++nid) {
            if (nid < result.network.backbone_tree.nodes.size() &&
                (result.network.collapsed_tree.nodes[nid].is_leaf ||
                 !result.network.collapsed_tree.nodes[nid].children.empty())) {
                // Keep 0.0 on root-child bridge hub if hub_node_id == bridge_node_id
                int32_t b_idx = result.network.node_to_bridge_idx[nid];
                if (b_idx >= 0 && result.network.bridges[b_idx].hub_node_id == result.network.bridges[b_idx].bridge_node_id) {
                    result.network.collapsed_tree.nodes[nid].branch_length = 0.0;
                } else {
                    result.network.collapsed_tree.nodes[nid].branch_length = result.network.backbone_tree.nodes[nid].branch_length;
                }
            }
        }
        for (auto& wb : result.network.bridges) {
            if (wb.bridge_node_id >= 0 && static_cast<size_t>(wb.bridge_node_id) < result.network.backbone_tree.nodes.size()) {
                wb.branch_lengths[0] = result.network.backbone_tree.nodes[wb.bridge_node_id].branch_length;
                wb.branch_lengths[1] = std::max<Scalar>(1e-5, wb.branch_lengths[0] * wb.shunt_stress);
            }
        }

        auto leaf_map = LikelihoodEngine::build_leaf_to_taxon_map(result.network.collapsed_tree, nuc_aln);

        // 2. Refine Wheatstone bridge branch lengths and shunt weights under GTR via exact O(N * L) spectral-cavity DFS
        std::vector<Scalar> pat_ohm, pat_single;
        if (!result.network.bridges.empty() && (settings.optimize_branch_lengths || settings.optimize_bridge_weights)) {
            Tree& tree = result.network.collapsed_tree;
            size_t num_nodes = tree.num_nodes();
            size_t num_bridges = result.network.bridges.size();
            size_t num_patterns = nuc_aln.patterns.size();
            using Mat4X = Eigen::Matrix<Scalar, 4, Eigen::Dynamic>;

            std::vector<Mat4X> D(num_nodes, Mat4X::Ones(4, static_cast<Eigen::Index>(num_patterns)));
            std::vector<Mat4X> P_D(num_nodes, Mat4X::Ones(4, static_cast<Eigen::Index>(num_patterns)));
            std::vector<Mat4X> U(num_nodes, Mat4X::Ones(4, static_cast<Eigen::Index>(num_patterns)));
            std::vector<Matrix4> P_branch(num_nodes, Matrix4::Identity());
            std::vector<std::array<Matrix4, 3>> P_bridges(num_bridges);

            for (int32_t nid : tree.post_order) {
                const auto& node = tree.nodes[nid];
                if (node.is_leaf) {
                    size_t t_idx = leaf_map[nid];
                    for (size_t p = 0; p < num_patterns; ++p) {
                        const Eigen::Index ep = static_cast<Eigen::Index>(p);
                        auto col_view = D[nid].col(ep);
                        LikelihoodEngine::init_leaf_likelihood(nuc_aln.patterns[p], t_idx, 4, col_view);
                    }
                }
            }

            std::vector<Scalar> pat_weights(num_patterns, 1.0);
            for (size_t p = 0; p < num_patterns; ++p) {
                pat_weights[p] = LikelihoodEngine::pattern_weight(nuc_aln.patterns[p]);
            }

            Mat4X c_spec(4, static_cast<Eigen::Index>(num_patterns));
            Mat4X Y_buf(4, static_cast<Eigen::Index>(num_patterns));
            Mat4X W_buf(4, static_cast<Eigen::Index>(num_patterns));
            Mat4X PY1_buf(4, static_cast<Eigen::Index>(num_patterns));
            Mat4X PY2_buf(4, static_cast<Eigen::Index>(num_patterns));
            Mat4X Z1_buf(4, static_cast<Eigen::Index>(num_patterns));
            Mat4X Z2_buf(4, static_cast<Eigen::Index>(num_patterns));
            Mat4X V_tmp(4, static_cast<Eigen::Index>(num_patterns));
            std::vector<Mat4X> u_below(num_nodes, Mat4X(4, static_cast<Eigen::Index>(num_patterns)));
            Mat4X u_c_buf(4, static_cast<Eigen::Index>(num_patterns));
            Eigen::Matrix<Scalar, 1, Eigen::Dynamic> lk_row(static_cast<Eigen::Index>(num_patterns));
            std::vector<Scalar> base_vec(num_patterns, 0.0);
            std::vector<Scalar> p1_vec(num_patterns, 0.0);
            std::vector<Scalar> p2_vec(num_patterns, 0.0);

            std::vector<std::vector<double>> D_scale(num_nodes, std::vector<double>(num_patterns, 0.0));
            std::vector<std::vector<double>> U_scale(num_nodes, std::vector<double>(num_patterns, 0.0));
            std::vector<double> u_bel_scale(num_patterns, 0.0);
            std::vector<double> u_c_scale(num_patterns, 0.0);
            std::vector<double> bridge_scale(num_patterns, 0.0);

            auto normalize_cols_underflow = [&](Mat4X& M, std::vector<double>& log_scale_acc) {
                for (size_t p = 0; p < num_patterns; ++p) {
                    const Eigen::Index ep = static_cast<Eigen::Index>(p);
                    Scalar mx = M.col(ep).maxCoeff();
                    if (mx > 0.0 && mx < 1e-50) {
                        M.col(ep) /= mx;
                        log_scale_acc[p] += std::log(mx);
                    }
                }
            };

            for (int pass = 0; pass < 2; ++pass) {
                for (const auto& node : tree.nodes) {
                    if (node.id != tree.root_id && (node.is_leaf || !node.children.empty())) {
                        P_branch[node.id] = gtr.transition_matrix(node.branch_length);
                    }
                }
                for (size_t k = 0; k < num_bridges; ++k) {
                    for (int r = 0; r < 3; ++r) {
                        P_bridges[k][r] = (result.network.bridges[k].weights[r] > 0.0 || r < 2)
                            ? gtr.transition_matrix(result.network.bridges[k].branch_lengths[r])
                            : Matrix4::Identity();
                    }
                }

                // Bottom-up postorder pass
                for (int32_t nid : tree.post_order) {
                    const auto& node = tree.nodes[nid];
                    if (node.is_leaf) {
                        std::fill(D_scale[nid].begin(), D_scale[nid].end(), 0.0);
                        if (nid != tree.root_id) {
                            P_D[nid].noalias() = P_branch[nid] * D[nid];
                        }
                    } else {
                        int32_t b_idx = (static_cast<size_t>(nid) < result.network.node_to_bridge_idx.size())
                            ? result.network.node_to_bridge_idx[nid] : -1;
                        if (b_idx >= 0) {
                            const auto& wb = result.network.bridges[static_cast<size_t>(b_idx)];
                            const Mat4X& M_A = P_D[wb.children[0]];
                            const Mat4X& M_B = P_D[wb.children[1]];
                            const Mat4X& M_C = P_D[wb.children[2]];
                            D[nid].setZero();
                            if (wb.weights[0] > 0.0) {
                                Y_buf.noalias() = M_A.cwiseProduct(M_B);
                                PY1_buf.noalias() = P_bridges[b_idx][0] * Y_buf;
                                D[nid].noalias() += wb.weights[0] * PY1_buf.cwiseProduct(M_C);
                            }
                            if (wb.weights[1] > 0.0) {
                                Y_buf.noalias() = M_A.cwiseProduct(M_C);
                                PY2_buf.noalias() = P_bridges[b_idx][1] * Y_buf;
                                D[nid].noalias() += wb.weights[1] * PY2_buf.cwiseProduct(M_B);
                            }
                            for (size_t p = 0; p < num_patterns; ++p) {
                                D_scale[nid][p] = D_scale[wb.children[0]][p] + D_scale[wb.children[1]][p] + D_scale[wb.children[2]][p];
                            }
                            normalize_cols_underflow(D[nid], D_scale[nid]);
                        } else {
                            D[nid].setOnes();
                            std::fill(D_scale[nid].begin(), D_scale[nid].end(), 0.0);
                            for (int32_t cid : node.children) {
                                D[nid].array() *= P_D[cid].array();
                                for (size_t p = 0; p < num_patterns; ++p) {
                                    D_scale[nid][p] += D_scale[cid][p];
                                }
                                normalize_cols_underflow(D[nid], D_scale[nid]);
                            }
                        }
                        if (nid != tree.root_id) {
                            P_D[nid].noalias() = P_branch[nid] * D[nid];
                        }
                    }
                }

                U[tree.root_id].colwise() = gtr.pi;
                std::fill(U_scale[tree.root_id].begin(), U_scale[tree.root_id].end(), 0.0);

                std::function<void(int32_t)> dfs_bridge = [&](int32_t uid) {
                    const auto& node = tree.nodes[uid];
                    if (node.is_leaf || node.children.empty()) return;

                    Mat4X& u_bel = u_below[uid];
                    if (uid == tree.root_id) {
                        u_bel.colwise() = gtr.pi;
                        std::fill(u_bel_scale.begin(), u_bel_scale.end(), 0.0);
                    } else {
                        u_bel.noalias() = P_branch[uid].transpose() * U[uid];
                        u_bel_scale = U_scale[uid];
                    }
                    normalize_cols_underflow(u_bel, u_bel_scale);

                    int32_t b_idx = (static_cast<size_t>(uid) < result.network.node_to_bridge_idx.size())
                        ? result.network.node_to_bridge_idx[uid] : -1;

                    if (b_idx >= 0) {
                        size_t k = static_cast<size_t>(b_idx);
                        auto& wb = result.network.bridges[k];
                        int32_t id_A = wb.children[0];
                        int32_t id_B = wb.children[1];
                        int32_t id_C = wb.children[2];
                        for (size_t p = 0; p < num_patterns; ++p) {
                            bridge_scale[p] = u_bel_scale[p] + D_scale[id_A][p] + D_scale[id_B][p] + D_scale[id_C][p];
                        }

                        // 1. Optimize secondary bridge length t_{k,2}
                        if (settings.optimize_branch_lengths && wb.weights[1] > 0.0) {
                            const Mat4X& M_A = P_D[id_A];
                            const Mat4X& M_B = P_D[id_B];
                            const Mat4X& M_C = P_D[id_C];
                            Y_buf.noalias() = M_A.cwiseProduct(M_B);
                            PY1_buf.noalias() = P_bridges[k][0] * Y_buf;
                            W_buf.noalias() = PY1_buf.cwiseProduct(M_C);
                            lk_row.noalias() = wb.weights[0] * (u_bel.cwiseProduct(W_buf)).colwise().sum();
                            for (size_t p = 0; p < num_patterns; ++p) {
                                base_vec[p] = lk_row(static_cast<Eigen::Index>(p));
                            }
                            Y_buf.noalias() = M_A.cwiseProduct(M_C);
                            W_buf.noalias() = wb.weights[1] * u_bel.cwiseProduct(M_B);
                            c_spec.noalias() = (gtr.U_pi.transpose() * W_buf).cwiseProduct(gtr.V_pi * Y_buf);

                            Scalar init_t2 = wb.branch_lengths[1];
                            auto t2_obj = [&](Scalar t2) -> Scalar {
                                Vector4 exp_lam = (gtr.eigenvalues * t2).array().exp();
                                lk_row.noalias() = exp_lam.transpose() * c_spec;
                                Scalar lnl = 0.0;
                                for (size_t p = 0; p < num_patterns; ++p) {
                                    Scalar lk = base_vec[p] + lk_row(static_cast<Eigen::Index>(p));
                                    lnl += pat_weights[p] * (((lk > 1e-300) ? std::log(lk) : -690.7755) + bridge_scale[p]);
                                }
                                return -lnl;
                            };
                            auto [best_t2, _] = opt::Brent1D::minimize(t2_obj, 1e-6, std::max<Scalar>(init_t2, 1e-4), 2.0, 1e-4, 20);
                            wb.branch_lengths[1] = best_t2;
                            P_bridges[k][1] = gtr.transition_matrix(best_t2);
                        }

                        // 2. Optimize primary bridge length t_{k,1}
                        if (settings.optimize_branch_lengths) {
                            const Mat4X& M_A = P_D[id_A];
                            const Mat4X& M_B = P_D[id_B];
                            const Mat4X& M_C = P_D[id_C];
                            Y_buf.noalias() = M_A.cwiseProduct(M_C);
                            PY2_buf.noalias() = P_bridges[k][1] * Y_buf;
                            W_buf.noalias() = PY2_buf.cwiseProduct(M_B);
                            lk_row.noalias() = wb.weights[1] * (u_bel.cwiseProduct(W_buf)).colwise().sum();
                            for (size_t p = 0; p < num_patterns; ++p) {
                                base_vec[p] = lk_row(static_cast<Eigen::Index>(p));
                            }
                            Y_buf.noalias() = M_A.cwiseProduct(M_B);
                            W_buf.noalias() = wb.weights[0] * u_bel.cwiseProduct(M_C);
                            c_spec.noalias() = (gtr.U_pi.transpose() * W_buf).cwiseProduct(gtr.V_pi * Y_buf);

                            Scalar init_t1 = wb.branch_lengths[0];
                            auto t1_obj = [&](Scalar t1) -> Scalar {
                                Vector4 exp_lam = (gtr.eigenvalues * t1).array().exp();
                                lk_row.noalias() = exp_lam.transpose() * c_spec;
                                Scalar lnl = 0.0;
                                for (size_t p = 0; p < num_patterns; ++p) {
                                    Scalar lk = base_vec[p] + lk_row(static_cast<Eigen::Index>(p));
                                    lnl += pat_weights[p] * (((lk > 1e-300) ? std::log(lk) : -690.7755) + bridge_scale[p]);
                                }
                                return -lnl;
                            };
                            auto [best_t1, _] = opt::Brent1D::minimize(t1_obj, 1e-6, std::max<Scalar>(init_t1, 1e-4), 2.0, 1e-4, 20);
                            wb.branch_lengths[0] = best_t1;
                            P_bridges[k][0] = gtr.transition_matrix(best_t1);
                        }

                        // 3. Optimize shunt weight w_{k,2} in [0, 0.99] via pure scalar mixture (zero matrix multiplies)
                        if (settings.optimize_bridge_weights) {
                            const Mat4X& M_A = P_D[id_A];
                            const Mat4X& M_B = P_D[id_B];
                            const Mat4X& M_C = P_D[id_C];
                            Y_buf.noalias() = M_A.cwiseProduct(M_B);
                            PY1_buf.noalias() = P_bridges[k][0] * Y_buf;
                            lk_row.noalias() = (u_bel.cwiseProduct(PY1_buf.cwiseProduct(M_C))).colwise().sum();
                            for (size_t p = 0; p < num_patterns; ++p) p1_vec[p] = lk_row(static_cast<Eigen::Index>(p));

                            Y_buf.noalias() = M_A.cwiseProduct(M_C);
                            PY2_buf.noalias() = P_bridges[k][1] * Y_buf;
                            lk_row.noalias() = (u_bel.cwiseProduct(PY2_buf.cwiseProduct(M_B))).colwise().sum();
                            for (size_t p = 0; p < num_patterns; ++p) p2_vec[p] = lk_row(static_cast<Eigen::Index>(p));

                            Scalar init_w2 = wb.weights[1];
                            auto w2_obj = [&](Scalar w2) -> Scalar {
                                Scalar w1 = 1.0 - w2;
                                Scalar lnl = 0.0;
                                for (size_t p = 0; p < num_patterns; ++p) {
                                    Scalar lk = w1 * p1_vec[p] + w2 * p2_vec[p];
                                    lnl += pat_weights[p] * (((lk > 1e-300) ? std::log(lk) : -690.7755) + bridge_scale[p]);
                                }
                                return -lnl;
                            };
                            auto [best_w2, _] = opt::Brent1D::minimize(w2_obj, 0.0, std::clamp<Scalar>(init_w2, 0.01, 0.95), 0.99, 1e-4, 20);
                            wb.weights = {1.0 - best_w2, best_w2, 0.0};
                        }

                        // 4. Refine the 3 incident child branches {id_A, id_B, id_C} via spectral dot product
                        if (settings.optimize_branch_lengths && wb.weights[1] > 1e-4) {
                            for (int c_idx = 0; c_idx < 3; ++c_idx) {
                                int32_t cid = wb.children[c_idx];
                                if (cid < 0) continue;
                                const Mat4X& M_A = P_D[id_A];
                                const Mat4X& M_B = P_D[id_B];
                                const Mat4X& M_C = P_D[id_C];
                                if (c_idx == 0) {
                                    W_buf.noalias() = u_bel.cwiseProduct(M_C);
                                    Z1_buf.noalias() = P_bridges[k][0].transpose() * W_buf;
                                    W_buf.noalias() = u_bel.cwiseProduct(M_B);
                                    Z2_buf.noalias() = P_bridges[k][1].transpose() * W_buf;
                                    V_tmp.noalias() = wb.weights[0] * Z1_buf.cwiseProduct(M_B) + wb.weights[1] * Z2_buf.cwiseProduct(M_C);
                                } else if (c_idx == 1) {
                                    W_buf.noalias() = u_bel.cwiseProduct(M_C);
                                    Z1_buf.noalias() = P_bridges[k][0].transpose() * W_buf;
                                    Y_buf.noalias() = M_A.cwiseProduct(M_C);
                                    PY2_buf.noalias() = P_bridges[k][1] * Y_buf;
                                    V_tmp.noalias() = wb.weights[0] * Z1_buf.cwiseProduct(M_A) + wb.weights[1] * u_bel.cwiseProduct(PY2_buf);
                                } else {
                                    Y_buf.noalias() = M_A.cwiseProduct(M_B);
                                    PY1_buf.noalias() = P_bridges[k][0] * Y_buf;
                                    W_buf.noalias() = u_bel.cwiseProduct(M_B);
                                    Z2_buf.noalias() = P_bridges[k][1].transpose() * W_buf;
                                    V_tmp.noalias() = wb.weights[0] * u_bel.cwiseProduct(PY1_buf) + wb.weights[1] * Z2_buf.cwiseProduct(M_A);
                                }
                                c_spec.noalias() = (gtr.U_pi.transpose() * V_tmp).cwiseProduct(gtr.V_pi * D[cid]);

                                Scalar init_bl = tree.nodes[cid].branch_length;
                                auto c_obj = [&](Scalar bl) -> Scalar {
                                    Vector4 exp_lam = (gtr.eigenvalues * bl).array().exp();
                                    lk_row.noalias() = exp_lam.transpose() * c_spec;
                                    Scalar lnl = 0.0;
                                    for (size_t p = 0; p < num_patterns; ++p) {
                                        Scalar lk = lk_row(static_cast<Eigen::Index>(p));
                                        lnl += pat_weights[p] * (((lk > 1e-300) ? std::log(lk) : -690.7755) + bridge_scale[p]);
                                    }
                                    return -lnl;
                                };
                                auto [best_c, _] = opt::Brent1D::minimize(c_obj, 1e-6, std::max<Scalar>(init_bl, 1e-4), 2.0, 1e-4, 15);
                                tree.nodes[cid].branch_length = best_c;
                                P_branch[cid] = gtr.transition_matrix(best_c);
                                P_D[cid].noalias() = P_branch[cid] * D[cid];
                            }
                        }

                        // Propagate upward cavity vectors U[id_A], U[id_B], U[id_C] and recurse into child subtrees
                        {
                            const Mat4X& M_A = P_D[id_A];
                            const Mat4X& M_B = P_D[id_B];
                            const Mat4X& M_C = P_D[id_C];
                            W_buf.noalias() = u_bel.cwiseProduct(M_C);
                            Z1_buf.noalias() = P_bridges[k][0].transpose() * W_buf;
                            W_buf.noalias() = u_bel.cwiseProduct(M_B);
                            Z2_buf.noalias() = P_bridges[k][1].transpose() * W_buf;
                            Y_buf.noalias() = M_A.cwiseProduct(M_B);
                            PY1_buf.noalias() = P_bridges[k][0] * Y_buf;
                            Y_buf.noalias() = M_A.cwiseProduct(M_C);
                            PY2_buf.noalias() = P_bridges[k][1] * Y_buf;

                            U[id_A].noalias() = wb.weights[0] * Z1_buf.cwiseProduct(M_B) + wb.weights[1] * Z2_buf.cwiseProduct(M_C);
                            U[id_B].noalias() = wb.weights[0] * Z1_buf.cwiseProduct(M_A) + wb.weights[1] * u_bel.cwiseProduct(PY2_buf);
                            U[id_C].noalias() = wb.weights[0] * u_bel.cwiseProduct(PY1_buf) + wb.weights[1] * Z2_buf.cwiseProduct(M_A);
                            for (size_t p = 0; p < num_patterns; ++p) {
                                U_scale[id_A][p] = u_bel_scale[p] + D_scale[id_B][p] + D_scale[id_C][p];
                                U_scale[id_B][p] = u_bel_scale[p] + D_scale[id_A][p] + D_scale[id_C][p];
                                U_scale[id_C][p] = u_bel_scale[p] + D_scale[id_A][p] + D_scale[id_B][p];
                            }
                            normalize_cols_underflow(U[id_A], U_scale[id_A]);
                            normalize_cols_underflow(U[id_B], U_scale[id_B]);
                            normalize_cols_underflow(U[id_C], U_scale[id_C]);
                        }
                        dfs_bridge(id_A);
                        dfs_bridge(id_B);
                        dfs_bridge(id_C);

                        // Refresh D[uid] and P_D[uid] after child subtrees return
                        {
                            const Mat4X& M_A = P_D[id_A];
                            const Mat4X& M_B = P_D[id_B];
                            const Mat4X& M_C = P_D[id_C];
                            Y_buf.noalias() = M_A.cwiseProduct(M_B);
                            PY1_buf.noalias() = P_bridges[k][0] * Y_buf;
                            Y_buf.noalias() = M_A.cwiseProduct(M_C);
                            PY2_buf.noalias() = P_bridges[k][1] * Y_buf;
                            D[uid].noalias() = wb.weights[0] * PY1_buf.cwiseProduct(M_C)
                                             + wb.weights[1] * PY2_buf.cwiseProduct(M_B);
                            for (size_t p = 0; p < num_patterns; ++p) {
                                D_scale[uid][p] = D_scale[id_A][p] + D_scale[id_B][p] + D_scale[id_C][p];
                            }
                            normalize_cols_underflow(D[uid], D_scale[uid]);
                            if (uid != tree.root_id) {
                                P_D[uid].noalias() = P_branch[uid] * D[uid];
                            }
                        }
                    } else {
                        size_t n_ch = node.children.size();
                        std::vector<double> saved_u_bel_scale = u_bel_scale;
                        for (size_t i = 0; i < n_ch; ++i) {
                            int32_t cid = node.children[i];
                            u_c_buf = u_below[uid];
                            u_c_scale = saved_u_bel_scale;
                            for (size_t j = 0; j < n_ch; ++j) {
                                if (j != i) {
                                    u_c_buf.array() *= P_D[node.children[j]].array();
                                    for (size_t p = 0; p < num_patterns; ++p) {
                                        u_c_scale[p] += D_scale[node.children[j]][p];
                                    }
                                    normalize_cols_underflow(u_c_buf, u_c_scale);
                                }
                            }
                            normalize_cols_underflow(u_c_buf, u_c_scale);
                            U[cid] = u_c_buf;
                            U_scale[cid] = u_c_scale;
                            dfs_bridge(cid);
                        }
                        D[uid].setOnes();
                        std::fill(D_scale[uid].begin(), D_scale[uid].end(), 0.0);
                        for (int32_t cid : node.children) {
                            D[uid].array() *= P_D[cid].array();
                            for (size_t p = 0; p < num_patterns; ++p) {
                                D_scale[uid][p] += D_scale[cid][p];
                            }
                            normalize_cols_underflow(D[uid], D_scale[uid]);
                        }
                        if (uid != tree.root_id) {
                            P_D[uid].noalias() = P_branch[uid] * D[uid];
                        }
                    }
                };

                dfs_bridge(tree.root_id);
            }
        }

        result.ohmic_log_l = WheatstoneLikelihood::compute_gtr_log_likelihood(
            result.network, nuc_aln, gtr, 1.0, &leaf_map, &pat_ohm
        );
        // Ensure Ohmic network is at least as good as the nested single-tree special case (w2 = 0)
        if (result.ohmic_log_l < result.single_tree_log_l) {
            for (auto& wb : result.network.bridges) {
                wb.weights = {1.0, 0.0, 0.0};
            }
            result.ohmic_log_l = WheatstoneLikelihood::compute_gtr_log_likelihood(
                result.network, nuc_aln, gtr, 1.0, &leaf_map, &pat_ohm
            );
        }

        size_t n_obs = nuc_aln.num_nucleotides * nuc_aln.num_taxa;
        size_t n_br = (nuc_aln.num_taxa >= 3) ? (2 * nuc_aln.num_taxa - 3) : (nuc_aln.num_taxa == 2 ? 1 : 0);
        size_t k_single = 5 + n_br;
        size_t k_active_bridges = 0;
        for (const auto& wb : result.network.bridges) {
            if (wb.weights[1] > 1e-4) k_active_bridges++;
        }
        size_t params_per_active = (settings.optimize_bridge_weights ? 1 : 0) + (settings.optimize_branch_lengths ? 1 : 0);
        size_t k_plus = k_single + k_active_bridges * params_per_active;
        size_t k_ohmic = k_plus;

        result.single_tree_aicc = compute_aicc(result.single_tree_log_l, k_single, n_obs);
        result.ohmic_aicc = compute_aicc(result.ohmic_log_l, k_ohmic, n_obs);
        result.delta_log_l = result.ohmic_log_l - result.single_tree_log_l;
        result.delta_aicc = result.single_tree_aicc - result.ohmic_aicc;

        // Compute per-site log-likelihood profile (Ohmic vs Single-Tree)
        OhmicNetwork single_net = result.network;
        for (auto& wb : single_net.bridges) wb.weights = {1.0, 0.0, 0.0};
        WheatstoneLikelihood::compute_gtr_log_likelihood(single_net, nuc_aln, gtr, 1.0, &leaf_map, &pat_single);

        size_t S_sites = nuc_aln.site_to_pattern.size();
        result.site_single_tree_log_l.resize(S_sites, 0.0);
        result.site_ohmic_log_l.resize(S_sites, 0.0);
        result.site_delta_log_l.resize(S_sites, 0.0);
        for (size_t s = 0; s < S_sites; ++s) {
            size_t p = nuc_aln.site_to_pattern[s];
            result.site_single_tree_log_l[s] = pat_single[p];
            result.site_ohmic_log_l[s] = pat_ohm[p];
            result.site_delta_log_l[s] = pat_ohm[p] - pat_single[p];
        }
    }

    void fit_codon_network(OhmicResult& result) {
        // 1. Fit baseline single tree under MG94xREV
        opt::MG94Fitter mg_fitter(result.network.backbone_tree, aln);
        auto base_fit = mg_fitter.fit_full_model(1.0, MG94Parameters{}, nullptr, 40, 1e-4);
        result.single_tree_log_l = base_fit.log_likelihood;
        result.mg94_params = base_fit.params;
        result.network.backbone_tree = base_fit.tree;

        for (size_t nid = 0; nid < result.network.collapsed_tree.nodes.size(); ++nid) {
            if (nid < base_fit.tree.nodes.size() &&
                (result.network.collapsed_tree.nodes[nid].is_leaf ||
                 !result.network.collapsed_tree.nodes[nid].children.empty())) {
                int32_t b_idx = result.network.node_to_bridge_idx[nid];
                if (b_idx >= 0 && result.network.bridges[b_idx].hub_node_id == result.network.bridges[b_idx].bridge_node_id) {
                    result.network.collapsed_tree.nodes[nid].branch_length = 0.0;
                } else {
                    result.network.collapsed_tree.nodes[nid].branch_length = base_fit.tree.nodes[nid].branch_length;
                }
            }
        }
        for (auto& wb : result.network.bridges) {
            if (wb.bridge_node_id >= 0 && static_cast<size_t>(wb.bridge_node_id) < base_fit.tree.nodes.size()) {
                wb.branch_lengths[0] = base_fit.tree.nodes[wb.bridge_node_id].branch_length;
                wb.branch_lengths[1] = std::max<Scalar>(1e-5, wb.branch_lengths[0] * wb.shunt_stress);
            }
        }

        // 2. Joint Fréchet quasi-Newton optimization over Wheatstone network
        const auto init_bridges = result.network.bridges;
        const MG94Parameters init_mg94_params = result.mg94_params;
        auto leaf_map = LikelihoodEngine::build_leaf_to_taxon_map(result.network.collapsed_tree, aln);
        size_t K = result.network.bridges.size();
        if (K > 0 && (settings.optimize_branch_lengths || settings.optimize_bridge_weights)) {
            // Optimize bridge lengths t_{k,1}, t_{k,2} and logit weights w_{k,2} + omega via L-BFGS-B
            size_t dim = 3 * K + 1;
            Vector x(dim), lb(dim), ub(dim);
            for (size_t k = 0; k < K; ++k) {
                x(3 * k + 0) = std::log(std::clamp<Scalar>(result.network.bridges[k].branch_lengths[0], 1e-5, 5.0));
                lb(3 * k + 0) = -12.0; ub(3 * k + 0) = 2.0;
                x(3 * k + 1) = std::log(std::clamp<Scalar>(result.network.bridges[k].branch_lengths[1], 1e-5, 5.0));
                lb(3 * k + 1) = -12.0; ub(3 * k + 1) = 2.0;
                Scalar w2 = std::clamp<Scalar>(result.network.bridges[k].weights[1], 1e-4, 0.99);
                x(3 * k + 2) = std::log(w2 / (1.0 - w2));
                lb(3 * k + 2) = -10.0; ub(3 * k + 2) = 4.0;
            }
            x(3 * K) = std::log(std::clamp<Scalar>(result.mg94_params.beta, 1e-3, 10.0));
            lb(3 * K) = -8.0; ub(3 * K) = 4.0;

            Scalar best_fx = std::numeric_limits<Scalar>::infinity();
            Vector best_x = x;
            auto obj = [&](const Vector& y, Vector& grad) -> Scalar {
                for (size_t k = 0; k < K; ++k) {
                    result.network.bridges[k].branch_lengths[0] = std::exp(y(3 * k + 0));
                    result.network.bridges[k].branch_lengths[1] = std::exp(y(3 * k + 1));
                    Scalar w2 = 1.0 / (1.0 + std::exp(-y(3 * k + 2)));
                    result.network.bridges[k].weights = {1.0 - w2, w2, 0.0};
                }
                result.mg94_params.beta = std::exp(y(3 * K));

                auto gres = WheatstoneLikelihood::compute_joint_frechet_gradients(
                    result.network, aln, result.mg94_params, &leaf_map
                );

                grad.resize(dim);
                for (size_t k = 0; k < K; ++k) {
                    Scalar t1 = result.network.bridges[k].branch_lengths[0];
                    Scalar t2 = result.network.bridges[k].branch_lengths[1];
                    Scalar w2 = result.network.bridges[k].weights[1];
                    grad(3 * k + 0) = settings.optimize_branch_lengths ? (-t1 * gres.grad_bridge_lengths[k][0]) : 0.0;
                    grad(3 * k + 1) = settings.optimize_branch_lengths ? (-t2 * gres.grad_bridge_lengths[k][1]) : 0.0;
                    Scalar dL_dw2 = gres.grad_bridge_weights[k][1] - gres.grad_bridge_weights[k][0];
                    grad(3 * k + 2) = settings.optimize_bridge_weights ? (-w2 * (1.0 - w2) * dL_dw2) : 0.0;
                }
                grad(3 * K) = -result.mg94_params.beta * gres.grad_omega;
                Scalar fx_val = -gres.log_likelihood;
                if (std::isfinite(fx_val) && fx_val < best_fx) {
                    best_fx = fx_val;
                    best_x = y;
                }
                return fx_val;
            };

            LBFGSpp::LBFGSBParam<Scalar> opt_param;
            opt_param.m = 6;
            opt_param.epsilon = 1e-4;
            opt_param.max_iterations = 30;
            LBFGSpp::LBFGSBSolver<Scalar> solver(opt_param);
            Scalar fx = 0.0;
            try {
                solver.minimize(obj, x, fx, lb, ub);
            } catch (...) {}

            if (std::isfinite(best_fx) && (!std::isfinite(fx) || best_fx < fx)) {
                x = best_x;
            }
            for (size_t k = 0; k < K; ++k) {
                result.network.bridges[k].branch_lengths[0] = std::exp(x(3 * k + 0));
                result.network.bridges[k].branch_lengths[1] = std::exp(x(3 * k + 1));
                Scalar w2 = 1.0 / (1.0 + std::exp(-x(3 * k + 2)));
                result.network.bridges[k].weights = {1.0 - w2, w2, 0.0};
            }
            result.mg94_params.beta = std::exp(x(3 * K));
        }

        const GeneticCode& gcode = *(aln.code ? aln.code : GeneticCode::universal());
        MG94Matrix mg94;
        mg94.update(result.mg94_params, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, gcode);
        Scalar conv = 3.0 / std::max(mg94.scale_factor, Scalar(1e-12));
        result.ohmic_log_l = WheatstoneLikelihood::compute_mg94_log_likelihood(
            result.network, aln, mg94, conv, &leaf_map
        );
        // Ensure codon Ohmic network is at least as good as the nested single-tree special case (w2 = 0)
        if (result.ohmic_log_l < result.single_tree_log_l) {
            result.network.bridges = init_bridges;
            for (auto& wb : result.network.bridges) {
                wb.weights = {1.0, 0.0, 0.0};
            }
            result.mg94_params = init_mg94_params;
            mg94.update(result.mg94_params, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, gcode);
            conv = 3.0 / std::max(mg94.scale_factor, Scalar(1e-12));
            result.ohmic_log_l = WheatstoneLikelihood::compute_mg94_log_likelihood(
                result.network, aln, mg94, conv, &leaf_map
            );
        }

        size_t n_obs = aln.num_codons * aln.num_taxa;
        size_t n_br = (aln.num_taxa >= 3) ? (2 * aln.num_taxa - 3) : (aln.num_taxa == 2 ? 1 : 0);
        size_t k_single = 6 + n_br;
        size_t k_active_bridges = 0;
        for (const auto& wb : result.network.bridges) {
            if (wb.weights[1] > 1e-4) k_active_bridges++;
        }
        size_t params_per_active = (settings.optimize_bridge_weights ? 1 : 0) + (settings.optimize_branch_lengths ? 1 : 0);
        size_t k_plus = k_single + k_active_bridges * params_per_active;
        size_t k_ohmic = k_plus;

        result.single_tree_aicc = compute_aicc(result.single_tree_log_l, k_single, n_obs);
        result.ohmic_aicc = compute_aicc(result.ohmic_log_l, k_ohmic, n_obs);
        result.delta_log_l = result.ohmic_log_l - result.single_tree_log_l;
        result.delta_aicc = result.single_tree_aicc - result.ohmic_aicc;

        // Compute per-site log-likelihood profile (Ohmic vs Single-Tree)
        std::vector<Scalar> pat_ohm, pat_single;
        WheatstoneLikelihood::compute_mg94_log_likelihood(result.network, aln, mg94, conv, &leaf_map, &pat_ohm);
        OhmicNetwork single_net = result.network;
        for (auto& wb : single_net.bridges) wb.weights = {1.0, 0.0, 0.0};
        WheatstoneLikelihood::compute_mg94_log_likelihood(single_net, aln, mg94, conv, &leaf_map, &pat_single);

        size_t S_sites = aln.site_to_pattern.size();
        result.site_single_tree_log_l.resize(S_sites, 0.0);
        result.site_ohmic_log_l.resize(S_sites, 0.0);
        result.site_delta_log_l.resize(S_sites, 0.0);
        for (size_t s = 0; s < S_sites; ++s) {
            size_t p = aln.site_to_pattern[s];
            result.site_single_tree_log_l[s] = pat_single[p];
            result.site_ohmic_log_l[s] = pat_ohm[p];
            result.site_delta_log_l[s] = pat_ohm[p] - pat_single[p];
        }
    }
};

} // namespace hyphy::analyses
