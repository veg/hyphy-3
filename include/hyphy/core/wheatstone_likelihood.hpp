#pragma once

#include "hyphy/core/ohmic_network.hpp"
#include "hyphy/core/likelihood.hpp"

namespace hyphy::core {

class WheatstoneLikelihood {
public:
    struct WheatstoneInsideOutsideResult {
        std::vector<Vector> D;                        // Downward subtree likelihoods [num_nodes]
        std::vector<Vector> V;                        // Upward parent-sibling context [num_nodes]
        std::vector<std::array<Vector, 3>> Y_bridge;  // Cached M_{a_r} .* M_{b_r} [num_bridges][3]
        std::vector<std::array<Vector, 3>> V_bridge;  // Adjoint context for bridge r [num_bridges][3]
        std::vector<std::array<Scalar, 3>> L_bridge;  // Resolution likelihoods L_{p,k,r} [num_bridges][3]
        Scalar likelihood = 0.0;
        Scalar log_likelihood = 0.0;
    };

    // Single-pass GTR log-likelihood on an OhmicNetwork
    static Scalar compute_gtr_log_likelihood(
        const OhmicNetwork& net,
        const Alignment& aln,
        const GTRMatrix& gtr_model,
        Scalar branch_scale = 1.0,
        const std::vector<size_t>* custom_leaf_to_taxon = nullptr,
        std::vector<Scalar>* out_pattern_log_l = nullptr
    ) {
        const Tree& tree = net.collapsed_tree;
        size_t num_nodes = tree.num_nodes();
        size_t num_bridges = net.bridges.size();
        size_t num_patterns = aln.patterns.size();
        if (out_pattern_log_l) out_pattern_log_l->assign(num_patterns, 0.0);

        std::vector<Matrix4> P_branches(num_nodes, Matrix4::Identity());
        for (const auto& node : tree.nodes) {
            if (node.id != tree.root_id) {
                P_branches[node.id] = gtr_model.transition_matrix(node.branch_length * branch_scale);
            }
        }

        std::vector<std::array<Matrix4, 3>> P_bridges(num_bridges);
        for (size_t k = 0; k < num_bridges; ++k) {
            for (int r = 0; r < 3; ++r) {
                if (net.bridges[k].weights[r] > 0.0 || r == 0) {
                    P_bridges[k][r] = gtr_model.transition_matrix(net.bridges[k].branch_lengths[r] * branch_scale);
                } else {
                    P_bridges[k][r] = Matrix4::Identity();
                }
            }
        }

        std::vector<size_t> local_map;
        const std::vector<size_t>& leaf_to_taxon = custom_leaf_to_taxon
            ? *custom_leaf_to_taxon
            : (local_map = LikelihoodEngine::build_leaf_to_taxon_map(tree, aln));

        const double SCALER_THRESH = 1e-150;
        const double SCALER_UP = 1e150;
        const double LOG_SCALER = std::log(SCALER_UP);

        std::vector<Scalar> pattern_ll(num_patterns, 0.0);
        int n_threads = LikelihoodEngine::optimal_omp_threads(num_patterns, 32);
        (void)n_threads;

        #pragma omp parallel num_threads(n_threads)
        {
            std::vector<Vector4> node_L(num_nodes, Vector4::Ones());
            std::vector<double> node_log_scale(num_nodes, 0.0);

            #pragma omp for schedule(static)
            for (size_t p = 0; p < num_patterns; ++p) {
                const auto& pattern = aln.patterns[p];

                for (int32_t nid : tree.post_order) {
                    const auto& node = tree.nodes[nid];
                    if (node.is_leaf) {
                        size_t t_idx = leaf_to_taxon[nid];
                        LikelihoodEngine::init_leaf_likelihood(pattern, t_idx, 4, node_L[nid]);
                        node_log_scale[nid] = 0.0;
                    } else {
                        int32_t b_idx = (static_cast<size_t>(nid) < net.node_to_bridge_idx.size())
                            ? net.node_to_bridge_idx[nid] : -1;

                        double child_scale_sum = 0.0;
                        int boost_count = 0;
                        if (b_idx >= 0) {
                            const auto& wb = net.bridges[static_cast<size_t>(b_idx)];
                            int32_t id_A = wb.children[0];
                            int32_t id_B = wb.children[1];
                            int32_t id_C = wb.children[2];

                            Vector4 M_A = P_branches[id_A] * node_L[id_A];
                            Vector4 M_B = P_branches[id_B] * node_L[id_B];
                            Vector4 M_C = P_branches[id_C] * node_L[id_C];
                            child_scale_sum = node_log_scale[id_A] + node_log_scale[id_B] + node_log_scale[id_C];

                            Vector4 D_ohm = Vector4::Zero();
                            if (wb.weights[0] > 0.0) {
                                Vector4 Y1 = M_A.cwiseProduct(M_B);
                                Vector4 D1 = (P_bridges[b_idx][0] * Y1).cwiseProduct(M_C);
                                D_ohm.noalias() += wb.weights[0] * D1;
                            }
                            if (wb.weights[1] > 0.0) {
                                Vector4 Y2 = M_A.cwiseProduct(M_C);
                                Vector4 D2 = (P_bridges[b_idx][1] * Y2).cwiseProduct(M_B);
                                D_ohm.noalias() += wb.weights[1] * D2;
                            }
                            if (wb.weights[2] > 0.0) {
                                Vector4 Y3 = M_B.cwiseProduct(M_C);
                                Vector4 D3 = (P_bridges[b_idx][2] * Y3).cwiseProduct(M_A);
                                D_ohm.noalias() += wb.weights[2] * D3;
                            }
                            node_L[nid] = D_ohm;
                        } else {
                            node_L[nid].setOnes();
                            for (int32_t cid : node.children) {
                                node_L[nid].array() *= (P_branches[cid] * node_L[cid]).array();
                                child_scale_sum += node_log_scale[cid];
                                double cur_max = node_L[nid].maxCoeff();
                                while (cur_max < SCALER_THRESH && cur_max > 0.0) {
                                    node_L[nid] *= SCALER_UP;
                                    cur_max *= SCALER_UP;
                                    boost_count++;
                                }
                            }
                        }

                        double max_val = node_L[nid].maxCoeff();
                        while (max_val < SCALER_THRESH && max_val > 0.0) {
                            node_L[nid] *= SCALER_UP;
                            max_val *= SCALER_UP;
                            boost_count++;
                        }
                        node_log_scale[nid] = child_scale_sum - boost_count * LOG_SCALER;
                    }
                }

                Scalar pattern_likelihood = gtr_model.pi.dot(node_L[tree.root_id]);
                Scalar plog = (pattern_likelihood > 0.0)
                    ? (std::log(pattern_likelihood) + node_log_scale[tree.root_id])
                    : (-1e20);
                if (out_pattern_log_l) (*out_pattern_log_l)[p] = plog;
                pattern_ll[p] = pattern.weight * plog;
            }
        }

        return LikelihoodEngine::neumaier_sum(pattern_ll);
    }

    // Single-pass MG94 codon log-likelihood on an OhmicNetwork
    static Scalar compute_mg94_log_likelihood(
        const OhmicNetwork& net,
        const Alignment& aln,
        const MG94Matrix& mg94_model,
        Scalar branch_scale = 1.0,
        const std::vector<size_t>* custom_leaf_to_taxon = nullptr,
        std::vector<Scalar>* out_pattern_log_l = nullptr
    ) {
        const Tree& tree = net.collapsed_tree;
        size_t num_nodes = tree.num_nodes();
        size_t num_bridges = net.bridges.size();
        size_t num_patterns = aln.patterns.size();
        if (out_pattern_log_l) out_pattern_log_l->assign(num_patterns, 0.0);
        int S = static_cast<int>(mg94_model.pi.size());

        std::vector<Matrix> P_branches(num_nodes, Matrix::Identity(S, S));
        for (const auto& node : tree.nodes) {
            if (node.id != tree.root_id) {
                P_branches[node.id] = mg94_model.transition_matrix(node.branch_length * branch_scale);
            }
        }

        std::vector<std::array<Matrix, 3>> P_bridges(num_bridges);
        for (size_t k = 0; k < num_bridges; ++k) {
            for (int r = 0; r < 3; ++r) {
                if (net.bridges[k].weights[r] > 0.0 || r == 0) {
                    P_bridges[k][r] = mg94_model.transition_matrix(net.bridges[k].branch_lengths[r] * branch_scale);
                } else {
                    P_bridges[k][r] = Matrix::Identity(S, S);
                }
            }
        }

        std::vector<size_t> local_map;
        const std::vector<size_t>& leaf_to_taxon = custom_leaf_to_taxon
            ? *custom_leaf_to_taxon
            : (local_map = LikelihoodEngine::build_leaf_to_taxon_map(tree, aln));

        const double SCALER_THRESH = 1e-150;
        const double SCALER_UP = 1e150;
        const double LOG_SCALER = std::log(SCALER_UP);

        std::vector<Scalar> pattern_ll(num_patterns, 0.0);
        int n_threads = LikelihoodEngine::optimal_omp_threads(num_patterns, 16);
        (void)n_threads;

        #pragma omp parallel num_threads(n_threads)
        {
            std::vector<Vector> node_L(num_nodes, Vector::Ones(S));
            std::vector<double> node_log_scale(num_nodes, 0.0);
            Vector M_A(S), M_B(S), M_C(S), D_ohm(S), Y_buf(S), D_buf(S);

            #pragma omp for schedule(static)
            for (size_t p = 0; p < num_patterns; ++p) {
                const auto& pattern = aln.patterns[p];

                auto eval_child_vec = [&](int32_t cid, Vector& out_vec, double& out_scale) {
                    if (tree.nodes[cid].is_leaf) {
                        LikelihoodEngine::compute_leaf_P_D_single(
                            P_branches[cid], pattern, leaf_to_taxon[cid], S, out_vec
                        );
                        out_scale = 0.0;
                    } else {
                        out_vec.noalias() = P_branches[cid] * node_L[cid];
                        out_scale = node_log_scale[cid];
                    }
                };

                for (int32_t nid : tree.post_order) {
                    const auto& node = tree.nodes[nid];
                    if (node.is_leaf) {
                        if (nid == tree.root_id) {
                            size_t t_idx = leaf_to_taxon[nid];
                            LikelihoodEngine::init_leaf_likelihood(pattern, t_idx, S, node_L[nid]);
                            node_log_scale[nid] = 0.0;
                        }
                    } else {
                        int32_t b_idx = (static_cast<size_t>(nid) < net.node_to_bridge_idx.size())
                            ? net.node_to_bridge_idx[nid] : -1;

                        double child_scale_sum = 0.0;
                        int boost_count = 0;
                        if (b_idx >= 0) {
                            const auto& wb = net.bridges[static_cast<size_t>(b_idx)];
                            int32_t id_A = wb.children[0];
                            int32_t id_B = wb.children[1];
                            int32_t id_C = wb.children[2];

                            double scA = 0.0, scB = 0.0, scC = 0.0;
                            eval_child_vec(id_A, M_A, scA);
                            eval_child_vec(id_B, M_B, scB);
                            eval_child_vec(id_C, M_C, scC);
                            child_scale_sum = scA + scB + scC;

                            D_ohm.setZero();
                            if (wb.weights[0] > 0.0) {
                                Y_buf.noalias() = M_A.cwiseProduct(M_B);
                                D_buf.noalias() = (P_bridges[b_idx][0] * Y_buf).cwiseProduct(M_C);
                                D_ohm.noalias() += wb.weights[0] * D_buf;
                            }
                            if (wb.weights[1] > 0.0) {
                                Y_buf.noalias() = M_A.cwiseProduct(M_C);
                                D_buf.noalias() = (P_bridges[b_idx][1] * Y_buf).cwiseProduct(M_B);
                                D_ohm.noalias() += wb.weights[1] * D_buf;
                            }
                            if (wb.weights[2] > 0.0) {
                                Y_buf.noalias() = M_B.cwiseProduct(M_C);
                                D_buf.noalias() = (P_bridges[b_idx][2] * Y_buf).cwiseProduct(M_A);
                                D_ohm.noalias() += wb.weights[2] * D_buf;
                            }
                            node_L[nid] = D_ohm;
                        } else {
                            node_L[nid].setOnes();
                            for (int32_t cid : node.children) {
                                double sc_c = 0.0;
                                eval_child_vec(cid, D_buf, sc_c);
                                node_L[nid].array() *= D_buf.array();
                                child_scale_sum += sc_c;
                                double cur_max = node_L[nid].maxCoeff();
                                while (cur_max < SCALER_THRESH && cur_max > 0.0) {
                                    node_L[nid] *= SCALER_UP;
                                    cur_max *= SCALER_UP;
                                    boost_count++;
                                }
                            }
                        }

                        double max_val = node_L[nid].maxCoeff();
                        while (max_val < SCALER_THRESH && max_val > 0.0) {
                            node_L[nid] *= SCALER_UP;
                            max_val *= SCALER_UP;
                            boost_count++;
                        }
                        node_log_scale[nid] = child_scale_sum - boost_count * LOG_SCALER;
                    }
                }

                Scalar pattern_likelihood = mg94_model.pi.dot(node_L[tree.root_id]);
                Scalar plog = (pattern_likelihood > 0.0)
                    ? (std::log(pattern_likelihood) + node_log_scale[tree.root_id])
                    : (-1e20);
                if (out_pattern_log_l) (*out_pattern_log_l)[p] = plog;
                pattern_ll[p] = pattern.weight * plog;
            }
        }

        return LikelihoodEngine::neumaier_sum(pattern_ll);
    }

    // Reusable workspace for zero-allocation Wheatstone Inside-Outside traversals
    struct WheatstoneWorkspace {
        std::vector<Vector> D;
        std::vector<Vector> V;
        std::vector<Vector> P_D;
        std::vector<Vector> U;
        std::vector<int> boost_counts;
        std::vector<double> node_log_scale;
        std::vector<Vector> pref;
        std::vector<Vector> suff;
        std::vector<int> pref_boost;
        std::vector<int> suff_boost;
        std::vector<std::array<Vector, 3>> Y_bridge;
        std::vector<std::array<Vector, 3>> V_bridge;
        std::vector<std::array<Vector, 3>> PY_bridge;
        std::vector<std::array<Vector, 3>> D_bridge_raw;
        std::vector<std::array<Scalar, 3>> L_bridge;
        Vector U_tilde, U_MC, U_MB, U_MA, Z1, Z2, Z3, v_msg;
        Scalar likelihood = 0.0;
        Scalar log_likelihood = 0.0;

        void init(size_t num_nodes, size_t num_bridges, int S) {
            if (D.size() != num_nodes || (num_nodes > 0 && D[0].size() != S)
                || Y_bridge.size() != num_bridges
                || (num_bridges > 0 && Y_bridge[0][0].size() != S)) {
                D.assign(num_nodes, Vector::Zero(S));
                V.assign(num_nodes, Vector::Zero(S));
                P_D.assign(num_nodes, Vector::Zero(S));
                U.assign(num_nodes, Vector::Zero(S));
                boost_counts.assign(num_nodes, 0);
                node_log_scale.assign(num_nodes, 0.0);
                Y_bridge.resize(num_bridges);
                V_bridge.resize(num_bridges);
                PY_bridge.resize(num_bridges);
                D_bridge_raw.resize(num_bridges);
                for (size_t k = 0; k < num_bridges; ++k) {
                    for (int r = 0; r < 3; ++r) {
                        Y_bridge[k][r] = Vector::Zero(S);
                        V_bridge[k][r] = Vector::Zero(S);
                        PY_bridge[k][r] = Vector::Zero(S);
                        D_bridge_raw[k][r] = Vector::Zero(S);
                    }
                }
                L_bridge.assign(num_bridges, {0.0, 0.0, 0.0});
                U_tilde.resize(S);
                U_MC.resize(S);
                U_MB.resize(S);
                U_MA.resize(S);
                Z1.resize(S);
                Z2.resize(S);
                Z3.resize(S);
                v_msg.resize(S);
            } else {
                for (size_t k = 0; k < num_bridges; ++k) {
                    L_bridge[k] = {0.0, 0.0, 0.0};
                }
            }
        }
    };

    // Exact 2-pass Inside-Outside traversal into a reusable WheatstoneWorkspace
    static void compute_inside_outside_in_place(
        const OhmicNetwork& net,
        const SitePattern& pattern,
        const std::vector<size_t>& leaf_to_taxon,
        const std::vector<Matrix>& P_branches,                 // [num_nodes]
        const std::vector<std::array<Matrix, 3>>& P_bridges,   // [num_bridges][3]
        const Vector& pi,
        int S,
        WheatstoneWorkspace& ws
    ) {
        const Tree& tree = net.collapsed_tree;
        size_t num_nodes = tree.num_nodes();
        size_t num_bridges = net.bridges.size();
        ws.init(num_nodes, num_bridges, S);

        const double SCALER_THRESH = 1e-150;
        const double SCALER_UP = 1e150;
        const double SCALER_DOWN = 1e-150;
        const double LOG_SCALER = 345.38776394910684;

        auto eval_child_P_D = [&](int32_t cid) {
            if (tree.nodes[cid].is_leaf) {
                LikelihoodEngine::compute_leaf_P_D_single(
                    P_branches[cid], pattern, leaf_to_taxon[cid], S, ws.P_D[cid]
                );
            } else {
                ws.P_D[cid].noalias() = P_branches[cid] * ws.D[cid];
            }
        };

        // 1. Post-order (bottom-up) Inside pass
        for (int32_t nid : tree.post_order) {
            const auto& node = tree.nodes[nid];
            if (node.is_leaf) {
                size_t t_idx = leaf_to_taxon[nid];
                LikelihoodEngine::init_leaf_likelihood(pattern, t_idx, S, ws.D[nid]);
                ws.node_log_scale[nid] = 0.0;
                ws.boost_counts[nid] = 0;
            } else {
                int32_t b_idx = (static_cast<size_t>(nid) < net.node_to_bridge_idx.size())
                    ? net.node_to_bridge_idx[nid] : -1;

                double child_scale_sum = 0.0;
                int boost_count = 0;
                if (b_idx >= 0) {
                    size_t k = static_cast<size_t>(b_idx);
                    const auto& wb = net.bridges[k];
                    int32_t id_A = wb.children[0];
                    int32_t id_B = wb.children[1];
                    int32_t id_C = wb.children[2];

                    eval_child_P_D(id_A);
                    eval_child_P_D(id_B);
                    eval_child_P_D(id_C);
                    child_scale_sum = ws.node_log_scale[id_A] + ws.node_log_scale[id_B] + ws.node_log_scale[id_C];

                    // Resolution 1: (A, B) | C
                    ws.Y_bridge[k][0].noalias() = ws.P_D[id_A].cwiseProduct(ws.P_D[id_B]);
                    ws.PY_bridge[k][0].noalias() = P_bridges[k][0] * ws.Y_bridge[k][0];
                    ws.D_bridge_raw[k][0].noalias() = ws.PY_bridge[k][0].cwiseProduct(ws.P_D[id_C]);

                    // Resolution 2: (A, C) | B
                    ws.Y_bridge[k][1].noalias() = ws.P_D[id_A].cwiseProduct(ws.P_D[id_C]);
                    ws.PY_bridge[k][1].noalias() = P_bridges[k][1] * ws.Y_bridge[k][1];
                    ws.D_bridge_raw[k][1].noalias() = ws.PY_bridge[k][1].cwiseProduct(ws.P_D[id_B]);

                    // Resolution 3: (B, C) | A
                    ws.Y_bridge[k][2].noalias() = ws.P_D[id_B].cwiseProduct(ws.P_D[id_C]);
                    ws.PY_bridge[k][2].noalias() = P_bridges[k][2] * ws.Y_bridge[k][2];
                    ws.D_bridge_raw[k][2].noalias() = ws.PY_bridge[k][2].cwiseProduct(ws.P_D[id_A]);

                    ws.D[nid].noalias() = wb.weights[0] * ws.D_bridge_raw[k][0]
                                        + wb.weights[1] * ws.D_bridge_raw[k][1]
                                        + wb.weights[2] * ws.D_bridge_raw[k][2];
                } else {
                    ws.D[nid].setOnes();
                    for (int32_t cid : node.children) {
                        eval_child_P_D(cid);
                        ws.D[nid].array() *= ws.P_D[cid].array();
                        child_scale_sum += ws.node_log_scale[cid];
                        double cur_max = ws.D[nid].maxCoeff();
                        while (cur_max < SCALER_THRESH && cur_max > 0.0) {
                            ws.D[nid] *= SCALER_UP;
                            cur_max *= SCALER_UP;
                            boost_count++;
                        }
                    }
                }

                double max_val = ws.D[nid].maxCoeff();
                while (max_val < SCALER_THRESH && max_val > 0.0) {
                    ws.D[nid] *= SCALER_UP;
                    max_val *= SCALER_UP;
                    boost_count++;
                }
                ws.boost_counts[nid] = boost_count;
                ws.node_log_scale[nid] = child_scale_sum - boost_count * LOG_SCALER;
            }
        }

        ws.likelihood = ws.D[tree.root_id].dot(pi);
        if (ws.likelihood > 0.0) {
            ws.log_likelihood = std::log(ws.likelihood) + ws.node_log_scale[tree.root_id];
        } else {
            ws.log_likelihood = -1e20;
        }

        // 2. Pre-order (top-down) Outside pass
        ws.U[tree.root_id] = pi;

        for (auto it = tree.post_order.rbegin(); it != tree.post_order.rend(); ++it) {
            int32_t uid = *it;
            const auto& node = tree.nodes[uid];
            if (node.is_leaf) continue;

            int32_t b_idx = (static_cast<size_t>(uid) < net.node_to_bridge_idx.size())
                ? net.node_to_bridge_idx[uid] : -1;

            if (b_idx >= 0) {
                size_t k = static_cast<size_t>(b_idx);
                const auto& wb = net.bridges[k];
                int32_t id_A = wb.children[0];
                int32_t id_B = wb.children[1];
                int32_t id_C = wb.children[2];

                ws.U_tilde = ws.U[uid];
                for (int b = 0; b < ws.boost_counts[uid]; ++b) {
                    ws.U_tilde *= SCALER_UP;
                }

                // Resolution-specific pattern likelihoods L_{p,k,r} = \tilde{U}_u^T D_u^{(r), raw}
                for (int r = 0; r < 3; ++r) {
                    ws.L_bridge[k][r] = ws.U_tilde.dot(ws.D_bridge_raw[k][r]);
                }

                // Pre-bridge upward context vectors V_{k,r}^{bridge} = w_{k,r} (\tilde{U}_u .* M_{c_r})
                ws.U_MC.noalias() = ws.U_tilde.cwiseProduct(ws.P_D[id_C]);
                ws.U_MB.noalias() = ws.U_tilde.cwiseProduct(ws.P_D[id_B]);
                ws.U_MA.noalias() = ws.U_tilde.cwiseProduct(ws.P_D[id_A]);

                ws.V_bridge[k][0].noalias() = wb.weights[0] * ws.U_MC;
                ws.V_bridge[k][1].noalias() = wb.weights[1] * ws.U_MB;
                ws.V_bridge[k][2].noalias() = wb.weights[2] * ws.U_MA;

                // Pull back across bridge transition matrices P_{k,r}^T
                ws.Z1.noalias() = P_bridges[k][0].transpose() * ws.U_MC;
                ws.Z2.noalias() = P_bridges[k][1].transpose() * ws.U_MB;
                ws.Z3.noalias() = P_bridges[k][2].transpose() * ws.U_MA;

                // Exact superposed top-down context vectors V_A, V_B, V_C (Section 3.5.3)
                ws.V[id_A].noalias() = wb.weights[0] * ws.Z1.cwiseProduct(ws.P_D[id_B])
                                     + wb.weights[1] * ws.Z2.cwiseProduct(ws.P_D[id_C])
                                     + wb.weights[2] * ws.U_tilde.cwiseProduct(ws.PY_bridge[k][2]);

                ws.V[id_B].noalias() = wb.weights[0] * ws.Z1.cwiseProduct(ws.P_D[id_A])
                                     + wb.weights[1] * ws.U_tilde.cwiseProduct(ws.PY_bridge[k][1])
                                     + wb.weights[2] * ws.Z3.cwiseProduct(ws.P_D[id_C]);

                ws.V[id_C].noalias() = wb.weights[0] * ws.U_tilde.cwiseProduct(ws.PY_bridge[k][0])
                                     + wb.weights[1] * ws.Z2.cwiseProduct(ws.P_D[id_A])
                                     + wb.weights[2] * ws.Z3.cwiseProduct(ws.P_D[id_B]);

                if (!tree.nodes[id_A].is_leaf) ws.U[id_A].noalias() = P_branches[id_A].transpose() * ws.V[id_A];
                if (!tree.nodes[id_B].is_leaf) ws.U[id_B].noalias() = P_branches[id_B].transpose() * ws.V[id_B];
                if (!tree.nodes[id_C].is_leaf) ws.U[id_C].noalias() = P_branches[id_C].transpose() * ws.V[id_C];
            } else {
                size_t num_children = node.children.size();
                if (num_children == 0) continue;

                if (ws.pref.size() < num_children || (num_children > 0 && ws.pref[0].size() != S)) {
                    ws.pref.assign(num_children, Vector::Ones(S));
                    ws.suff.assign(num_children, Vector::Ones(S));
                    ws.pref_boost.assign(num_children, 0);
                    ws.suff_boost.assign(num_children, 0);
                }

                ws.pref[0].setOnes(S);
                ws.pref_boost[0] = 0;
                for (size_t i = 1; i < num_children; ++i) {
                    int32_t prev_cid = node.children[i - 1];
                    ws.pref[i] = ws.pref[i - 1].cwiseProduct(ws.P_D[prev_cid]);
                    int b_cnt = ws.pref_boost[i - 1];
                    double cur_max = ws.pref[i].maxCoeff();
                    while (cur_max < SCALER_THRESH && cur_max > 0.0) {
                        ws.pref[i] *= SCALER_UP;
                        cur_max *= SCALER_UP;
                        b_cnt++;
                    }
                    ws.pref_boost[i] = b_cnt;
                }

                ws.suff[num_children - 1].setOnes(S);
                ws.suff_boost[num_children - 1] = 0;
                for (size_t i = num_children - 1; i > 0; --i) {
                    int32_t next_cid = node.children[i];
                    ws.suff[i - 1] = ws.suff[i].cwiseProduct(ws.P_D[next_cid]);
                    int b_cnt = ws.suff_boost[i];
                    double cur_max = ws.suff[i - 1].maxCoeff();
                    while (cur_max < SCALER_THRESH && cur_max > 0.0) {
                        ws.suff[i - 1] *= SCALER_UP;
                        cur_max *= SCALER_UP;
                        b_cnt++;
                    }
                    ws.suff_boost[i - 1] = b_cnt;
                }

                int total_boost = ws.boost_counts[uid];
                for (size_t i = 0; i < num_children; ++i) {
                    int32_t vid = node.children[i];
                    ws.v_msg = ws.U[uid].cwiseProduct(ws.pref[i]).cwiseProduct(ws.suff[i]);
                    int net_boost = total_boost - ws.pref_boost[i] - ws.suff_boost[i];
                    while (net_boost > 0) {
                        ws.v_msg *= SCALER_UP;
                        net_boost--;
                    }
                    while (net_boost < 0) {
                        ws.v_msg *= SCALER_DOWN;
                        net_boost++;
                    }
                    ws.V[vid] = ws.v_msg;
                    if (!tree.nodes[vid].is_leaf) {
                        ws.U[vid].noalias() = P_branches[vid].transpose() * ws.v_msg;
                    }
                }
            }
        }
    }

    // Exact 2-pass Inside-Outside traversal through backbone + K Wheatstone bridges
    static WheatstoneInsideOutsideResult compute_inside_outside(
        const OhmicNetwork& net,
        const SitePattern& pattern,
        const std::vector<size_t>& leaf_to_taxon,
        const std::vector<Matrix>& P_branches,                 // [num_nodes]
        const std::vector<std::array<Matrix, 3>>& P_bridges,   // [num_bridges][3]
        const Vector& pi,
        int S
    ) {
        WheatstoneWorkspace ws;
        compute_inside_outside_in_place(net, pattern, leaf_to_taxon, P_branches, P_bridges, pi, S, ws);
        WheatstoneInsideOutsideResult res;
        res.D = std::move(ws.D);
        res.V = std::move(ws.V);
        res.Y_bridge = std::move(ws.Y_bridge);
        res.V_bridge = std::move(ws.V_bridge);
        res.L_bridge = std::move(ws.L_bridge);
        res.likelihood = ws.likelihood;
        res.log_likelihood = ws.log_likelihood;
        return res;
    }

    struct JointWheatstoneMG94Gradients {
        Scalar log_likelihood = 0.0;
        std::vector<Scalar> grad_branches;                      // [num_nodes]
        std::vector<std::array<Scalar, 3>> grad_bridge_lengths; // [num_bridges][3]
        std::vector<std::array<Scalar, 3>> grad_bridge_weights; // [num_bridges][3]
        Scalar grad_omega = 0.0;
        Scalar grad_theta_AC = 0.0;
        Scalar grad_theta_AT = 0.0;
        Scalar grad_theta_CG = 0.0;
        Scalar grad_theta_CT = 0.0;
        Scalar grad_theta_GT = 0.0;
    };

    // Exact joint analytical gradients for all backbone branches, bridge branches,
    // bridge weights, and global MG94 parameters via Inside-Outside + Fréchet derivatives
    static JointWheatstoneMG94Gradients compute_joint_frechet_gradients(
        const OhmicNetwork& net,
        const Alignment& aln,
        const MG94Parameters& params,
        const std::vector<size_t>* custom_leaf_to_taxon = nullptr
    ) {
        const Tree& tree = net.collapsed_tree;
        const GeneticCode& gcode = *(aln.code ? aln.code : GeneticCode::universal());
        int S = gcode.num_sense_codons;
        size_t num_nodes = tree.num_nodes();
        size_t num_bridges = net.bridges.size();
        size_t num_patterns = aln.patterns.size();

        MG94Matrix mg;
        mg.update(params, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, gcode);
        Scalar mu = std::max(mg.scale_factor, 1e-12);
        Scalar conv = 3.0 / mu;

        std::vector<Scalar> tau_branches(num_nodes, 0.0);
        std::vector<Matrix> P_branches(num_nodes, Matrix::Identity(S, S));
        std::vector<Matrix> dP_branches(num_nodes, Matrix::Zero(S, S));

        for (const auto& node : tree.nodes) {
            if (node.id != tree.root_id && (node.is_leaf || !node.children.empty())) {
                int32_t bid = node.id;
                tau_branches[bid] = node.branch_length * conv;
                P_branches[bid] = mg.transition_matrix(tau_branches[bid]);
                dP_branches[bid] = mg.Q * P_branches[bid];
            }
        }

        std::vector<std::array<Scalar, 3>> tau_bridges(num_bridges, {0.0, 0.0, 0.0});
        std::vector<std::array<Matrix, 3>> P_bridges(num_bridges);
        std::vector<std::array<Matrix, 3>> dP_bridges(num_bridges);

        for (size_t k = 0; k < num_bridges; ++k) {
            for (int r = 0; r < 3; ++r) {
                tau_bridges[k][r] = net.bridges[k].branch_lengths[r] * conv;
                P_bridges[k][r] = mg.transition_matrix(tau_bridges[k][r]);
                dP_bridges[k][r] = mg.Q * P_bridges[k][r];
            }
        }

        std::vector<size_t> local_map;
        const std::vector<size_t>& leaf_to_taxon = custom_leaf_to_taxon
            ? *custom_leaf_to_taxon
            : (local_map = LikelihoodEngine::build_leaf_to_taxon_map(tree, aln));

        std::vector<Scalar> pattern_ll(num_patterns, 0.0);
        std::vector<std::array<std::vector<Scalar>, 3>> pattern_dL_w(num_bridges);
        for (size_t k = 0; k < num_bridges; ++k) {
            for (int r = 0; r < 3; ++r) {
                pattern_dL_w[k][r].assign(num_patterns, 0.0);
            }
        }

        const int n_threads = LikelihoodEngine::optimal_omp_threads(num_patterns, 16);
        (void)n_threads;

        std::vector<std::vector<Matrix>> thr_A_branches(static_cast<size_t>(n_threads));
        std::vector<std::vector<std::array<Matrix, 3>>> thr_A_bridges(static_cast<size_t>(n_threads));

        if (num_patterns > 0) {
            #pragma omp parallel num_threads(n_threads)
            {
#ifdef _OPENMP
                const int tid = omp_get_thread_num();
#else
                const int tid = 0;
#endif
                auto& local_A_b = thr_A_branches[static_cast<size_t>(tid)];
                local_A_b.assign(num_nodes, Matrix());
                for (const auto& node : tree.nodes) {
                    if (node.id != tree.root_id && (node.is_leaf || !node.children.empty())) {
                        local_A_b[node.id] = Matrix::Zero(S, S);
                    }
                }
                auto& local_A_br = thr_A_bridges[static_cast<size_t>(tid)];
                local_A_br.resize(num_bridges);
                for (size_t k = 0; k < num_bridges; ++k) {
                    for (int r = 0; r < 3; ++r) {
                        if (net.bridges[k].weights[r] > 0.0 || r == 0) {
                            local_A_br[k][r] = Matrix::Zero(S, S);
                        }
                    }
                }

                thread_local WheatstoneWorkspace ws;
                thread_local Vector v_scaled;
                if (v_scaled.size() != S) v_scaled.resize(S);

                #pragma omp for schedule(static)
                for (size_t p = 0; p < num_patterns; ++p) {
                    const auto& pattern = aln.patterns[p];
                    compute_inside_outside_in_place(
                        net, pattern, leaf_to_taxon, P_branches, P_bridges, aln.codon_frequencies_f3x4, S, ws
                    );
                    Scalar L = ws.likelihood;
                    if (L > 0.0) {
                        pattern_ll[p] = pattern.weight * ws.log_likelihood;
                        Scalar inv_L = pattern.weight / L;

                        for (const auto& node : tree.nodes) {
                            if (node.id != tree.root_id && (node.is_leaf || !node.children.empty())) {
                                int32_t bid = node.id;
                                v_scaled.noalias() = inv_L * ws.V[bid];
                                local_A_b[bid].noalias() += v_scaled * ws.D[bid].transpose();
                            }
                        }

                        for (size_t k = 0; k < num_bridges; ++k) {
                            for (int r = 0; r < 3; ++r) {
                                pattern_dL_w[k][r][p] = inv_L * ws.L_bridge[k][r];
                                if (net.bridges[k].weights[r] > 0.0 || r == 0) {
                                    v_scaled.noalias() = inv_L * ws.V_bridge[k][r];
                                    local_A_br[k][r].noalias() += v_scaled * ws.Y_bridge[k][r].transpose();
                                }
                            }
                        }
                    }
                }
            }
        }

        Scalar total_log_l = LikelihoodEngine::neumaier_sum(pattern_ll);
        std::vector<Scalar> dL_dtau_branches(num_nodes, 0.0);
        std::vector<Matrix> A_branches(num_nodes, Matrix::Zero(S, S));
        for (const auto& node : tree.nodes) {
            if (node.id != tree.root_id && (node.is_leaf || !node.children.empty())) {
                int32_t bid = node.id;
                for (int t = 0; t < n_threads; ++t) {
                    if (static_cast<size_t>(bid) < thr_A_branches[t].size() && thr_A_branches[t][bid].size() > 0) {
                        A_branches[bid].noalias() += thr_A_branches[t][bid];
                    }
                }
                dL_dtau_branches[bid] = LikelihoodEngine::neumaier_frobenius_dot(dP_branches[bid], A_branches[bid]);
            }
        }

        std::vector<std::array<Scalar, 3>> dL_dtau_bridges(num_bridges, {0.0, 0.0, 0.0});
        std::vector<std::array<Scalar, 3>> dL_dw_bridges(num_bridges, {0.0, 0.0, 0.0});
        std::vector<std::array<Matrix, 3>> A_bridges(num_bridges);
        for (size_t k = 0; k < num_bridges; ++k) {
            for (int r = 0; r < 3; ++r) {
                dL_dw_bridges[k][r] = LikelihoodEngine::neumaier_sum(pattern_dL_w[k][r]);
                A_bridges[k][r] = Matrix::Zero(S, S);
                for (int t = 0; t < n_threads; ++t) {
                    if (k < thr_A_bridges[t].size() && thr_A_bridges[t][k][r].size() > 0) {
                        A_bridges[k][r].noalias() += thr_A_bridges[t][k][r];
                    }
                }
                dL_dtau_bridges[k][r] = LikelihoodEngine::neumaier_frobenius_dot(dP_bridges[k][r], A_bridges[k][r]);
            }
        }

        // Spectral Loewner matrix accumulation across BOTH backbone branches and bridge branches
        Matrix H = Matrix::Zero(S, S);
        Scalar sum_tau_dL_dtau = 0.0;
        Matrix E_loewner(S, S);
        Matrix A_tilde(S, S);

        auto accumulate_loewner = [&](Scalar tb, Scalar dL_dt, const Matrix& A_mat) {
            sum_tau_dL_dtau += tb * dL_dt;
            A_tilde.noalias() = mg.U_pi.transpose() * A_mat * mg.V_pi.transpose();
            LikelihoodEngine::compute_symmetric_loewner(mg.eigenvalues, tb, E_loewner);
            H.noalias() += A_tilde.cwiseProduct(E_loewner);
        };

        for (const auto& node : tree.nodes) {
            if (node.id != tree.root_id && (node.is_leaf || !node.children.empty())) {
                int32_t bid = node.id;
                accumulate_loewner(tau_branches[bid], dL_dtau_branches[bid], A_branches[bid]);
            }
        }

        for (size_t k = 0; k < num_bridges; ++k) {
            for (int r = 0; r < 3; ++r) {
                if (net.bridges[k].weights[r] > 0.0) {
                    accumulate_loewner(tau_bridges[k][r], dL_dtau_bridges[k][r], A_bridges[k][r]);
                }
            }
        }

        // Single back-projection W = V_pi^T H U_pi^T + single sparse 1-step dQ trace pass
        const Matrix W = mg.V_pi.transpose() * H * mg.U_pi.transpose();
        const Scalar r_nuc[4][4] = {
            {0.0, params.theta_AC, 1.0, params.theta_AT},
            {params.theta_AC, 0.0, params.theta_CG, params.theta_CT},
            {1.0, params.theta_CG, 0.0, params.theta_GT},
            {params.theta_AT, params.theta_CT, params.theta_GT, 0.0}
        };
        auto pair_to_theta_idx = [](int u, int v) -> int {
            const int lo = std::min(u, v);
            const int hi = std::max(u, v);
            if (lo == 0 && hi == 1) return 0; // AC
            if (lo == 0 && hi == 3) return 1; // AT
            if (lo == 1 && hi == 2) return 2; // CG
            if (lo == 1 && hi == 3) return 3; // CT
            if (lo == 2 && hi == 3) return 4; // GT
            return -1;                        // AG (reference = 1.0)
        };

        Scalar part1_omega = 0.0, dmu_omega = 0.0;
        std::array<Scalar, 5> part1_theta{0.0, 0.0, 0.0, 0.0, 0.0};
        std::array<Scalar, 5> dmu_theta{0.0, 0.0, 0.0, 0.0, 0.0};

        for (int i = 0; i < S; ++i) {
            const Scalar w_ii = W(i, i);
            const Scalar pi_i = mg.pi(i);
            for (int j = 0; j < S; ++j) {
                if (i == j) continue;
                const auto& diff = gcode.diff_matrix[i][j];
                if (diff.num_diffs != 1) continue;

                const int from = diff.diff_from[0];
                const int to = diff.diff_to[0];
                const Scalar target_nuc_freq = aln.pos_nuc_frequencies(diff.diff_pos[0], to);
                const Scalar dw = W(i, j) - w_ii;

                if (!diff.synonymous) {
                    const Scalar dq_omega = r_nuc[from][to] * target_nuc_freq;
                    part1_omega += dq_omega * dw;
                    dmu_omega += pi_i * dq_omega;
                }

                const int th_idx = pair_to_theta_idx(from, to);
                if (th_idx >= 0) {
                    const Scalar dq_th = (diff.synonymous ? params.alpha : params.beta) * target_nuc_freq;
                    part1_theta[th_idx] += dq_th * dw;
                    dmu_theta[th_idx] += pi_i * dq_th;
                }
            }
        }

        JointWheatstoneMG94Gradients res;
        res.log_likelihood = total_log_l;
        res.grad_branches.assign(num_nodes, 0.0);
        for (const auto& node : tree.nodes) {
            if (node.id != tree.root_id && (node.is_leaf || !node.children.empty())) {
                res.grad_branches[node.id] = conv * dL_dtau_branches[node.id];
            }
        }

        res.grad_bridge_lengths.resize(num_bridges, {0.0, 0.0, 0.0});
        res.grad_bridge_weights = dL_dw_bridges;
        for (size_t k = 0; k < num_bridges; ++k) {
            for (int r = 0; r < 3; ++r) {
                res.grad_bridge_lengths[k][r] = conv * dL_dtau_bridges[k][r];
            }
            // Also populate grad_branches[bridge_node_id] with primary bridge gradient
            // when bridge_node_id was collapsed or converted into a zero-branch-length root child hub
            int32_t bid = net.bridges[k].bridge_node_id;
            if (bid >= 0 && static_cast<size_t>(bid) < num_nodes) {
                if (tree.nodes[bid].children.empty() || net.bridges[k].hub_node_id == bid) {
                    res.grad_branches[bid] = res.grad_bridge_lengths[k][0];
                }
            }
        }

        res.grad_omega = part1_omega - (dmu_omega / mu) * sum_tau_dL_dtau;
        res.grad_theta_AC = part1_theta[0] - (dmu_theta[0] / mu) * sum_tau_dL_dtau;
        res.grad_theta_AT = part1_theta[1] - (dmu_theta[1] / mu) * sum_tau_dL_dtau;
        res.grad_theta_CG = part1_theta[2] - (dmu_theta[2] / mu) * sum_tau_dL_dtau;
        res.grad_theta_CT = part1_theta[3] - (dmu_theta[3] / mu) * sum_tau_dL_dtau;
        res.grad_theta_GT = part1_theta[4] - (dmu_theta[4] / mu) * sum_tau_dL_dtau;

        return res;
    }
};

} // namespace hyphy::core
