#include "covof/NavierStokesSolver.hpp"
#include "covof/MpiComm.hpp"
#include "covof/LinearSolver.hpp"
#include "covof/Preconditioner.hpp"
#include "covof/EOS.hpp"
#include <algorithm>
#include <cctype>
#include <cmath>
#include <iostream>

namespace covof {
namespace {
    inline int parse_conv_scheme_id(const std::string& scheme) {
        std::string s = scheme;
        std::transform(s.begin(), s.end(), s.begin(),
                       [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
        if (s == "CENTERED" || s == "CENTRAL") return 0;
        if (s == "TVD_SUPERBEE" || s == "SUPERBEE" || s == "TVD") return 2;
        return 1; // UPWIND (defaut)
    }

    inline double superbee_psi(double r) {
        return std::max({0.0, std::min(2.0 * r, 1.0), std::min(r, 2.0)});
    }

    inline double conv_face_flux(int scheme_id, double flux,
                                 double phi_L, double phi_R,
                                 double q_LL, double q_L, double q_R, double q_RR,
                                 bool has_LL, bool has_RR) {
        if (scheme_id == 0) {
            return 0.5 * flux * (phi_L + phi_R);
        }
        if (scheme_id == 1) {
            return (flux >= 0.0) ? (flux * phi_L) : (flux * phi_R);
        }
        // TVD_SUPERBEE (linéarisé sur la vitesse de référence gelée)
        double dq = q_R - q_L;
        if (flux >= 0.0) {
            double psi = 0.0;
            if (has_LL && std::abs(dq) > 1.0e-14) {
                psi = superbee_psi((q_L - q_LL) / dq);
            }
            return flux * (phi_L + 0.5 * psi * (phi_R - phi_L));
        } else {
            double psi = 0.0;
            if (has_RR && std::abs(dq) > 1.0e-14) {
                psi = superbee_psi((q_RR - q_R) / dq);
            }
            return flux * (phi_R + 0.5 * psi * (phi_L - phi_R));
        }
    }

    struct VelSecondRing {
        std::vector<double> u_m1_y, u_p2_y, u_m1_x, u_p2_x;
        std::vector<double> v_m1_y, v_p2_y, v_m1_x, v_p2_x;
        bool has_left_ring = false;
        bool has_right_ring = false;
        bool has_bot_ring = false;
        bool has_top_ring = false;
    };

    void exchange_tvd_vel_second_ring(const Mesh2D& mesh, const std::vector<double>& u,
                                      const std::vector<double>& v, VelSecondRing& ring) {
        const int nx = mesh.nx_local;
        const int ny = mesh.ny_local;
        ring.has_left_ring  = (!mesh.is_boundary_left);
        ring.has_right_ring = (!mesh.is_boundary_right);
        ring.has_bot_ring   = (!mesh.is_boundary_bottom);
        ring.has_top_ring   = (!mesh.is_boundary_top);

        ring.u_m1_y.assign(static_cast<size_t>(ny + 2), 0.0);
        ring.u_p2_y.assign(static_cast<size_t>(ny + 2), 0.0);
        ring.v_m1_y.assign(static_cast<size_t>(ny + 2), 0.0);
        ring.v_p2_y.assign(static_cast<size_t>(ny + 2), 0.0);
        ring.u_m1_x.assign(static_cast<size_t>(nx + 2), 0.0);
        ring.u_p2_x.assign(static_cast<size_t>(nx + 2), 0.0);
        ring.v_m1_x.assign(static_cast<size_t>(nx + 2), 0.0);
        ring.v_p2_x.assign(static_cast<size_t>(nx + 2), 0.0);

        if (mesh.num_procs == 1) {
            if (ring.has_left_ring && nx >= 2) {
                for (int j = 0; j <= ny + 1; ++j) {
                    ring.u_m1_y[j] = u[mesh.u_idx(nx - 1, j)];
                    ring.u_p2_y[j] = u[mesh.u_idx(2, j)];
                    ring.v_m1_y[j] = v[mesh.v_idx(nx - 1, j)];
                    ring.v_p2_y[j] = v[mesh.v_idx(2, j)];
                }
            } else {
                ring.has_left_ring = false;
                ring.has_right_ring = false;
            }
            if (ring.has_bot_ring && ny >= 2) {
                for (int i = 0; i <= nx + 1; ++i) {
                    ring.u_m1_x[i] = u[mesh.u_idx(i, ny - 1)];
                    ring.u_p2_x[i] = u[mesh.u_idx(i, 2)];
                    ring.v_m1_x[i] = v[mesh.v_idx(i, ny - 1)];
                    ring.v_p2_x[i] = v[mesh.v_idx(i, 2)];
                }
            } else {
                ring.has_bot_ring = false;
                ring.has_top_ring = false;
            }
            return;
        }

        const int i_src_e = std::min(nx, 2);
        const int i_src_w = std::max(1, nx - 1);
        std::vector<double> su_r(ny + 2), su_l(ny + 2), sv_r(ny + 2), sv_l(ny + 2);
        for (int j = 0; j <= ny + 1; ++j) {
            su_r[j] = u[mesh.u_idx(i_src_w, j)];
            su_l[j] = u[mesh.u_idx(i_src_e, j)];
            sv_r[j] = v[mesh.v_idx(i_src_w, j)];
            sv_l[j] = v[mesh.v_idx(i_src_e, j)];
        }
        MPI_Sendrecv(su_r.data(), ny + 2, MPI_DOUBLE, mesh.rank_right, 811,
                     ring.u_m1_y.data(), ny + 2, MPI_DOUBLE, mesh.rank_left, 811, mesh.comm, MPI_STATUS_IGNORE);
        MPI_Sendrecv(su_l.data(), ny + 2, MPI_DOUBLE, mesh.rank_left, 812,
                     ring.u_p2_y.data(), ny + 2, MPI_DOUBLE, mesh.rank_right, 812, mesh.comm, MPI_STATUS_IGNORE);
        MPI_Sendrecv(sv_r.data(), ny + 2, MPI_DOUBLE, mesh.rank_right, 813,
                     ring.v_m1_y.data(), ny + 2, MPI_DOUBLE, mesh.rank_left, 813, mesh.comm, MPI_STATUS_IGNORE);
        MPI_Sendrecv(sv_l.data(), ny + 2, MPI_DOUBLE, mesh.rank_left, 814,
                     ring.v_p2_y.data(), ny + 2, MPI_DOUBLE, mesh.rank_right, 814, mesh.comm, MPI_STATUS_IGNORE);

        const int j_src_n = std::min(ny, 2);
        const int j_src_s = std::max(1, ny - 1);
        std::vector<double> su_t(nx + 2), su_b(nx + 2), sv_t(nx + 2), sv_b(nx + 2);
        for (int i = 0; i <= nx + 1; ++i) {
            su_t[i] = u[mesh.u_idx(i, j_src_s)];
            su_b[i] = u[mesh.u_idx(i, j_src_n)];
            sv_t[i] = v[mesh.v_idx(i, j_src_s)];
            sv_b[i] = v[mesh.v_idx(i, j_src_n)];
        }
        MPI_Sendrecv(su_t.data(), nx + 2, MPI_DOUBLE, mesh.rank_top, 815,
                     ring.u_m1_x.data(), nx + 2, MPI_DOUBLE, mesh.rank_bottom, 815, mesh.comm, MPI_STATUS_IGNORE);
        MPI_Sendrecv(su_b.data(), nx + 2, MPI_DOUBLE, mesh.rank_bottom, 816,
                     ring.u_p2_x.data(), nx + 2, MPI_DOUBLE, mesh.rank_top, 816, mesh.comm, MPI_STATUS_IGNORE);
        MPI_Sendrecv(sv_t.data(), nx + 2, MPI_DOUBLE, mesh.rank_top, 817,
                     ring.v_m1_x.data(), nx + 2, MPI_DOUBLE, mesh.rank_bottom, 817, mesh.comm, MPI_STATUS_IGNORE);
        MPI_Sendrecv(sv_b.data(), nx + 2, MPI_DOUBLE, mesh.rank_bottom, 818,
                     ring.v_p2_x.data(), nx + 2, MPI_DOUBLE, mesh.rank_top, 818, mesh.comm, MPI_STATUS_IGNORE);
    }

    inline void compute_u_conv_fluxes(const Mesh2D& mesh, const FlowFields& fields,
                                      bool is_ab2, const std::vector<double>& u_ref,
                                      const std::vector<double>& v_ref,
                                      int i, int j, double dx, double dy,
                                      double& F_E, double& F_W, double& F_N, double& F_S) {
        double u_n   = u_ref[mesh.u_idx(i, j)];
        double u_n_E = u_ref[mesh.u_idx(i + 1, j)];
        double u_n_W = u_ref[mesh.u_idx(i - 1, j)];
        double v_n_N = 0.5 * (v_ref[mesh.v_idx(i - 1, j + 1)] + v_ref[mesh.v_idx(i, j + 1)]);
        double v_n_S = 0.5 * (v_ref[mesh.v_idx(i - 1, j)] + v_ref[mesh.v_idx(i, j)]);

        if (is_ab2 && fields.has_nm1 && !fields.u_nm1.empty() && !fields.v_nm1.empty()) {
            u_n   = 2.0 * u_n   - fields.u_nm1[mesh.u_idx(i, j)];
            u_n_E = 2.0 * u_n_E - fields.u_nm1[mesh.u_idx(i + 1, j)];
            u_n_W = 2.0 * u_n_W - fields.u_nm1[mesh.u_idx(i - 1, j)];

            double v_nm1_N = 0.5 * (fields.v_nm1[mesh.v_idx(i - 1, j + 1)] + fields.v_nm1[mesh.v_idx(i, j + 1)]);
            double v_nm1_S = 0.5 * (fields.v_nm1[mesh.v_idx(i - 1, j)] + fields.v_nm1[mesh.v_idx(i, j)]);
            v_n_N = 2.0 * v_n_N - v_nm1_N;
            v_n_S = 2.0 * v_n_S - v_nm1_S;
        }

        F_E = 0.5 * (u_n + u_n_E) * dy;
        F_W = 0.5 * (u_n_W + u_n) * dy;
        F_N = v_n_N * dx;
        F_S = v_n_S * dx;
    }

    inline void compute_v_conv_fluxes(const Mesh2D& mesh, const FlowFields& fields,
                                      bool is_ab2, const std::vector<double>& u_ref,
                                      const std::vector<double>& v_ref,
                                      int i, int j, double dx, double dy,
                                      double& F_E, double& F_W, double& F_N, double& F_S) {
        double v_n   = v_ref[mesh.v_idx(i, j)];
        double v_n_N = v_ref[mesh.v_idx(i, j + 1)];
        double v_n_S = v_ref[mesh.v_idx(i, j - 1)];
        double u_n_E = 0.5 * (u_ref[mesh.u_idx(i + 1, j - 1)] + u_ref[mesh.u_idx(i + 1, j)]);
        double u_n_W = 0.5 * (u_ref[mesh.u_idx(i, j - 1)] + u_ref[mesh.u_idx(i, j)]);

        if (is_ab2 && fields.has_nm1 && !fields.u_nm1.empty() && !fields.v_nm1.empty()) {
            v_n   = 2.0 * v_n   - fields.v_nm1[mesh.v_idx(i, j)];
            v_n_N = 2.0 * v_n_N - fields.v_nm1[mesh.v_idx(i, j + 1)];
            v_n_S = 2.0 * v_n_S - fields.v_nm1[mesh.v_idx(i, j - 1)];

            double u_nm1_E = 0.5 * (fields.u_nm1[mesh.u_idx(i + 1, j - 1)] + fields.u_nm1[mesh.u_idx(i + 1, j)]);
            double u_nm1_W = 0.5 * (fields.u_nm1[mesh.u_idx(i, j - 1)] + fields.u_nm1[mesh.u_idx(i, j)]);
            u_n_E = 2.0 * u_n_E - u_nm1_E;
            u_n_W = 2.0 * u_n_W - u_nm1_W;
        }

        F_E = u_n_E * dy;
        F_W = u_n_W * dy;
        F_N = 0.5 * (v_n + v_n_N) * dx;
        F_S = 0.5 * (v_n_S + v_n) * dx;
    }
} // namespace
void NavierStokesSolver::init(const Mesh2D& m, const Config& cfg) {
    // Calcul et assignation numérique
    mesh = m;
    // Calcul et assignation numérique
    bc = cfg.bc;
    // Calcul et assignation numérique
    enable_two_phase = cfg.enable_two_phase;
    enable_convection = cfg.enable_convection;
    convective_scheme = cfg.convective_scheme;
    time_scheme = cfg.time_scheme;
    convective_linearization = cfg.convective_linearization;
    viscosity_model = cfg.viscosity_model;
    viscous_model = cfg.viscous_model;
    // Calcul et assignation numérique
    enable_energy = cfg.enable_energy;
    // Calcul et assignation numérique
    gx = cfg.gx;
    // Calcul et assignation numérique
    gy = cfg.gy;
    // Calcul et assignation numérique
    beta = cfg.beta;
    // Calcul et assignation numérique
    T_ref = cfg.T_ref;
    // Calcul et assignation numérique
    Cp = cfg.fluid1.Cp;
    // Calcul et assignation numérique
    k_thermal = cfg.fluid1.k_thermal;
    // Calcul et assignation numérique
    Ra = cfg.Ra;
    // Calcul et assignation numérique
    Pr = cfg.Pr;
    // Calcul et assignation numérique
    solver_type = cfg.solver.type;
    precond_type = cfg.solver.precond_type;
    mg_cfg = cfg.solver.multigrid;
    sediment = cfg.sediment;
    turbulence = cfg.turbulence;
    biofilm = cfg.biofilm;
    // Calcul et assignation numérique
    r_al = cfg.solver.r_al;
    adaptative_al = cfg.solver.adaptative_al;
    k_aal = cfg.solver.k_aal;
    uzawa_tol = cfg.solver.uzawa_tol;
    l0_ref = cfg.solver.l0_ref;
    t0_ref = cfg.solver.t0_ref;
    u0_ref = cfg.solver.u0_ref;
    p0_ref = cfg.solver.p0_ref;
    aal_mode = cfg.solver.aal_mode;
    sigma_surf = (cfg.enable_two_phase && cfg.enable_surface_tension) ? cfg.sigma : 0.0;
    // Calcul et assignation numérique
    uzawa_iter = cfg.solver.uzawa_iter;
    compressible = cfg.compressible;
    enable_ssp_rk3_momentum = cfg.enable_ssp_rk3_momentum;
    fluid1 = cfg.fluid1;
    fluid2 = cfg.fluid2;
    // Calcul et assignation numérique
    obstacles = cfg.obstacles;

    // Déclaration de variable typée
    int u_nx = mesh.nx_local + (mesh.is_boundary_right ? 1 : 0);
    // Calcul et assignation numérique
    n_owned_u = u_nx * mesh.ny_local;

    // Déclaration de variable typée
    int v_ny = mesh.ny_local + (mesh.is_boundary_top ? 1 : 0);
    // Calcul et assignation numérique
    n_owned_v = mesh.nx_local * v_ny;

    // Calcul et assignation numérique
    n_owned_p = mesh.nx_local * mesh.ny_local;

    // Évaluation de la condition de contrôle
    if (is_augmented_lagrangian() || is_standard_projection()) {
        // Calcul et assignation numérique
        n_owned_total = n_owned_u + n_owned_v;
    } else {
        // Calcul et assignation numérique
        n_owned_total = n_owned_u + n_owned_v + n_owned_p;
    }

    tf_scratch.allocate(mesh);
    div_cell_scratch.assign((mesh.nx_local + 2) * (mesh.ny_local + 2), 0.0);

    u_aW.assign(n_owned_u, 0.0); u_aE.assign(n_owned_u, 0.0);
    u_aS.assign(n_owned_u, 0.0); u_aN.assign(n_owned_u, 0.0); u_aP.assign(n_owned_u, 1.0);
    v_aW.assign(n_owned_v, 0.0); v_aE.assign(n_owned_v, 0.0);
    v_aS.assign(n_owned_v, 0.0); v_aN.assign(n_owned_v, 0.0); v_aP.assign(n_owned_v, 1.0);
    schur_aW.assign(n_owned_p, 0.0); schur_aE.assign(n_owned_p, 0.0);
    schur_aS.assign(n_owned_p, 0.0); schur_aN.assign(n_owned_p, 0.0); schur_aP.assign(n_owned_p, 1.0);
    pcd_aW.assign(n_owned_p, 0.0); pcd_aE.assign(n_owned_p, 0.0);
    pcd_aS.assign(n_owned_p, 0.0); pcd_aN.assign(n_owned_p, 0.0); pcd_aP.assign(n_owned_p, 1.0);
    mg_aW.assign(n_owned_p, 0.0); mg_aE.assign(n_owned_p, 0.0);
    mg_aS.assign(n_owned_p, 0.0); mg_aN.assign(n_owned_p, 0.0); mg_aP.assign(n_owned_p, 1.0);

    schur_mg.destroy();
    pcd_mg.destroy();
    u_mg.destroy();
    v_mg.destroy();
    if (is_monolithic() && (precond_type == "BT_SBP_GMG" || precond_type == "BT_PCD_GMG")) {
        schur_mg.init(mesh, mg_cfg.max_levels, mg_cfg.nu_pre, mg_cfg.nu_post,
                      mg_cfg.coarse_sweeps, mg_cfg.omega, !compressible);
        if (precond_type == "BT_PCD_GMG") {
            pcd_mg.init(mesh, mg_cfg.max_levels, mg_cfg.nu_pre, mg_cfg.nu_post,
                        mg_cfg.coarse_sweeps, mg_cfg.omega, !compressible);
        }
        u_mg.init(mesh, mg_cfg.max_levels, 1, 1, 8, mg_cfg.omega, false);
        v_mg.init(mesh, mg_cfg.max_levels, 1, 1, 8, mg_cfg.omega, false);
    }
}

void NavierStokesSolver::pack_vector(const FlowFields& fields, std::vector<double>& vec) const {
    vec.assign(n_owned_total, 0.0);

    // 1. Pack u
    int u_nx = mesh.nx_local + (mesh.is_boundary_right ? 1 : 0);
    // Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
    for (int j = 1; j <= mesh.ny_local; ++j) {
        // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
        for (int i = 1; i <= u_nx; ++i) {
            // Déclaration de variable typée
            int dof = (j - 1) * u_nx + (i - 1);
            // Calcul et assignation numérique
            vec[dof] = fields.u[mesh.u_idx(i, j)];
        }
    }

    // 2. Pack v
    int v_offset = n_owned_u;
    // Déclaration de variable typée
    int v_ny = mesh.ny_local + (mesh.is_boundary_top ? 1 : 0);
    // Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
    for (int j = 1; j <= v_ny; ++j) {
        // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
        for (int i = 1; i <= mesh.nx_local; ++i) {
            // Déclaration de variable typée
            int dof = (j - 1) * mesh.nx_local + (i - 1);
            // Calcul et assignation numérique
            vec[v_offset + dof] = fields.v[mesh.v_idx(i, j)];
        }
    }

    // 3. Pack p (si monolithique)
    if (is_monolithic()) {
        // Déclaration de variable typée
        int p_offset = n_owned_u + n_owned_v;
        // Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
        for (int j = 1; j <= mesh.ny_local; ++j) {
            // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
            for (int i = 1; i <= mesh.nx_local; ++i) {
                // Déclaration de variable typée
                int dof = (j - 1) * mesh.nx_local + (i - 1);
                // Calcul et assignation numérique
                vec[p_offset + dof] = fields.p[mesh.cell_idx(i, j)];
            }
        }
    }
}

void NavierStokesSolver::unpack_vector(const std::vector<double>& vec, FlowFields& fields, bool homogeneous) const {
    // 1. Unpack u
    int u_nx = mesh.nx_local + (mesh.is_boundary_right ? 1 : 0);
    // Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
    for (int j = 1; j <= mesh.ny_local; ++j) {
        // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
        for (int i = 1; i <= u_nx; ++i) {
            // Déclaration de variable typée
            int dof = (j - 1) * u_nx + (i - 1);
            // Calcul de la résolution géométrique de cellule
            fields.u[mesh.u_idx(i, j)] = vec[dof];
        }
    }

    // 2. Unpack v
    int v_offset = n_owned_u;
    // Déclaration de variable typée
    int v_ny = mesh.ny_local + (mesh.is_boundary_top ? 1 : 0);
    // Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
    for (int j = 1; j <= v_ny; ++j) {
        // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
        for (int i = 1; i <= mesh.nx_local; ++i) {
            // Déclaration de variable typée
            int dof = (j - 1) * mesh.nx_local + (i - 1);
            // Calcul de la résolution géométrique de cellule
            fields.v[mesh.v_idx(i, j)] = vec[v_offset + dof];
        }
    }

    // 3. Unpack p (si monolithique)
    if (is_monolithic()) {
        // Déclaration de variable typée
        int p_offset = n_owned_u + n_owned_v;
        // Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
        for (int j = 1; j <= mesh.ny_local; ++j) {
            // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
            for (int i = 1; i <= mesh.nx_local; ++i) {
                // Déclaration de variable typée
                int dof = (j - 1) * mesh.nx_local + (i - 1);
                // Calcul de la résolution géométrique de cellule
                fields.p[mesh.cell_idx(i, j)] = vec[p_offset + dof];
            }
        }
        MpiComm::sync_cell_scalar(mesh, fields.p);
    }

    // Synchronisation des mailles fantômes pour calculs ultérieurs
    MpiComm::sync_u(mesh, fields.u);
    MpiComm::sync_v(mesh, fields.v);
    MpiComm::apply_boundary_conditions(mesh, bc, fields, homogeneous);
}

void NavierStokesSolver::apply_system_matrix(const FlowFields& fields_old, double dt,
                                            const std::vector<double>& x, std::vector<double>& y) const {
    y.assign(n_owned_total, 0.0);

    FlowFields& tf = tf_scratch;
    // Calcul et assignation numérique
    unpack_vector(x, tf, true); // true = CL homogènes pour garantir la stricte linéarité de A*x

    // Déclaration de variable typée
    double dx = mesh.dx;
    // Déclaration de variable typée
    double dy = mesh.dy;
    // Déclaration de variable typée
    double dvol = dx * dy;

    // Déclaration de variable typée
    int u_nx = mesh.nx_local + (mesh.is_boundary_right ? 1 : 0);
    // Déclaration de variable typée
    int v_ny = mesh.ny_local + (mesh.is_boundary_top ? 1 : 0);

    // Précalcul de la divergence sur chaque cellule locale + halo
    std::vector<double>& div_cell = div_cell_scratch;
    std::fill(div_cell.begin(), div_cell.end(), 0.0);
    // Calcul de la résolution géométrique de cellule
    auto c_idx = [&](int i, int j) { return j * (mesh.nx_local + 2) + i; };

    // Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
    for (int j = 0; j <= mesh.ny_local; ++j) {
        // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
        for (int i = 0; i <= mesh.nx_local; ++i) {
            // Déclaration de variable typée
            double d = (tf.u[mesh.u_idx(i + 1, j)] - tf.u[mesh.u_idx(i, j)]) / dx +
                       (tf.v[mesh.v_idx(i, j + 1)] - tf.v[mesh.v_idx(i, j)]) / dy;
            // Calcul de la résolution géométrique de cellule
            div_cell[c_idx(i, j)] = d;
        }
    }

    // =========================================================================
    // 1. Équation de Quantité de Mouvement en u (Faces verticales)
    // =========================================================================
    const double alpha_time = (!enable_ssp_rk3_momentum && is_gear() && fields_old.has_nm1) ? 1.5 : 1.0;
    const bool use_conv = enable_convection && !(compressible && enable_ssp_rk3_momentum);
    const bool is_mono = is_monolithic();
    const bool is_al = is_augmented_lagrangian();
    const bool use_tens = (viscous_model == "TENSORIAL" && !fields_old.kappa_v.empty() && !fields_old.zeta_node.empty());
    const bool is_ab2 = (convective_linearization == "ADAMS_BASHFORTH" || convective_linearization == "AB2");
    const bool is_newton = (convective_linearization == "NEWTON");
    const bool has_obs = !obstacles.empty();
    const int conv_scheme_id = parse_conv_scheme_id(convective_scheme);
    const auto& u_ref = (is_ab2 && !fields_old.u_old.empty()) ? fields_old.u_old : fields_old.u;
    const auto& v_ref = (is_ab2 && !fields_old.v_old.empty()) ? fields_old.v_old : fields_old.v;
    VelSecondRing tvd_ring;
    if (use_conv && conv_scheme_id == 2) {
        exchange_tvd_vel_second_ring(mesh, fields_old.u, fields_old.v, tvd_ring);
    }

    for (int j = 1; j <= mesh.ny_local; ++j) {
        // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
        for (int i = 1; i <= u_nx; ++i) {
            // Déclaration de variable typée
            int dof = (j - 1) * u_nx + (i - 1);

            // Condition aux limites physique sur les parois gauche / droite ou obstacle solide
            if (i == 1 && mesh.is_boundary_left) {
                // Déclaration de variable typée
                double rho_u = fields_old.rho_u[mesh.u_idx(i, j)];
                // Déclaration de variable typée
                double diag_bc = (alpha_time * rho_u / dt) * dvol;
                // Évaluation de la condition de contrôle
                if (bc.left.type == BCType::NEUMANN) {
                    // Calcul et assignation numérique
                    y[dof] = diag_bc * (tf.u[mesh.u_idx(1, j)] - tf.u[mesh.u_idx(2, j)]);
                } else {
                    // Calcul et assignation numérique
                    y[dof] = diag_bc * tf.u[mesh.u_idx(1, j)];
                }
                continue;
            }
            // Évaluation de la condition de contrôle
            if (i == u_nx && mesh.is_boundary_right) {
                // Déclaration de variable typée
                double rho_u = fields_old.rho_u[mesh.u_idx(i, j)];
                // Déclaration de variable typée
                double diag_bc = (alpha_time * rho_u / dt) * dvol;
                // Évaluation de la condition de contrôle
                if (bc.right.type == BCType::NEUMANN) {
                    // Calcul et assignation numérique
                    y[dof] = diag_bc * (tf.u[mesh.u_idx(u_nx, j)] - tf.u[mesh.u_idx(u_nx - 1, j)]);
                } else {
                    // Calcul et assignation numérique
                    y[dof] = diag_bc * tf.u[mesh.u_idx(u_nx, j)];
                }
                continue;
            }
            // Évaluation de la condition de contrôle
            if (has_obs && is_u_face_in_obstacle(i, j)) {
                double perm = get_u_obstacle_perm(i, j);
                if (perm <= 1.0e-12) {
                    // Obstacle solide rigide (Dirichlet nul)
                    double rho_u = fields_old.rho_u[mesh.u_idx(i, j)];
                    double diag_bc = (alpha_time * rho_u / dt) * dvol;
                    y[dof] = diag_bc * tf.u[mesh.u_idx(i, j)];
                    continue;
                }
            }

            // Déclaration de variable typée
            double rho_u = fields_old.rho_u[mesh.u_idx(i, j)];

            // Terme instationnaire (Euler d'ordre 1 ou Gear / BDF2 d'ordre 2)
            double val = (alpha_time * rho_u / dt) * tf.u[mesh.u_idx(i, j)] * dvol;

            // Terme convectif semi-implicite F_uu (forme advective non-conservative a densite harmonique)
            if (use_conv) {
                double F_E = 0.0, F_W = 0.0, F_N = 0.0, F_S = 0.0;
                compute_u_conv_fluxes(mesh, fields_old, is_ab2, u_ref, v_ref, i, j, dx, dy, F_E, F_W, F_N, F_S);

                double u_P = tf.u[mesh.u_idx(i, j)];
                double u_E = tf.u[mesh.u_idx(i + 1, j)];
                double u_W = tf.u[mesh.u_idx(i - 1, j)];
                double u_N = tf.u[mesh.u_idx(i, j + 1)];
                double u_S = tf.u[mesh.u_idx(i, j - 1)];

                const auto& u_lim = fields_old.u;
                double q_P = u_lim[mesh.u_idx(i, j)];
                double q_E = u_lim[mesh.u_idx(i + 1, j)];
                double q_W = u_lim[mesh.u_idx(i - 1, j)];
                double q_N = u_lim[mesh.u_idx(i, j + 1)];
                double q_S = u_lim[mesh.u_idx(i, j - 1)];

                bool has_EE = (i + 2 <= mesh.nx_local + 1) || (i + 2 == mesh.nx_local + 2 && tvd_ring.has_right_ring);
                bool has_WW = (i - 2 >= 0) || (i - 2 == -1 && tvd_ring.has_left_ring);
                bool has_NN = (j + 2 <= mesh.ny_local + 1) || (j + 2 == mesh.ny_local + 2 && tvd_ring.has_top_ring);
                bool has_SS = (j - 2 >= 0) || (j - 2 == -1 && tvd_ring.has_bot_ring);
                double q_EE = (i + 2 <= mesh.nx_local + 1) ? u_lim[mesh.u_idx(i + 2, j)] : (has_EE ? tvd_ring.u_p2_y[j] : 0.0);
                double q_WW = (i - 2 >= 0) ? u_lim[mesh.u_idx(i - 2, j)] : (has_WW ? tvd_ring.u_m1_y[j] : 0.0);
                double q_NN = (j + 2 <= mesh.ny_local + 1) ? u_lim[mesh.u_idx(i, j + 2)] : (has_NN ? tvd_ring.u_p2_x[i] : 0.0);
                double q_SS = (j - 2 >= 0) ? u_lim[mesh.u_idx(i, j - 2)] : (has_SS ? tvd_ring.u_m1_x[i] : 0.0);

                double flux_E = conv_face_flux(conv_scheme_id, F_E, u_P, u_E, q_W, q_P, q_E, q_EE, true, has_EE);
                double flux_W = conv_face_flux(conv_scheme_id, F_W, u_W, u_P, q_WW, q_W, q_P, q_E, has_WW, true);
                double flux_N = conv_face_flux(conv_scheme_id, F_N, u_P, u_N, q_S, q_P, q_N, q_NN, true, has_NN);
                double flux_S = conv_face_flux(conv_scheme_id, F_S, u_S, u_P, q_SS, q_S, q_P, q_N, has_SS, true);

                val += rho_u * (flux_E - flux_W + flux_N - flux_S);

                if (is_newton) {
                    double du_dx = (fields_old.u[mesh.u_idx(i + 1, j)] - fields_old.u[mesh.u_idx(i - 1, j)]) / (2.0 * dx);
                    double du_dy = (fields_old.u[mesh.u_idx(i, j + 1)] - fields_old.u[mesh.u_idx(i, j - 1)]) / (2.0 * dy);
                    double tf_v_face = 0.25 * (tf.v[mesh.v_idx(i - 1, j)] + tf.v[mesh.v_idx(i, j)] +
                                               tf.v[mesh.v_idx(i - 1, j + 1)] + tf.v[mesh.v_idx(i, j + 1)]);
                    val += rho_u * (tf.u[mesh.u_idx(i, j)] * du_dx + tf_v_face * du_dy) * dvol;
                }
            }

            // Termes visqueux implicites d'ordre 2 (Newtonien ou Décomposition Tensorielle en 4 viscosités)
            double diff_elong_E, diff_elong_W, shear_N, shear_S;
            if (use_tens) {
                const int cE_i = mesh.cell_idx(i, j);
                const int cW_i = mesh.cell_idx(i - 1, j);
                diff_elong_E = (fields_old.kappa_v[cE_i] * (tf.u[mesh.u_idx(i + 1, j)] - tf.u[mesh.u_idx(i, j)]) / dx +
                                fields_old.lambda_v[cE_i] * div_cell[c_idx(i, j)]) * dy;
                diff_elong_W = (fields_old.kappa_v[cW_i] * (tf.u[mesh.u_idx(i, j)] - tf.u[mesh.u_idx(i - 1, j)]) / dx +
                                fields_old.lambda_v[cW_i] * div_cell[c_idx(i - 1, j)]) * dy;
                const int nN_i = mesh.node_idx(i, j + 1);
                const int nS_i = mesh.node_idx(i, j);
                const double mu_rot_N = fields_old.eta_node[nN_i];
                const double mu_sh_N  = fields_old.zeta_node[nN_i] - mu_rot_N;
                const double mu_rot_S = fields_old.eta_node[nS_i];
                const double mu_sh_S  = fields_old.zeta_node[nS_i] - mu_rot_S;
                shear_N = (mu_sh_N * (tf.u[mesh.u_idx(i, j + 1)] - tf.u[mesh.u_idx(i, j)]) / dy +
                           mu_rot_N * (tf.v[mesh.v_idx(i, j + 1)] - tf.v[mesh.v_idx(i - 1, j + 1)]) / dx) * dx;
                if (j == 1 && mesh.is_boundary_bottom && bc.bottom.type == BCType::DIRICHLET &&
                    has_bottom_rough_log_wall() && !(has_obs && is_u_face_in_obstacle(i, j))) {
                    shear_S = bottom_rough_log_coeff(fields_old, i) * tf.u[mesh.u_idx(i, j)];
                } else {
                    shear_S = (mu_sh_S * (tf.u[mesh.u_idx(i, j)] - tf.u[mesh.u_idx(i, j - 1)]) / dy +
                               mu_rot_S * (tf.v[mesh.v_idx(i, j)] - tf.v[mesh.v_idx(i - 1, j)]) / dx) * dx;
                }
            } else {
                double mu_cell_E = fields_old.mu[mesh.cell_idx(i, j)];
                double mu_cell_W = fields_old.mu[mesh.cell_idx(i - 1, j)];
                diff_elong_E = 2.0 * mu_cell_E * (tf.u[mesh.u_idx(i + 1, j)] - tf.u[mesh.u_idx(i, j)]) / dx * dy;
                diff_elong_W = 2.0 * mu_cell_W * (tf.u[mesh.u_idx(i, j)] - tf.u[mesh.u_idx(i - 1, j)]) / dx * dy;
                if (compressible) {
                    diff_elong_E -= (2.0 / 3.0) * mu_cell_E * div_cell[c_idx(i, j)] * dy;
                    diff_elong_W -= (2.0 / 3.0) * mu_cell_W * div_cell[c_idx(i - 1, j)] * dy;
                }
                double mu_node_N = fields_old.mu_node[mesh.node_idx(i, j + 1)];
                double mu_node_S = fields_old.mu_node[mesh.node_idx(i, j)];
                shear_N = mu_node_N * ((tf.u[mesh.u_idx(i, j + 1)] - tf.u[mesh.u_idx(i, j)]) / dy +
                                       (tf.v[mesh.v_idx(i, j + 1)] - tf.v[mesh.v_idx(i - 1, j + 1)]) / dx) * dx;
                if (j == 1 && mesh.is_boundary_bottom && bc.bottom.type == BCType::DIRICHLET &&
                    has_bottom_rough_log_wall() && !(has_obs && is_u_face_in_obstacle(i, j))) {
                    shear_S = bottom_rough_log_coeff(fields_old, i) * tf.u[mesh.u_idx(i, j)];
                } else {
                    shear_S = mu_node_S * ((tf.u[mesh.u_idx(i, j)] - tf.u[mesh.u_idx(i, j - 1)]) / dy +
                                           (tf.v[mesh.v_idx(i, j)] - tf.v[mesh.v_idx(i - 1, j)]) / dx) * dx;
                }
            }
            val -= (diff_elong_E - diff_elong_W);
            val -= (shear_N - shear_S);

            // Terme de pénalité de Lagrangien augmenté (adaptatif Éq. 15 : -d(r*div)/dx * dvol)
            if (is_al) {
                double r_E = (adaptative_al && !fields_old.r_aal.empty()) ? fields_old.r_aal[mesh.cell_idx(i, j)]     : r_al;
                double r_W = (adaptative_al && !fields_old.r_aal.empty()) ? fields_old.r_aal[mesh.cell_idx(i - 1, j)] : r_al;
                val -= (r_E * div_cell[c_idx(i, j)] - r_W * div_cell[c_idx(i - 1, j)]) * dy;
            }

            // Gradient de pression discret B_u^T (uniquement si monolithique)
            if (is_mono) {
                // Déclaration de variable typée
                double grad_p = (tf.p[mesh.cell_idx(i, j)] - tf.p[mesh.cell_idx(i - 1, j)]) * dy;
                // Calcul et assignation numérique
                val += grad_p;
            }

            // Traînée poreuse de Darcy-Brinkman unifiée (obstacle perméable + biofilm Kozeny-Carman)
            const double brink_u = get_u_brinkman_coeff(fields_old, i, j, dvol);
            if (brink_u > 0.0) {
                val += brink_u * tf.u[mesh.u_idx(i, j)];
            }

            // Calcul et assignation numérique
            y[dof] = val;
        }
    }

    // =========================================================================
    // 2. Équation de Quantité de Mouvement en v (Faces horizontales)
    // =========================================================================
    int v_offset = n_owned_u;
    // Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
    for (int j = 1; j <= v_ny; ++j) {
        // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
        for (int i = 1; i <= mesh.nx_local; ++i) {
            // Déclaration de variable typée
            int dof = v_offset + (j - 1) * mesh.nx_local + (i - 1);

            // Condition aux limites physique Dirichlet ou Free-Slip sur les parois basse / haute ou obstacle solide
            bool is_wall_bot = (j == 1 && mesh.is_boundary_bottom && (bc.bottom.type == BCType::DIRICHLET || bc.bottom.type == BCType::FREE_SLIP));
            // Déclaration de variable typée
            bool is_wall_top = (j == v_ny && mesh.is_boundary_top && (bc.top.type == BCType::DIRICHLET || bc.top.type == BCType::FREE_SLIP));
            // Déclaration de variable typée
            bool in_obs = has_obs && is_v_face_in_obstacle(i, j);
            bool is_solid_obs = in_obs && (get_v_obstacle_perm(i, j) <= 1.0e-12);
            // Évaluation de la condition de contrôle
            if (is_wall_bot || is_wall_top || is_solid_obs) {
                // Déclaration de variable typée
                double rho_v = fields_old.rho_v[mesh.v_idx(i, j)];
                // Déclaration de variable typée
                double diag_bc = (alpha_time * rho_v / dt) * dvol;
                // Calcul et assignation numérique
                y[dof] = diag_bc * tf.v[mesh.v_idx(i, j)];
                continue;
            }

            // Déclaration de variable typée
            double rho_v = fields_old.rho_v[mesh.v_idx(i, j)];

            // Terme instationnaire (Euler d'ordre 1 ou Gear / BDF2 d'ordre 2)
            double val = (alpha_time * rho_v / dt) * tf.v[mesh.v_idx(i, j)] * dvol;

            // Terme convectif semi-implicite F_vv (forme advective non-conservative a densite harmonique)
            if (use_conv) {
                double F_E = 0.0, F_W = 0.0, F_N = 0.0, F_S = 0.0;
                compute_v_conv_fluxes(mesh, fields_old, is_ab2, u_ref, v_ref, i, j, dx, dy, F_E, F_W, F_N, F_S);

                double v_P = tf.v[mesh.v_idx(i, j)];
                double v_E = tf.v[mesh.v_idx(i + 1, j)];
                double v_W = tf.v[mesh.v_idx(i - 1, j)];
                double v_N = tf.v[mesh.v_idx(i, j + 1)];
                double v_S = tf.v[mesh.v_idx(i, j - 1)];

                const auto& v_lim = fields_old.v;
                double q_P = v_lim[mesh.v_idx(i, j)];
                double q_E = v_lim[mesh.v_idx(i + 1, j)];
                double q_W = v_lim[mesh.v_idx(i - 1, j)];
                double q_N = v_lim[mesh.v_idx(i, j + 1)];
                double q_S = v_lim[mesh.v_idx(i, j - 1)];

                bool has_EE = (i + 2 <= mesh.nx_local + 1) || (i + 2 == mesh.nx_local + 2 && tvd_ring.has_right_ring);
                bool has_WW = (i - 2 >= 0) || (i - 2 == -1 && tvd_ring.has_left_ring);
                bool has_NN = (j + 2 <= mesh.ny_local + 1) || (j + 2 == mesh.ny_local + 2 && tvd_ring.has_top_ring);
                bool has_SS = (j - 2 >= 0) || (j - 2 == -1 && tvd_ring.has_bot_ring);
                double q_EE = (i + 2 <= mesh.nx_local + 1) ? v_lim[mesh.v_idx(i + 2, j)] : (has_EE ? tvd_ring.v_p2_y[j] : 0.0);
                double q_WW = (i - 2 >= 0) ? v_lim[mesh.v_idx(i - 2, j)] : (has_WW ? tvd_ring.v_m1_y[j] : 0.0);
                double q_NN = (j + 2 <= mesh.ny_local + 1) ? v_lim[mesh.v_idx(i, j + 2)] : (has_NN ? tvd_ring.v_p2_x[i] : 0.0);
                double q_SS = (j - 2 >= 0) ? v_lim[mesh.v_idx(i, j - 2)] : (has_SS ? tvd_ring.v_m1_x[i] : 0.0);

                double flux_E = conv_face_flux(conv_scheme_id, F_E, v_P, v_E, q_W, q_P, q_E, q_EE, true, has_EE);
                double flux_W = conv_face_flux(conv_scheme_id, F_W, v_W, v_P, q_WW, q_W, q_P, q_E, has_WW, true);
                double flux_N = conv_face_flux(conv_scheme_id, F_N, v_P, v_N, q_S, q_P, q_N, q_NN, true, has_NN);
                double flux_S = conv_face_flux(conv_scheme_id, F_S, v_S, v_P, q_SS, q_S, q_P, q_N, has_SS, true);

                val += rho_v * (flux_E - flux_W + flux_N - flux_S);

                if (is_newton) {
                    double dv_dx = (fields_old.v[mesh.v_idx(i + 1, j)] - fields_old.v[mesh.v_idx(i - 1, j)]) / (2.0 * dx);
                    double dv_dy = (fields_old.v[mesh.v_idx(i, j + 1)] - fields_old.v[mesh.v_idx(i, j - 1)]) / (2.0 * dy);
                    double tf_u_face = 0.25 * (tf.u[mesh.u_idx(i, j - 1)] + tf.u[mesh.u_idx(i + 1, j - 1)] +
                                               tf.u[mesh.u_idx(i, j)] + tf.u[mesh.u_idx(i + 1, j)]);
                    val += rho_v * (tf_u_face * dv_dx + tf.v[mesh.v_idx(i, j)] * dv_dy) * dvol;
                }
            }

            // Termes visqueux implicites d'ordre 2 (Newtonien ou Décomposition Tensorielle en 4 viscosités)
            double diff_elong_N, diff_elong_S, shear_E, shear_W;
            if (use_tens) {
                const int cN_i = mesh.cell_idx(i, j);
                const int cS_i = mesh.cell_idx(i, j - 1);
                diff_elong_N = (fields_old.kappa_v[cN_i] * (tf.v[mesh.v_idx(i, j + 1)] - tf.v[mesh.v_idx(i, j)]) / dy +
                                fields_old.lambda_v[cN_i] * div_cell[c_idx(i, j)]) * dx;
                diff_elong_S = (fields_old.kappa_v[cS_i] * (tf.v[mesh.v_idx(i, j)] - tf.v[mesh.v_idx(i, j - 1)]) / dy +
                                fields_old.lambda_v[cS_i] * div_cell[c_idx(i, j - 1)]) * dx;
                const int nE_i = mesh.node_idx(i + 1, j);
                const int nW_i = mesh.node_idx(i, j);
                const double mu_rot_E = fields_old.eta_node[nE_i];
                const double mu_sh_E  = fields_old.zeta_node[nE_i] - mu_rot_E;
                const double mu_rot_W = fields_old.eta_node[nW_i];
                const double mu_sh_W  = fields_old.zeta_node[nW_i] - mu_rot_W;
                shear_E = (mu_sh_E * (tf.v[mesh.v_idx(i + 1, j)] - tf.v[mesh.v_idx(i, j)]) / dx +
                           mu_rot_E * (tf.u[mesh.u_idx(i + 1, j)] - tf.u[mesh.u_idx(i + 1, j - 1)]) / dy) * dy;
                shear_W = (mu_sh_W * (tf.v[mesh.v_idx(i, j)] - tf.v[mesh.v_idx(i - 1, j)]) / dx +
                           mu_rot_W * (tf.u[mesh.u_idx(i, j)] - tf.u[mesh.u_idx(i, j - 1)]) / dy) * dy;
            } else {
                double mu_cell_N = fields_old.mu[mesh.cell_idx(i, j)];
                double mu_cell_S = fields_old.mu[mesh.cell_idx(i, j - 1)];
                diff_elong_N = 2.0 * mu_cell_N * (tf.v[mesh.v_idx(i, j + 1)] - tf.v[mesh.v_idx(i, j)]) / dy * dx;
                diff_elong_S = 2.0 * mu_cell_S * (tf.v[mesh.v_idx(i, j)] - tf.v[mesh.v_idx(i, j - 1)]) / dy * dx;
                if (compressible) {
                    diff_elong_N -= (2.0 / 3.0) * mu_cell_N * div_cell[c_idx(i, j)] * dx;
                    diff_elong_S -= (2.0 / 3.0) * mu_cell_S * div_cell[c_idx(i, j - 1)] * dx;
                }
                double mu_node_E = fields_old.mu_node[mesh.node_idx(i + 1, j)];
                double mu_node_W = fields_old.mu_node[mesh.node_idx(i, j)];
                shear_E = mu_node_E * ((tf.v[mesh.v_idx(i + 1, j)] - tf.v[mesh.v_idx(i, j)]) / dx +
                                       (tf.u[mesh.u_idx(i + 1, j)] - tf.u[mesh.u_idx(i + 1, j - 1)]) / dy) * dy;
                shear_W = mu_node_W * ((tf.v[mesh.v_idx(i, j)] - tf.v[mesh.v_idx(i - 1, j)]) / dx +
                                       (tf.u[mesh.u_idx(i, j)] - tf.u[mesh.u_idx(i, j - 1)]) / dy) * dy;
            }
            val -= (diff_elong_N - diff_elong_S);
            val -= (shear_E - shear_W);

            // Terme de pénalité de Lagrangien augmenté (adaptatif Éq. 15 : -d(r*div)/dy * dvol)
            if (is_al) {
                double r_N = (adaptative_al && !fields_old.r_aal.empty()) ? fields_old.r_aal[mesh.cell_idx(i, j)]     : r_al;
                double r_S = (adaptative_al && !fields_old.r_aal.empty()) ? fields_old.r_aal[mesh.cell_idx(i, j - 1)] : r_al;
                val -= (r_N * div_cell[c_idx(i, j)] - r_S * div_cell[c_idx(i, j - 1)]) * dx;
            }

            // Gradient de pression discret B_v^T (uniquement si monolithique)
            if (is_mono) {
                // Déclaration de variable typée
                double grad_p = (tf.p[mesh.cell_idx(i, j)] - tf.p[mesh.cell_idx(i, j - 1)]) * dx;
                // Calcul et assignation numérique
                val += grad_p;
            }

            // Traînée poreuse de Darcy-Brinkman unifiée (obstacle perméable + biofilm Kozeny-Carman)
            const double brink_v = get_v_brinkman_coeff(fields_old, i, j, dvol);
            if (brink_v > 0.0) {
                val += brink_v * tf.v[mesh.v_idx(i, j)];
            }

            // Calcul et assignation numérique
            y[dof] = val;
        }
    }

    // =========================================================================
    // 3. Équation de Continuité (si monolithique)
    // =========================================================================
    if (is_monolithic()) {
        // Déclaration de variable typée
        int p_offset = n_owned_u + n_owned_v;
        // Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
        for (int j = 1; j <= mesh.ny_local; ++j) {
            // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
            for (int i = 1; i <= mesh.nx_local; ++i) {
                // Déclaration de variable typée
                int dof = p_offset + (j - 1) * mesh.nx_local + (i - 1);
                // Déclaration de variable typée
                double div = div_cell[c_idx(i, j)] * dvol;
                double val_p = div;

                // Régularisation minimale du mode constant de pression sans briser la contrainte d'incompressibilité
                if (mesh.rank == 0 && i == 1 && j == 1 && !compressible) {
                    val_p = div_cell[c_idx(i, j)] * dvol + 1.0e-10 * tf.p[mesh.cell_idx(1, 1)] * dvol;
                } else if (compressible) {
                    int c = mesh.cell_idx(i, j);
                    double chi = (fields_old.chi_T.size() > (size_t)c) ? fields_old.chi_T[c] : 0.0;
                    double p_n_E = fields_old.p[mesh.cell_idx(i + 1, j)];
                    double p_n_W = fields_old.p[mesh.cell_idx(i - 1, j)];
                    double p_n_N = fields_old.p[mesh.cell_idx(i, j + 1)];
                    double p_n_S = fields_old.p[mesh.cell_idx(i, j - 1)];
                    double dp_dx = (p_n_E - p_n_W) / (2.0 * dx);
                    double dp_dy = (p_n_N - p_n_S) / (2.0 * dy);
                    double u_c_tf = 0.5 * (tf.u[mesh.u_idx(i, j)] + tf.u[mesh.u_idx(i + 1, j)]);
                    double v_c_tf = 0.5 * (tf.v[mesh.v_idx(i, j)] + tf.v[mesh.v_idx(i, j + 1)]);
                    // Éq. 12a Fluids 2024 : (chi / dt)*p^{n+1} + chi*(v^{n+1}.grad(p^n)) + beta*(v^{n+1}.grad(T^n)) + div(v^{n+1})
                    val_p += (chi / dt) * tf.p[c] * dvol + chi * (u_c_tf * dp_dx + v_c_tf * dp_dy) * dvol;
                    if (enable_energy) {
                        double c_frac = enable_two_phase ? std::clamp(fields_old.C[c], 0.0, 1.0) : 1.0;
                        double p_val = fields_old.p[c];
                        double T_val = fields_old.T[c];
                        double rho_val = fields_old.rho[c];
                        double b1 = EOS::compute_beta_thermal(EOS::parse_type(fluid1.eos), fluid1, p_val, T_val, rho_val);
                        double b2 = enable_two_phase ? EOS::compute_beta_thermal(EOS::parse_type(fluid2.eos), fluid2, p_val, T_val, rho_val) : b1;
                        double beta_th = c_frac * b1 + (1.0 - c_frac) * b2;
                        double dT_dx = (fields_old.T[mesh.cell_idx(i + 1, j)] - fields_old.T[mesh.cell_idx(i - 1, j)]) / (2.0 * dx);
                        double dT_dy = (fields_old.T[mesh.cell_idx(i, j + 1)] - fields_old.T[mesh.cell_idx(i, j - 1)]) / (2.0 * dy);
                        val_p += beta_th * (u_c_tf * dT_dx + v_c_tf * dT_dy) * dvol;
                    }
                }

                // Calcul et assignation numérique
                y[dof] = val_p;
            }
        }
    }
}

void NavierStokesSolver::assemble_rhs(const FlowFields& fields, double dt, std::vector<double>& rhs) const {
    rhs.assign(n_owned_total, 0.0);

    // Déclaration de variable typée
    double dx = mesh.dx;
    // Déclaration de variable typée
    double dy = mesh.dy;
    // Déclaration de variable typée
    double dvol = dx * dy;

    // Déclaration de variable typée
    int u_nx = mesh.nx_local + (mesh.is_boundary_right ? 1 : 0);
    // Déclaration de variable typée
    int v_ny = mesh.ny_local + (mesh.is_boundary_top ? 1 : 0);

    const bool use_conv = enable_convection && !(compressible && enable_ssp_rk3_momentum);
    const bool use_gear = (!enable_ssp_rk3_momentum && is_gear() && fields.has_nm1);
    const bool use_tens = (viscous_model == "TENSORIAL" && !fields.zeta_node.empty() && !fields.eta_node.empty());
    const double alpha_time = use_gear ? 1.5 : 1.0;

    // Précalcul du terme de compensation compressible C-AAL (r_eff * S_comp) pour cohérence avec -grad(r*div)
    std::vector<double> s_caal;
    const bool use_caal_comp = is_augmented_lagrangian() &&
                               (is_caal() || (compressible && !is_aal_incompressible())) &&
                               dt > 1.0e-30;
    if (use_caal_comp) {
        s_caal.assign(mesh.nx_ghost * mesh.ny_ghost, 0.0);
        for (int j = 1; j <= mesh.ny_local; ++j) {
            for (int i = 1; i <= mesh.nx_local; ++i) {
                int c = mesh.cell_idx(i, j);
                double chi = (fields.chi_T.size() > (size_t)c) ? fields.chi_T[c] : 0.0;
                double r_eff = (adaptative_al && !fields.r_aal.empty()) ? fields.r_aal[c] : r_al;
                double p_n = (fields.p_old.size() > (size_t)c) ? fields.p_old[c] : fields.p[c];
                double uc = 0.5 * (fields.u[mesh.u_idx(i, j)] + fields.u[mesh.u_idx(i + 1, j)]);
                double vc = 0.5 * (fields.v[mesh.v_idx(i, j)] + fields.v[mesh.v_idx(i, j + 1)]);
                double dp_dx = (fields.p_old[mesh.cell_idx(i + 1, j)] - fields.p_old[mesh.cell_idx(i - 1, j)]) / (2.0 * dx);
                double dp_dy = (fields.p_old[mesh.cell_idx(i, j + 1)] - fields.p_old[mesh.cell_idx(i, j - 1)]) / (2.0 * dy);
                double s_val = (chi / dt) * (fields.p[c] - p_n) + chi * (uc * dp_dx + vc * dp_dy);
                if (enable_energy) {
                    double c_frac = enable_two_phase ? std::clamp(fields.C[c], 0.0, 1.0) : 1.0;
                    double b1 = EOS::compute_beta_thermal(EOS::parse_type(fluid1.eos), fluid1, fields.p_old[c], fields.T[c], fields.rho[c]);
                    double b2 = enable_two_phase ? EOS::compute_beta_thermal(EOS::parse_type(fluid2.eos), fluid2, fields.p_old[c], fields.T[c], fields.rho[c]) : b1;
                    double beta_th = c_frac * b1 + (1.0 - c_frac) * b2;
                    double T_prev = (fields.T_nm1.size() > (size_t)c) ? fields.T_nm1[c] : fields.T[c];
                    double dT_dx = (fields.T[mesh.cell_idx(i + 1, j)] - fields.T[mesh.cell_idx(i - 1, j)]) / (2.0 * dx);
                    double dT_dy = (fields.T[mesh.cell_idx(i, j + 1)] - fields.T[mesh.cell_idx(i, j - 1)]) / (2.0 * dy);
                    s_val += beta_th * ((fields.T[c] - T_prev) / dt + uc * dT_dx + vc * dT_dy);
                }
                s_caal[c] = r_eff * s_val;
            }
        }
        MpiComm::sync_cell_scalar(mesh, s_caal);
        if (mesh.is_boundary_left)   for (int j = 0; j <= mesh.ny_local + 1; ++j) s_caal[mesh.cell_idx(0, j)] = s_caal[mesh.cell_idx(1, j)];
        if (mesh.is_boundary_right)  for (int j = 0; j <= mesh.ny_local + 1; ++j) s_caal[mesh.cell_idx(mesh.nx_local + 1, j)] = s_caal[mesh.cell_idx(mesh.nx_local, j)];
        if (mesh.is_boundary_bottom) for (int i = 0; i <= mesh.nx_local + 1; ++i) s_caal[mesh.cell_idx(i, 0)] = s_caal[mesh.cell_idx(i, 1)];
        if (mesh.is_boundary_top)    for (int i = 0; i <= mesh.nx_local + 1; ++i) s_caal[mesh.cell_idx(i, mesh.ny_local + 1)] = s_caal[mesh.cell_idx(i, mesh.ny_local)];
    }

    // RHS pour u
    for (int j = 1; j <= mesh.ny_local; ++j) {
        // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
        for (int i = 1; i <= u_nx; ++i) {
            // Déclaration de variable typée
            int dof = (j - 1) * u_nx + (i - 1);
            // Déclaration de variable typée
            double rho_u = fields.rho_u[mesh.u_idx(i, j)];
            // Déclaration de variable typée
            double diag_bc = (alpha_time * rho_u / dt) * dvol;

            // Si face dans un obstacle solide (adhérence nulle)
            if (is_u_face_in_obstacle(i, j)) {
                if (get_u_obstacle_perm(i, j) <= 1.0e-12) {
                    rhs[dof] = 0.0;
                    continue;
                }
            }

            // Si paroi physique gauche
            if (i == 1 && mesh.is_boundary_left) {
                // Déclaration de variable typée
                double u_bc = 0.0;
                // Évaluation de la condition de contrôle
                if (bc.left.type == BCType::DIRICHLET) {
                    // Évaluation de la condition de contrôle
                    if (bc.left.profile == "POISEUILLE_STEP") {
                        // Déclaration de variable typée
                        double y = mesh.yc(j);
                        // Évaluation de la condition de contrôle
                        if (y >= bc.left.y_step) {
                            // Déclaration de variable typée
                            double h = mesh.ly - bc.left.y_step;
                            // Calcul et assignation numérique
                            u_bc = 6.0 * bc.left.u_mean * (y - bc.left.y_step) * (mesh.ly - y) / (h * h);
                        }
                    // Calcul et assignation numérique
                    } else if (bc.left.profile == "PARABOLIC") {
                        // Déclaration de variable typée
                        double y = mesh.yc(j);
                        // Déclaration de variable typée
                        double h = mesh.ly;
                        // Calcul et assignation numérique
                        u_bc = 6.0 * bc.left.u_mean * y * (h - y) / (h * h);
                    } else if (bc.left.profile == "JET_INLET") {
                        double yc_j = (bc.left.jet_center > 0.0) ? bc.left.jet_center : 0.5 * mesh.ly;
                        double half_w = (bc.left.jet_width > 0.0) ? 0.5 * bc.left.jet_width : 0.04;
                        u_bc = (std::abs(mesh.yc(j) - yc_j) <= half_w) ? bc.left.u_val : 0.0;
                    } else {
                        // Calcul et assignation numérique
                        u_bc = bc.left.u_val;
                    }
                // Calcul et assignation numérique
                } else if (bc.left.type == BCType::NEUMANN) {
                    // Calcul et assignation numérique
                    u_bc = 0.0;
                }
                // Calcul et assignation numérique
                rhs[dof] = diag_bc * u_bc;
                continue;
            }
            // Si paroi physique droite
            if (i == u_nx && mesh.is_boundary_right) {
                // Déclaration de variable typée
                double u_bc = 0.0;
                // Évaluation de la condition de contrôle
                if (bc.right.type == BCType::DIRICHLET) {
                    // Calcul et assignation numérique
                    u_bc = bc.right.u_val;
                // Calcul et assignation numérique
                } else if (bc.right.type == BCType::NEUMANN) {
                    // Calcul et assignation numérique
                    u_bc = 0.0;
                }
                // Calcul et assignation numérique
                rhs[dof] = diag_bc * u_bc;
                continue;
            }

            // Terme inertiel non-conservatif rho^{n+1} * u^n (annule le terme parasite drho/dt * u a l'interface)
            const auto& u_prev_step = (!fields.u_old.empty()) ? fields.u_old : fields.u;
            double u_inertial = (enable_ssp_rk3_momentum && fields.rhou_star.size() > (size_t)mesh.u_idx(i, j))
                               ? fields.rhou_star[mesh.u_idx(i, j)]
                               : (rho_u * u_prev_step[mesh.u_idx(i, j)]);
            if (use_gear) {
                u_inertial = rho_u * (2.0 * u_prev_step[mesh.u_idx(i, j)] - 0.5 * fields.u_nm1[mesh.u_idx(i, j)]);
            }
            double val = (u_inertial / dt) * dvol;
            // Calcul et assignation numérique
            val += rho_u * gx * dvol;
            // Calcul et assignation numérique
            val += fields.F_sigma_x[mesh.u_idx(i, j)] * dvol;

            if (use_conv && convective_linearization == "NEWTON") {
                double u_n = fields.u[mesh.u_idx(i, j)];
                double du_dx = (fields.u[mesh.u_idx(i + 1, j)] - fields.u[mesh.u_idx(i - 1, j)]) / (2.0 * dx);
                double du_dy = (fields.u[mesh.u_idx(i, j + 1)] - fields.u[mesh.u_idx(i, j - 1)]) / (2.0 * dy);
                double v_face = 0.25 * (fields.v[mesh.v_idx(i - 1, j)] + fields.v[mesh.v_idx(i, j)] +
                                        fields.v[mesh.v_idx(i - 1, j + 1)] + fields.v[mesh.v_idx(i, j + 1)]);
                val += rho_u * (u_n * du_dx + v_face * du_dy) * dvol;
            }

            // Pour Lagrangien augmenté standard : le gradient de pression -grad(p^n) est explicite au second membre
            if (is_augmented_lagrangian()) {
                // Déclaration de variable typée
                double grad_p = (fields.p[mesh.cell_idx(i, j)] - fields.p[mesh.cell_idx(i - 1, j)]) * dy;
                // Calcul et assignation numérique
                val -= grad_p;
                if (use_caal_comp) {
                    val += (s_caal[mesh.cell_idx(i, j)] - s_caal[mesh.cell_idx(i - 1, j)]) * dy;
                }
            }

            // Contribution de contrainte tangentielle à la paroi pour u (haut / bas)
            // Cohérente avec l'extrapolation quadratique 3 points dans MpiComm::apply_boundary_conditions
            if (j == mesh.ny_local && mesh.is_boundary_top && bc.top.type == BCType::DIRICHLET) {
                const int nN_i = mesh.node_idx(i, j + 1);
                double mu_N = use_tens ? (fields.zeta_node[nN_i] - fields.eta_node[nN_i]) : fields.mu_node[nN_i];
                double coeff_wall = (mesh.ny_local >= 2) ? (8.0 / 3.0) : 2.0;
                val += mu_N * (coeff_wall * bc.top.u_val / dy) * dx;
            }
            if (j == 1 && mesh.is_boundary_bottom && bc.bottom.type == BCType::DIRICHLET) {
                if (has_bottom_rough_log_wall() && !is_u_face_in_obstacle(i, j)) {
                    val += bottom_rough_log_coeff(fields, i) * bc.bottom.u_val;
                } else {
                    const int nS_i = mesh.node_idx(i, j);
                    double mu_S = use_tens ? (fields.zeta_node[nS_i] - fields.eta_node[nS_i]) : fields.mu_node[nS_i];
                    double coeff_wall = (mesh.ny_local >= 2) ? (8.0 / 3.0) : 2.0;
                    val += mu_S * (coeff_wall * bc.bottom.u_val / dy) * dx;
                }
            }

            // Calcul et assignation numérique
            rhs[dof] = val;
        }
    }

    // RHS pour v
    int v_offset = n_owned_u;
    // Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
    for (int j = 1; j <= v_ny; ++j) {
        // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
        for (int i = 1; i <= mesh.nx_local; ++i) {
            // Déclaration de variable typée
            int dof = v_offset + (j - 1) * mesh.nx_local + (i - 1);
            // Déclaration de variable typée
            double rho_v = fields.rho_v[mesh.v_idx(i, j)];
            // Déclaration de variable typée
            double diag_bc = (alpha_time * rho_v / dt) * dvol;

            // Si face dans un obstacle solide (adhérence nulle)
            if (is_v_face_in_obstacle(i, j)) {
                if (get_v_obstacle_perm(i, j) <= 1.0e-12) {
                    rhs[dof] = 0.0;
                    continue;
                }
            }

            // Évaluation de la condition de contrôle
            if (j == 1 && mesh.is_boundary_bottom && (bc.bottom.type == BCType::DIRICHLET || bc.bottom.type == BCType::FREE_SLIP)) {
                // Déclaration de variable typée
                double v_bc = (bc.bottom.type == BCType::DIRICHLET) ? bc.bottom.v_val : 0.0;
                if (bc.bottom.type == BCType::DIRICHLET && bc.bottom.profile == "JET_INLET") {
                    double xc_b = (bc.bottom.jet_center > 0.0) ? bc.bottom.jet_center : 0.5 * mesh.lx;
                    double hw_b = (bc.bottom.jet_width > 0.0) ? 0.5 * bc.bottom.jet_width : 0.04;
                    v_bc = (std::abs(mesh.xc(i) - xc_b) <= hw_b) ? bc.bottom.v_val : 0.0;
                }
                // Calcul et assignation numérique
                rhs[dof] = diag_bc * v_bc;
                continue;
            }
            // Évaluation de la condition de contrôle
            if (j == v_ny && mesh.is_boundary_top && (bc.top.type == BCType::DIRICHLET || bc.top.type == BCType::FREE_SLIP)) {
                // Déclaration de variable typée
                double v_bc = 0.0;
                // Évaluation de la condition d'injecteur (Cas 3.3 Fluids 2021)
                if (bc.top.profile == "JET_INLET") {
                    // Déclaration de variable typée
                    double x = mesh.xc(i);
                    // Déclaration de variable typée pour le centre et demi-largeur
                    double xc = (bc.top.jet_center > 0.0) ? bc.top.jet_center : 0.5 * mesh.lx;
                    // Calcul de la demi-largeur de l'injecteur
                    double half_w = (bc.top.jet_width > 0.0) ? 0.5 * bc.top.jet_width : 0.04;
                    double d_disc = 0.0;
                    for (int ig = 1; ig <= mesh.nx_global; ++ig) {
                        double xg = (ig - 0.5) * mesh.dx;
                        if (std::abs(xg - xc) <= half_w) d_disc += mesh.dx;
                    }
                    if (d_disc < 1.0e-12) d_disc = 2.0 * half_w;
                    // Évaluation de l'appartenance à l'injecteur
                    if (std::abs(x - xc) <= half_w) {
                        // Vitesse d'injection négative imposée (conservant le débit D * v0 exact)
                        v_bc = bc.top.v_val * (2.0 * half_w) / d_disc;
                    } else {
                        // Vitesse positive d'échappement compensatoire du gaz
                        v_bc = -bc.top.v_val * (2.0 * half_w) / (mesh.lx - d_disc);
                    }
                } else if (bc.top.type == BCType::DIRICHLET) {
                    // Calcul et assignation numérique standard
                    v_bc = bc.top.v_val;
                }
                // Calcul et assignation numérique
                rhs[dof] = diag_bc * v_bc;
                continue;
            }

            // Terme inertiel non-conservatif rho^{n+1} * v^n (annule le terme parasite drho/dt * v a l'interface)
            const auto& v_prev_step = (!fields.v_old.empty()) ? fields.v_old : fields.v;
            double v_inertial = (enable_ssp_rk3_momentum && fields.rhov_star.size() > (size_t)mesh.v_idx(i, j))
                               ? fields.rhov_star[mesh.v_idx(i, j)]
                               : (rho_v * v_prev_step[mesh.v_idx(i, j)]);
            if (use_gear) {
                v_inertial = rho_v * (2.0 * v_prev_step[mesh.v_idx(i, j)] - 0.5 * fields.v_nm1[mesh.v_idx(i, j)]);
            }
            double val = (v_inertial / dt) * dvol;
            // Calcul et assignation numérique
            val += rho_v * gy * dvol;
            if (use_conv && convective_linearization == "NEWTON") {
                double v_n = fields.v[mesh.v_idx(i, j)];
                double dv_dx = (fields.v[mesh.v_idx(i + 1, j)] - fields.v[mesh.v_idx(i - 1, j)]) / (2.0 * dx);
                double dv_dy = (fields.v[mesh.v_idx(i, j + 1)] - fields.v[mesh.v_idx(i, j - 1)]) / (2.0 * dy);
                double u_face = 0.25 * (fields.u[mesh.u_idx(i, j - 1)] + fields.u[mesh.u_idx(i + 1, j - 1)] +
                                        fields.u[mesh.u_idx(i, j)] + fields.u[mesh.u_idx(i + 1, j)]);
                val += rho_v * (u_face * dv_dx + v_n * dv_dy) * dvol;
            }
            // Poussée d'Archimède Boussinesq thermique (incompressible uniquement ; déjà incluse via rho(p,T) en compressible)
            if (enable_energy && !compressible) {
                // Déclaration de variable typée
                double T_v = 0.5 * (fields.T[mesh.cell_idx(i, j)] + fields.T[mesh.cell_idx(i, j - 1)]);
                double b_sign = turbulence.fix_thermal_boussinesq_sign ? -1.0 : 1.0;
                // Calcul et assignation numérique
                val += b_sign * rho_v * beta * (T_v - T_ref) * gy * dvol;
            }
            // Poussée d'Archimède sédimentaire Boussinesq (Palier P3, confinée à la phase aqueuse)
            if (sediment.enabled && sediment.buoyancy_mode == "BOUSSINESQ" && !compressible && !fields.S.empty()) {
                double c_dn = enable_two_phase ? std::clamp(fields.C[mesh.cell_idx(i, j - 1)], 0.0, 1.0) : 1.0;
                double c_up = enable_two_phase ? std::clamp(fields.C[mesh.cell_idx(i, j)],     0.0, 1.0) : 1.0;
                if (!enable_two_phase || !sediment.phase_confined || std::min(c_dn, c_up) >= sediment.water_threshold) {
                    double c_v = 0.5 * (c_dn + c_up);
                    double s_v = 0.5 * (fields.S[mesh.cell_idx(i, j)] + fields.S[mesh.cell_idx(i, j - 1)]);
                    val += c_v * fluid1.rho * effective_beta_s() * (s_v - sediment.S_ref) * gy * dvol;
                }
            }
            // Calcul et assignation numérique
            val += fields.F_sigma_y[mesh.v_idx(i, j)] * dvol;

            // Pour Lagrangien augmenté standard : -grad(p^n)
            if (is_augmented_lagrangian()) {
                // Déclaration de variable typée
                double grad_p = (fields.p[mesh.cell_idx(i, j)] - fields.p[mesh.cell_idx(i, j - 1)]) * dx;
                // Calcul et assignation numérique
                val -= grad_p;
                if (use_caal_comp) {
                    val += (s_caal[mesh.cell_idx(i, j)] - s_caal[mesh.cell_idx(i, j - 1)]) * dx;
                }
            }

            // Contribution de contrainte tangentielle à la paroi pour v (gauche / droite)
            if (i == 1 && mesh.is_boundary_left && bc.left.type == BCType::DIRICHLET) {
                const int nW_i = mesh.node_idx(i, j);
                double mu_W = use_tens ? (fields.zeta_node[nW_i] - fields.eta_node[nW_i]) : fields.mu_node[nW_i];
                val += mu_W * (2.0 * bc.left.v_val / dx) * dy;
            }
            if (i == mesh.nx_local && mesh.is_boundary_right && bc.right.type == BCType::DIRICHLET) {
                const int nE_i = mesh.node_idx(i + 1, j);
                double mu_E = use_tens ? (fields.zeta_node[nE_i] - fields.eta_node[nE_i]) : fields.mu_node[nE_i];
                val += mu_E * (2.0 * bc.right.v_val / dx) * dy;
            }

            // Calcul et assignation numérique
            rhs[dof] = val;
        }
    }

    // RHS pour p (si monolithique régularisé ou compressible)
    if (is_monolithic()) {
        // Déclaration de variable typée
        int p_offset = n_owned_u + n_owned_v;
        // Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
        for (int j = 1; j <= mesh.ny_local; ++j) {
            // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
            for (int i = 1; i <= mesh.nx_local; ++i) {
                // Déclaration de variable typée
                int dof = p_offset + (j - 1) * mesh.nx_local + (i - 1);
                double val_p = 0.0;
                if (compressible) {
                    int c = mesh.cell_idx(i, j);
                    double chi = (fields.chi_T.size() > (size_t)c) ? fields.chi_T[c] : 0.0;
                    // Éq. 12a RHS : (chi / dt) * p^n * dvol - beta * ((T^n - T^{n-1}) / dt) * dvol
                    val_p = (chi / dt) * fields.p[c] * dvol;
                    if (enable_energy) {
                        double c_frac = enable_two_phase ? std::clamp(fields.C[c], 0.0, 1.0) : 1.0;
                        double b1 = EOS::compute_beta_thermal(EOS::parse_type(fluid1.eos), fluid1, fields.p[c], fields.T[c], fields.rho[c]);
                        double b2 = enable_two_phase ? EOS::compute_beta_thermal(EOS::parse_type(fluid2.eos), fluid2, fields.p[c], fields.T[c], fields.rho[c]) : b1;
                        double beta_th = c_frac * b1 + (1.0 - c_frac) * b2;
                        double T_prev = (fields.T_nm1.size() > (size_t)c) ? fields.T_nm1[c] : fields.T[c];
                        val_p -= beta_th * ((fields.T[c] - T_prev) / dt) * dvol;
                    }
                }
                // Calcul et assignation numérique
                rhs[dof] = val_p;
            }
        }
    }
}

void NavierStokesSolver::compute_adaptative_r_al(FlowFields& fields, double dt) const {
    if (fields.r_aal.empty()) {
        fields.r_aal.assign(mesh.nx_ghost * mesh.ny_ghost, r_al);
    }
    if (!adaptative_al) {
        for (int j = 0; j < mesh.ny_ghost; ++j) {
            for (int i = 0; i < mesh.nx_ghost; ++i) {
                int c = mesh.cell_idx(i, j);
                double r_base = r_al;
                if ((is_caal() || (compressible && !is_aal_incompressible())) && dt > 1.0e-30 && fields.chi_T.size() > (size_t)c && fields.chi_T[c] > 1.0e-15) {
                    r_base = r_base / (1.0 + r_base * (fields.chi_T[c] / dt));
                }
                fields.r_aal[c] = r_base;
            }
        }
        return;
    }

    // Échelles caractéristiques (Vincent et al., C&F 33 2004, Éq. 14 & JCP 256 2014, Éq. 10)
    const double dx = mesh.dx;
    const double dy = mesh.dy;
    const double h_min = std::min(dx, dy);
    const double L0 = (l0_ref > 0.0) ? l0_ref : std::min(mesh.lx, mesh.ly);
    const double t0 = (t0_ref > 0.0) ? t0_ref : std::max(dt, 1.0e-15);
    const double g_norm = std::sqrt(gx * gx + gy * gy);
    const double alpha_time = (!enable_ssp_rk3_momentum && is_gear() && fields.has_nm1) ? 1.5 : 1.0;
    const double dvol = dx * dy;
    const double dt_safe = std::max(dt, 1.0e-15);

    // Synchronisation des halos pour gradient de pression local et détection d'interface
    MpiComm::sync_cell_scalar(mesh, fields.p);
    if (enable_two_phase && sigma_surf > 0.0) {
        MpiComm::sync_cell_scalar(mesh, fields.C);
    }

    // Vitesse caractéristique globale (évite 1/0 lorsque l'écoulement démarre au repos)
    double local_u_max = 0.0;
    for (int j = 1; j <= mesh.ny_local; ++j) {
        for (int i = 1; i <= mesh.nx_local; ++i) {
            double uc = 0.5 * (fields.u[mesh.u_idx(i, j)] + fields.u[mesh.u_idx(i + 1, j)]);
            double vc = 0.5 * (fields.v[mesh.v_idx(i, j)] + fields.v[mesh.v_idx(i, j + 1)]);
            double spd = std::sqrt(uc * uc + vc * vc);
            if (spd > local_u_max) local_u_max = spd;
        }
    }
    double u_max = MpiComm::global_max(mesh, local_u_max);

    double u0 = u0_ref;
    if (u0 <= 0.0) {
        const double u_rest_tol = (g_norm > 0.0)
            ? 1.0e-7 * std::max(1.0, std::sqrt(g_norm * L0))
            : 1.0e-12;
        if (u_max > u_rest_tol) {
            u0 = std::max(0.1 * u_max, 1.0e-6);
        } else {
            double u_grav = (g_norm > 0.0) ? std::sqrt(g_norm * L0) : 0.0;
            double mu_max = std::max(fluid1.mu, fluid2.mu);
            double u_cap  = (sigma_surf > 0.0 && mu_max > 1.0e-30) ? (sigma_surf / mu_max) : 0.0;
            u0 = std::max({u_grav, u_cap, L0 / std::max(t0, 1.0e-12), 1.0e-6});
        }
    }

    const bool use_tens = (viscous_model == "TENSORIAL" && !fields.kappa_v.empty() && !fields.zeta_node.empty());
    if (aal_mode == "ALGEBRAIC") {
        // 3AL algébrique (Vincent et al., JCP 256, 2014, §2.3.2 Éq. 10)
        const double geom_al = std::max(1.0e-30, dvol / (h_min * h_min));
        const double visc_fac = compressible ? (4.0 / 3.0) : 2.0;
        const bool use_conv = enable_convection && !(compressible && enable_ssp_rk3_momentum);
        for (int j = 1; j <= mesh.ny_local; ++j) {
            for (int i = 1; i <= mesh.nx_local; ++i) {
                int c = mesh.cell_idx(i, j);
                double rho_M = fields.rho[c];
                double mu_M  = fields.mu[c];
                double uc = 0.5 * (fields.u[mesh.u_idx(i, j)] + fields.u[mesh.u_idx(i + 1, j)]);
                double vc = 0.5 * (fields.v[mesh.v_idx(i, j)] + fields.v[mesh.v_idx(i, j + 1)]);
                double spd = std::sqrt(uc * uc + vc * vc);
                double a_in = alpha_time * rho_M * dvol / dt_safe;
                double a_conv = use_conv ? (rho_M * spd * std::max(dx, dy)) : 0.0;
                double a_visc;
                if (use_tens) {
                    const int n0 = mesh.node_idx(i, j);
                    a_visc = std::max({std::abs(fields.kappa_v[c] + fields.lambda_v[c]) * std::max(dy / dx, dx / dy),
                                       std::abs(fields.zeta_node[n0] - fields.eta_node[n0]) * std::max(dy / dx, dx / dy),
                                       std::abs(fields.eta_node[n0]) * std::max(dy / dx, dx / dy)});
                } else {
                    a_visc = visc_fac * mu_M * std::max(dy / dx, dx / dy);
                }
                double a_brink = std::max({get_u_brinkman_coeff(fields, i, j, dvol),
                                           get_u_brinkman_coeff(fields, i + 1, j, dvol),
                                           get_v_brinkman_coeff(fields, i, j, dvol),
                                           get_v_brinkman_coeff(fields, i, j + 1, dvol)});
                double a_loc = std::max({a_in, a_conv, a_visc, a_brink});
                double r_loc = std::max(1.0e-12, k_aal * a_loc / geom_al);
                if ((is_caal() || (compressible && !is_aal_incompressible())) && dt > 1.0e-30 &&
                    fields.chi_T.size() > (size_t)c && fields.chi_T[c] > 1.0e-15) {
                    r_loc = r_loc / (1.0 + r_loc * (fields.chi_T[c] / dt));
                }
                fields.r_aal[c] = r_loc;
            }
        }
    } else {
        // AAL Physique (Vincent et al., C&F 33, 2004, Éq. 14) : gradient local de p et capillarité bandée
        for (int j = 1; j <= mesh.ny_local; ++j) {
            int j_s = (j == 1 && mesh.is_boundary_bottom) ? 1 : (j - 1);
            int j_n = (j == mesh.ny_local && mesh.is_boundary_top) ? mesh.ny_local : (j + 1);
            double dy_span = std::max(dy, static_cast<double>(j_n - j_s) * dy);
            for (int i = 1; i <= mesh.nx_local; ++i) {
                int i_w = (i == 1 && mesh.is_boundary_left) ? 1 : (i - 1);
                int i_e = (i == mesh.nx_local && mesh.is_boundary_right) ? mesh.nx_local : (i + 1);
                double dx_span = std::max(dx, static_cast<double>(i_e - i_w) * dx);
                int c = mesh.cell_idx(i, j);
                double rho_M = fields.rho[c];
                double mu_M  = fields.mu[c];
                double uc = 0.5 * (fields.u[mesh.u_idx(i, j)] + fields.u[mesh.u_idx(i + 1, j)]);
                double vc = 0.5 * (fields.v[mesh.v_idx(i, j)] + fields.v[mesh.v_idx(i, j + 1)]);
                double u_loc = (u0_ref > 0.0) ? u0_ref : std::max(std::sqrt(uc * uc + vc * vc), u0);

                double t_unsteady = alpha_time * rho_M * (L0 * L0) / std::max(t0, 1.0e-30);
                double t_inert    = rho_M * u_loc * L0;
                double t_grav     = rho_M * (L0 * L0 / u_loc) * g_norm;
                double t_press    = 0.0;
                if (p0_ref > 0.0) {
                    t_press = (p0_ref * L0) / u_loc;
                } else {
                    double gp_x = (fields.p[mesh.cell_idx(i_e, j)] - fields.p[mesh.cell_idx(i_w, j)]) / dx_span;
                    double gp_y = (fields.p[mesh.cell_idx(i, j_n)] - fields.p[mesh.cell_idx(i, j_s)]) / dy_span;
                    double gp_mag = std::sqrt(gp_x * gp_x + gp_y * gp_y);
                    t_press = gp_mag * (L0 * L0) / u_loc;
                }
                double t_visc = mu_M;
                if (use_tens) {
                    const int n0 = mesh.node_idx(i, j);
                    t_visc = std::max({t_visc, 0.5 * std::abs(fields.kappa_v[c]), std::abs(fields.lambda_v[c]),
                                       0.5 * std::abs(fields.zeta_node[n0]), std::abs(fields.eta_node[n0])});
                }
                double t_cap  = 0.0;
                if (enable_two_phase && sigma_surf > 0.0) {
                    double c_loc = fields.C[c];
                    double c_min_nb = std::min({c_loc, fields.C[mesh.cell_idx(i_w, j)], fields.C[mesh.cell_idx(i_e, j)],
                                                fields.C[mesh.cell_idx(i, j_s)], fields.C[mesh.cell_idx(i, j_n)]});
                    double c_max_nb = std::max({c_loc, fields.C[mesh.cell_idx(i_w, j)], fields.C[mesh.cell_idx(i_e, j)],
                                                fields.C[mesh.cell_idx(i, j_s)], fields.C[mesh.cell_idx(i, j_n)]});
                    bool is_iface = (c_max_nb - c_min_nb > 1.0e-3) || (c_loc > 1.0e-3 && c_loc < 1.0 - 1.0e-3);
                    if (is_iface) t_cap = sigma_surf / u_loc;
                }
                double t_brinkman = 0.0;
                const double inv_k_cell = get_cell_brinkman_inv_perm(fields, i, j);
                if (inv_k_cell > 0.0) {
                    t_brinkman = laminar_mu_cell(fields, c) * L0 * L0 * inv_k_cell;
                }

                double r_loc = std::max(1.0e-12, k_aal * std::max({t_unsteady, t_inert, t_grav, t_press, t_visc, t_brinkman, t_cap}));

                // Régularisation acoustique C-AAL dans les zones compressibles (chi_T > 0)
                if ((is_caal() || (compressible && !is_aal_incompressible())) && dt > 1.0e-30 && fields.chi_T.size() > (size_t)c && fields.chi_T[c] > 1.0e-15) {
                    r_loc = r_loc / (1.0 + r_loc * (fields.chi_T[c] / dt));
                }
                fields.r_aal[c] = r_loc;
            }
        }
    }

    // Synchronisation MPI des mailles fantômes pour que r_aal(i-1,j) et r_aal(i,j-1) soient exacts
    MpiComm::sync_cell_scalar(mesh, fields.r_aal);
}

void NavierStokesSolver::update_pressure_al(FlowFields& fields, double dt) const {
    double dx = mesh.dx;
    double dy = mesh.dy;

    for (int j = 1; j <= mesh.ny_local; ++j) {
        for (int i = 1; i <= mesh.nx_local; ++i) {
            int c = mesh.cell_idx(i, j);
            double div = (fields.u[mesh.u_idx(i + 1, j)] - fields.u[mesh.u_idx(i, j)]) / dx +
                         (fields.v[mesh.v_idx(i, j + 1)] - fields.v[mesh.v_idx(i, j)]) / dy;
            double r_eff = (adaptative_al && !fields.r_aal.empty()) ? fields.r_aal[c] : r_al;
            if ((is_caal() || (compressible && !is_aal_incompressible())) && dt > 1.0e-30 && fields.chi_T.size() > (size_t)c && fields.chi_T[c] > 1.0e-15) {
                double chi_dt = fields.chi_T[c] / dt;
                double p_n = (fields.p_old.size() > (size_t)c) ? fields.p_old[c] : fields.p[c];
                double uc = 0.5 * (fields.u[mesh.u_idx(i, j)] + fields.u[mesh.u_idx(i + 1, j)]);
                double vc = 0.5 * (fields.v[mesh.v_idx(i, j)] + fields.v[mesh.v_idx(i, j + 1)]);
                double dp_dx = (fields.p_old[mesh.cell_idx(i + 1, j)] - fields.p_old[mesh.cell_idx(i - 1, j)]) / (2.0 * dx);
                double dp_dy = (fields.p_old[mesh.cell_idx(i, j + 1)] - fields.p_old[mesh.cell_idx(i, j - 1)]) / (2.0 * dy);
                double resid_comp = div + chi_dt * (fields.p[c] - p_n) + fields.chi_T[c] * (uc * dp_dx + vc * dp_dy);
                if (enable_energy) {
                    double c_frac = enable_two_phase ? std::clamp(fields.C[c], 0.0, 1.0) : 1.0;
                    double b1 = EOS::compute_beta_thermal(EOS::parse_type(fluid1.eos), fluid1, fields.p_old[c], fields.T[c], fields.rho[c]);
                    double b2 = enable_two_phase ? EOS::compute_beta_thermal(EOS::parse_type(fluid2.eos), fluid2, fields.p_old[c], fields.T[c], fields.rho[c]) : b1;
                    double beta_th = c_frac * b1 + (1.0 - c_frac) * b2;
                    double T_prev = (fields.T_nm1.size() > (size_t)c) ? fields.T_nm1[c] : fields.T[c];
                    double dT_dx = (fields.T[mesh.cell_idx(i + 1, j)] - fields.T[mesh.cell_idx(i - 1, j)]) / (2.0 * dx);
                    double dT_dy = (fields.T[mesh.cell_idx(i, j + 1)] - fields.T[mesh.cell_idx(i, j - 1)]) / (2.0 * dy);
                    resid_comp += beta_th * ((fields.T[c] - T_prev) / dt + uc * dT_dx + vc * dT_dy);
                }
                fields.p[c] -= r_eff * resid_comp;
            } else {
                fields.p[c] -= r_eff * div;
            }
        }
    }

    MpiComm::sync_cell_scalar(mesh, fields.p);
}

int NavierStokesSolver::solve_standard_projection(FlowFields& fields, double dt,
                                                 const LinearSolverBase& linear_solver,
                                                 const PreconditionerBase& precond) {
    int nx = mesh.nx_local;
    int ny = mesh.ny_local;
    double dx = mesh.dx;
    double dy = mesh.dy;
    double dvol = dx * dy;
    int np = nx * ny;

    // =========================================================================
    // 1. Étape de Prédiction : Résolution de la quantité de mouvement pour u* et v*
    //    sans gradient de pression et sans pénalité de Lagrangien augmenté
    // =========================================================================
    assemble_preconditioner_blocks(fields, dt);

    std::vector<double> rhs(n_owned_total, 0.0);
    assemble_rhs(fields, dt, rhs);

    std::vector<double> state_vec(n_owned_total, 0.0);
    pack_vector(fields, state_vec);

    int iters_u = linear_solver.solve(*this, precond, fields, dt, rhs, state_vec);
    unpack_vector(state_vec, fields);

    // Échange des halos MPI pour les vitesses prédites u* et v*
    MpiComm::sync_u(mesh, fields.u);
    MpiComm::sync_v(mesh, fields.v);
    MpiComm::apply_boundary_conditions(mesh, bc, fields, false);

    // =========================================================================
    // 2. Étape de Poisson : Résolution de div( (dt/rho) * grad(p) ) = div(u*)
    // =========================================================================
    std::vector<double> a_W(np, 0.0);
    std::vector<double> a_E(np, 0.0);
    std::vector<double> a_S(np, 0.0);
    std::vector<double> a_N(np, 0.0);
    std::vector<double> a_P(np, 0.0);
    std::vector<double> b_p(np, 0.0);

    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            int c = (j - 1) * nx + (i - 1);

            // Second membre : divergence de vitesse prédite intégrée sur la cellule (négative)
            double div_u_star = (fields.u[mesh.u_idx(i + 1, j)] - fields.u[mesh.u_idx(i, j)]) * dy +
                                (fields.v[mesh.v_idx(i, j + 1)] - fields.v[mesh.v_idx(i, j)]) * dx;
            b_p[c] = -div_u_star;

            // Face Ouest (u_i, j)
            bool is_wall_W = (i == 1 && mesh.is_boundary_left &&
                             (bc.left.type == BCType::DIRICHLET || bc.left.type == BCType::FREE_SLIP)) ||
                             (is_u_face_in_obstacle(i, j) && get_u_obstacle_perm(i, j) <= 1.0e-12);
            if (!is_wall_W) {
                double rho_u = fields.rho_u[mesh.u_idx(i, j)];
                if (rho_u < 1.0e-12) rho_u = 1.0;
                a_W[c] = (dt * dy) / (rho_u * dx);
            }

            // Face Est (u_i+1, j)
            bool is_wall_E = (i == nx && mesh.is_boundary_right &&
                             (bc.right.type == BCType::DIRICHLET || bc.right.type == BCType::FREE_SLIP)) ||
                             (is_u_face_in_obstacle(i + 1, j) && get_u_obstacle_perm(i + 1, j) <= 1.0e-12);
            if (!is_wall_E) {
                double rho_u = fields.rho_u[mesh.u_idx(i + 1, j)];
                if (rho_u < 1.0e-12) rho_u = 1.0;
                a_E[c] = (dt * dy) / (rho_u * dx);
            }

            // Face Sud (v_i, j)
            bool is_wall_S = (j == 1 && mesh.is_boundary_bottom &&
                             (bc.bottom.type == BCType::DIRICHLET || bc.bottom.type == BCType::FREE_SLIP)) ||
                             (is_v_face_in_obstacle(i, j) && get_v_obstacle_perm(i, j) <= 1.0e-12);
            if (!is_wall_S) {
                double rho_v = fields.rho_v[mesh.v_idx(i, j)];
                if (rho_v < 1.0e-12) rho_v = 1.0;
                a_S[c] = (dt * dx) / (rho_v * dy);
            }

            // Face Nord (v_i, j+1)
            bool is_wall_N = (j == ny && mesh.is_boundary_top &&
                             (bc.top.type == BCType::DIRICHLET || bc.top.type == BCType::FREE_SLIP)) ||
                             (is_v_face_in_obstacle(i, j + 1) && get_v_obstacle_perm(i, j + 1) <= 1.0e-12);
            if (!is_wall_N) {
                double rho_v = fields.rho_v[mesh.v_idx(i, j + 1)];
                if (rho_v < 1.0e-12) rho_v = 1.0;
                a_N[c] = (dt * dx) / (rho_v * dy);
            }

            // Diagonale avec régularisation infinitésimale pour fixer la jauge de pression
            a_P[c] = a_W[c] + a_E[c] + a_S[c] + a_N[c] + 1.0e-12 * dvol;
        }
    }

    // Résolution de A_p * p = b_p par Gradient Conjugué Préconditionné SSOR (PCG)
    std::vector<double> p_sol(np, 0.0);
    // Initialisation avec la pression précédente
    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            p_sol[(j - 1) * nx + (i - 1)] = fields.p[mesh.cell_idx(i, j)];
        }
    }

    auto matvec_p = [&](const std::vector<double>& x, std::vector<double>& y) {
        y.assign(np, 0.0);
        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                int c = (j - 1) * nx + (i - 1);
                double val = a_P[c] * x[c];
                if (i > 1) val -= a_W[c] * x[c - 1];
                else if (bc.left.type == BCType::PERIODIC) val -= a_W[c] * x[(j - 1) * nx + (nx - 1)];

                if (i < nx) val -= a_E[c] * x[c + 1];
                else if (bc.right.type == BCType::PERIODIC) val -= a_E[c] * x[(j - 1) * nx];

                if (j > 1) val -= a_S[c] * x[c - nx];
                else if (bc.bottom.type == BCType::PERIODIC) val -= a_S[c] * x[(ny - 1) * nx + (i - 1)];

                if (j < ny) val -= a_N[c] * x[c + nx];
                else if (bc.top.type == BCType::PERIODIC) val -= a_N[c] * x[i - 1];

                y[c] = val;
            }
        }
    };

    auto apply_ssor_p = [&](const std::vector<double>& r, std::vector<double>& z) {
        z.assign(np, 0.0);
        // Descente avant (Forward sweep)
        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                int c = (j - 1) * nx + (i - 1);
                double val = r[c];
                if (i > 1) val += a_W[c] * z[c - 1];
                else if (bc.left.type == BCType::PERIODIC) val += a_W[c] * z[(j - 1) * nx + (nx - 1)];

                if (j > 1) val += a_S[c] * z[c - nx];
                else if (bc.bottom.type == BCType::PERIODIC) val += a_S[c] * z[(ny - 1) * nx + (i - 1)];

                z[c] = val / a_P[c];
            }
        }
        // Remontée arrière (Backward sweep)
        for (int j = ny; j >= 1; --j) {
            for (int i = nx; i >= 1; --i) {
                int c = (j - 1) * nx + (i - 1);
                double val = a_P[c] * z[c];
                if (i < nx) val += a_E[c] * z[c + 1];
                else if (bc.right.type == BCType::PERIODIC) val += a_E[c] * z[(j - 1) * nx];

                if (j < ny) val += a_N[c] * z[c + nx];
                else if (bc.top.type == BCType::PERIODIC) val += a_N[c] * z[i - 1];

                z[c] = val / a_P[c];
            }
        }
    };

    // Algorithme PCG
    std::vector<double> r_p(np, 0.0), Ap_p(np, 0.0);
    matvec_p(p_sol, Ap_p);

    for (int c = 0; c < np; ++c) {
        r_p[c] = b_p[c] - Ap_p[c];
    }
    double b_norm = MpiComm::global_norm2(mesh, b_p, np);
    if (b_norm < 1.0e-14) {
        MpiComm::sync_u(mesh, fields.u);
        MpiComm::sync_v(mesh, fields.v);
        MpiComm::apply_boundary_conditions(mesh, bc, fields, false);
        return iters_u;
    }

    double r_norm = MpiComm::global_norm2(mesh, r_p, np);

    int iters_p = 0;
    const double tol_p = 1.0e-7;
    const int max_iter_p = 1000;

    if (r_norm / b_norm > tol_p) {
        std::vector<double> z_p(np, 0.0);
        apply_ssor_p(r_p, z_p);
        std::vector<double> d_p = z_p;

        double rz_old = MpiComm::global_dot_product(mesh, r_p, z_p, np);

        for (int iter = 0; iter < max_iter_p; ++iter) {
            iters_p++;
            std::vector<double> Ad_p(np, 0.0);
            matvec_p(d_p, Ad_p);

            double dAd = MpiComm::global_dot_product(mesh, d_p, Ad_p, np);
            if (std::abs(dAd) < 1.0e-35) break;

            double alpha = rz_old / dAd;

            for (int c = 0; c < np; ++c) {
                p_sol[c] += alpha * d_p[c];
                r_p[c]   -= alpha * Ad_p[c];
            }
            r_norm = MpiComm::global_norm2(mesh, r_p, np);

            if (r_norm / b_norm <= tol_p) break;

            apply_ssor_p(r_p, z_p);

            double rz_new = MpiComm::global_dot_product(mesh, r_p, z_p, np);

            if (std::abs(rz_old) < 1.0e-35) break;
            double beta = rz_new / rz_old;
            rz_old = rz_new;

            for (int c = 0; c < np; ++c) {
                d_p[c] = z_p[c] + beta * d_p[c];
            }
        }
    }

    // Référence de pression à moyenne nulle
    double local_p_sum = 0.0;
    for (int c = 0; c < np; ++c) local_p_sum += p_sol[c];
    double p_total_sum = MpiComm::global_sum(mesh, local_p_sum);
    double p_mean = p_total_sum / (mesh.nx_global * mesh.ny_global);
    for (int c = 0; c < np; ++c) p_sol[c] -= p_mean;

    // Mise à jour de fields.p
    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            fields.p[mesh.cell_idx(i, j)] = p_sol[(j - 1) * nx + (i - 1)];
        }
    }
    MpiComm::sync_cell_scalar(mesh, fields.p);

    // =========================================================================
    // 3. Étape de Correction / Projection de Vitesse : u = u* - (dt/rho) * grad(p)
    // =========================================================================
    int u_nx = nx + (mesh.is_boundary_right ? 1 : 0);
    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= u_nx; ++i) {
            bool is_solid_obs = is_u_face_in_obstacle(i, j) && (get_u_obstacle_perm(i, j) <= 1.0e-12);
            bool is_wall = (i == 1 && mesh.is_boundary_left && (bc.left.type == BCType::DIRICHLET || bc.left.type == BCType::FREE_SLIP)) ||
                           (i == u_nx && mesh.is_boundary_right && (bc.right.type == BCType::DIRICHLET || bc.right.type == BCType::FREE_SLIP)) ||
                           is_solid_obs;
            if (is_wall) continue;

            double rho_u = fields.rho_u[mesh.u_idx(i, j)];
            if (rho_u < 1.0e-12) rho_u = 1.0;

            double p_w = (i > 1) ? fields.p[mesh.cell_idx(i - 1, j)] :
                         (bc.left.type == BCType::PERIODIC ? fields.p[mesh.cell_idx(nx, j)] : fields.p[mesh.cell_idx(1, j)]);
            double p_e = (i <= nx) ? fields.p[mesh.cell_idx(i, j)] :
                         (bc.right.type == BCType::PERIODIC ? fields.p[mesh.cell_idx(1, j)] : fields.p[mesh.cell_idx(nx, j)]);

            double grad_p_x = (p_e - p_w) / dx;
            fields.u[mesh.u_idx(i, j)] -= (dt / rho_u) * grad_p_x;
        }
    }

    int v_ny = ny + (mesh.is_boundary_top ? 1 : 0);
    for (int j = 1; j <= v_ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            bool is_solid_obs = is_v_face_in_obstacle(i, j) && (get_v_obstacle_perm(i, j) <= 1.0e-12);
            bool is_wall = (j == 1 && mesh.is_boundary_bottom && (bc.bottom.type == BCType::DIRICHLET || bc.bottom.type == BCType::FREE_SLIP)) ||
                           (j == v_ny && mesh.is_boundary_top && (bc.top.type == BCType::DIRICHLET || bc.top.type == BCType::FREE_SLIP)) ||
                           is_solid_obs;
            if (is_wall) continue;

            double rho_v = fields.rho_v[mesh.v_idx(i, j)];
            if (rho_v < 1.0e-12) rho_v = 1.0;

            double p_s = (j > 1) ? fields.p[mesh.cell_idx(i, j - 1)] :
                         (bc.bottom.type == BCType::PERIODIC ? fields.p[mesh.cell_idx(i, ny)] : fields.p[mesh.cell_idx(i, 1)]);
            double p_n = (j <= ny) ? fields.p[mesh.cell_idx(i, j)] :
                         (bc.top.type == BCType::PERIODIC ? fields.p[mesh.cell_idx(i, 1)] : fields.p[mesh.cell_idx(i, ny)]);

            double grad_p_y = (p_n - p_s) / dy;
            fields.v[mesh.v_idx(i, j)] -= (dt / rho_v) * grad_p_y;
        }
    }

    // Synchronisation des mailles fantômes et application des CL
    MpiComm::sync_u(mesh, fields.u);
    MpiComm::sync_v(mesh, fields.v);
    MpiComm::sync_cell_scalar(mesh, fields.p);
    MpiComm::apply_boundary_conditions(mesh, bc, fields, false);

    return iters_u + iters_p;
}

void NavierStokesSolver::assemble_preconditioner_blocks(const FlowFields& fields, double dt) {
    const double dx = mesh.dx;
    const double dy = mesh.dy;
    const double dvol = dx * dy;
    const double dt_safe = (dt > 1.0e-30) ? dt : 1.0;
    const bool use_conv = enable_convection && !(compressible && enable_ssp_rk3_momentum);
    const double alpha_time = (!enable_ssp_rk3_momentum && is_gear() && fields.has_nm1) ? 1.5 : 1.0;
    const double visc_elong_coeff = compressible ? (4.0 / 3.0) : 2.0;
    const bool is_al = is_augmented_lagrangian();
    const bool use_tens = (viscous_model == "TENSORIAL" && !fields.kappa_v.empty() && !fields.zeta_node.empty());
    const bool is_ab2 = (convective_linearization == "ADAMS_BASHFORTH" || convective_linearization == "AB2");
    const bool is_newton = is_newton_convection();
    const auto& u_ref = (is_ab2 && !fields.u_old.empty()) ? fields.u_old : fields.u;
    const auto& v_ref = (is_ab2 && !fields.v_old.empty()) ? fields.v_old : fields.v;

    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    const int u_nx = nx + (mesh.is_boundary_right ? 1 : 0);
    const int v_ny = ny + (mesh.is_boundary_top ? 1 : 0);

    // -------------------------------------------------------------------------
    // 1. Bloc vitesse Fu (faces verticales u) -> CSRMatrix Fuu + diag_u + halos
    // -------------------------------------------------------------------------
    diag_u.assign(n_owned_u, 1.0);
    std::fill(u_aW.begin(), u_aW.end(), 0.0);
    std::fill(u_aE.begin(), u_aE.end(), 0.0);
    std::fill(u_aS.begin(), u_aS.end(), 0.0);
    std::fill(u_aN.begin(), u_aN.end(), 0.0);
    std::fill(u_aP.begin(), u_aP.end(), 1.0);
    u_bnd_W.assign(n_owned_u, 0.0);
    u_bnd_E.assign(n_owned_u, 0.0);
    u_bnd_S.assign(n_owned_u, 0.0);
    u_bnd_N.assign(n_owned_u, 0.0);

    const size_t u_halo_sz = static_cast<size_t>((mesh.nx_ghost + 1) * mesh.ny_ghost);
    if (u_aP_halo_scratch.size() != u_halo_sz) {
        u_aP_halo_scratch.assign(u_halo_sz, 1.0);
    } else {
        std::fill(u_aP_halo_scratch.begin(), u_aP_halo_scratch.end(), 1.0);
    }

    std::vector<int> rows, cols;
    std::vector<double> vals;
    rows.reserve(static_cast<size_t>(n_owned_u) * 5);
    cols.reserve(static_cast<size_t>(n_owned_u) * 5);
    vals.reserve(static_cast<size_t>(n_owned_u) * 5);

    auto push_entry = [&](int r, int c, double v) {
        rows.push_back(r);
        cols.push_back(c);
        vals.push_back(v);
    };

    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= u_nx; ++i) {
            int dof = (j - 1) * u_nx + (i - 1);
            double rho_u = fields.rho_u[mesh.u_idx(i, j)];
            double Du = (alpha_time * rho_u / dt_safe) * dvol;
            if (Du <= 1.0e-30) Du = 1.0;

            bool is_solid_obs = is_u_face_in_obstacle(i, j) && (get_u_obstacle_perm(i, j) <= 1.0e-12);
            if (i == 1 && mesh.is_boundary_left) {
                diag_u[dof] = Du;
                u_aP[dof] = Du;
                u_aP_halo_scratch[mesh.u_idx(i, j)] = Du;
                push_entry(dof, dof, Du);
                if (bc.left.type == BCType::NEUMANN && u_nx >= 2) {
                    u_aE[dof] = Du;
                    push_entry(dof, dof + 1, -Du);
                }
                continue;
            }
            if (i == u_nx && mesh.is_boundary_right) {
                diag_u[dof] = Du;
                u_aP[dof] = Du;
                u_aP_halo_scratch[mesh.u_idx(i, j)] = Du;
                push_entry(dof, dof, Du);
                if (bc.right.type == BCType::NEUMANN && u_nx >= 2) {
                    u_aW[dof] = Du;
                    push_entry(dof, dof - 1, -Du);
                }
                continue;
            }
            if (is_solid_obs) {
                diag_u[dof] = Du;
                u_aP[dof] = Du;
                u_aP_halo_scratch[mesh.u_idx(i, j)] = Du;
                push_entry(dof, dof, Du);
                continue;
            }

            // Viscosite d'elongation et de cisaillement (Newtonien ou Tensoriel)
            double cE, cW, cN_raw, cS_raw;
            if (use_tens) {
                const int cE_i = mesh.cell_idx(i, j);
                const int cW_i = mesh.cell_idx(i - 1, j);
                const int nN_i = mesh.node_idx(i, j + 1);
                const int nS_i = mesh.node_idx(i, j);
                cE     = std::max(0.0, fields.kappa_v[cE_i] + fields.lambda_v[cE_i]) * (dy / dx);
                cW     = std::max(0.0, fields.kappa_v[cW_i] + fields.lambda_v[cW_i]) * (dy / dx);
                cN_raw = std::max(0.0, fields.zeta_node[nN_i] - fields.eta_node[nN_i]) * (dx / dy);
                cS_raw = std::max(0.0, fields.zeta_node[nS_i] - fields.eta_node[nS_i]) * (dx / dy);
            } else {
                cE = visc_elong_coeff * fields.mu[mesh.cell_idx(i, j)]     * (dy / dx);
                cW = visc_elong_coeff * fields.mu[mesh.cell_idx(i - 1, j)] * (dy / dx);
                cN_raw = fields.mu_node[mesh.node_idx(i, j + 1)] * (dx / dy);
                cS_raw = fields.mu_node[mesh.node_idx(i, j)]     * (dx / dy);
            }

            double cN_visc = cN_raw;
            double cS_visc = cS_raw;
            double diag_wall_y = 0.0;
            double cN_extra = 0.0;
            double cS_extra = 0.0;

            if (j == 1 && mesh.is_boundary_bottom) {
                if (bc.bottom.type == BCType::DIRICHLET) {
                    if (has_bottom_rough_log_wall() && !is_u_face_in_obstacle(i, j)) {
                        diag_wall_y += bottom_rough_log_coeff(fields, i);
                    } else if (ny >= 2) {
                        diag_wall_y += 3.0 * cS_raw;
                        cN_extra    += cS_raw / 3.0;
                    } else {
                        diag_wall_y += 2.0 * cS_raw;
                    }
                }
                cS_visc = 0.0;
            }
            if (j == ny && mesh.is_boundary_top) {
                if (bc.top.type == BCType::DIRICHLET) {
                    if (ny >= 2) {
                        diag_wall_y += 3.0 * cN_raw;
                        cS_extra    += cN_raw / 3.0;
                    } else {
                        diag_wall_y += 2.0 * cN_raw;
                    }
                }
                cN_visc = 0.0;
            }

            // Enveloppe M-matrice de la convection (stabilite SSOR/GS quel que soit Pe)
            double conv_diag = 0.0, conv_W = 0.0, conv_E = 0.0, conv_S = 0.0, conv_N = 0.0;
            if (use_conv) {
                double F_E = 0.0, F_W = 0.0, F_N = 0.0, F_S = 0.0;
                compute_u_conv_fluxes(mesh, fields, is_ab2, u_ref, v_ref, i, j, dx, dy, F_E, F_W, F_N, F_S);
                conv_diag = rho_u * (std::max(F_E, 0.0) + std::max(-F_W, 0.0) +
                                     std::max(F_N, 0.0) + std::max(-F_S, 0.0));
                conv_E = rho_u * std::max(-F_E, 0.0);
                conv_W = rho_u * std::max(F_W, 0.0);
                conv_N = (j == ny && mesh.is_boundary_top)    ? 0.0 : rho_u * std::max(-F_N, 0.0);
                conv_S = (j == 1  && mesh.is_boundary_bottom) ? 0.0 : rho_u * std::max(F_S, 0.0);
            }

            double al_E = 0.0, al_W = 0.0;
            if (is_al) {
                double r_E = (adaptative_al && !fields.r_aal.empty()) ? fields.r_aal[mesh.cell_idx(i, j)]     : r_al;
                double r_W = (adaptative_al && !fields.r_aal.empty()) ? fields.r_aal[mesh.cell_idx(i - 1, j)] : r_al;
                al_E = r_E * (dy / dx);
                al_W = r_W * (dy / dx);
            }

            double brink = get_u_brinkman_coeff(fields, i, j, dvol);

            double newt = 0.0;
            if (use_conv && is_newton) {
                double du_dx = (fields.u[mesh.u_idx(i + 1, j)] - fields.u[mesh.u_idx(i - 1, j)]) / (2.0 * dx);
                newt = rho_u * std::max(0.0, du_dx) * dvol;
            }

            double off_W = cW + conv_W + al_W;
            double off_E = cE + conv_E + al_E;
            double off_S = cS_visc + conv_S + cS_extra;
            double off_N = cN_visc + conv_N + cN_extra;

            double aP = Du + diag_wall_y + conv_diag + brink + newt +
                        cW + cE + cS_visc + cN_visc + al_W + al_E;
            if (aP <= 1.0e-15) aP = 1.0;

            diag_u[dof] = aP;
            u_aW[dof] = off_W;
            u_aE[dof] = off_E;
            u_aS[dof] = off_S;
            u_aN[dof] = off_N;
            u_aP[dof] = aP;
            u_aP_halo_scratch[mesh.u_idx(i, j)] = aP;

            push_entry(dof, dof, aP);
            if (off_W != 0.0) {
                if (i > 1) push_entry(dof, dof - 1, -off_W);
                else if (!mesh.is_boundary_left) u_bnd_W[dof] = off_W;
            }
            if (off_E != 0.0) {
                if (i < u_nx) push_entry(dof, dof + 1, -off_E);
                else if (!mesh.is_boundary_right) u_bnd_E[dof] = off_E;
            }
            if (off_S != 0.0) {
                if (j > 1) push_entry(dof, dof - u_nx, -off_S);
                else if (!mesh.is_boundary_bottom) u_bnd_S[dof] = off_S;
            }
            if (off_N != 0.0) {
                if (j < ny) push_entry(dof, dof + u_nx, -off_N);
                else if (!mesh.is_boundary_top) u_bnd_N[dof] = off_N;
            }
        }
    }
    Fuu.set_from_triplets(n_owned_u, n_owned_u, rows, cols, vals);
    MpiComm::sync_u(mesh, u_aP_halo_scratch);

    // -------------------------------------------------------------------------
    // 2. Bloc vitesse Fv (faces horizontales v) -> CSRMatrix Fvv + diag_v + halos
    // -------------------------------------------------------------------------
    diag_v.assign(n_owned_v, 1.0);
    std::fill(v_aW.begin(), v_aW.end(), 0.0);
    std::fill(v_aE.begin(), v_aE.end(), 0.0);
    std::fill(v_aS.begin(), v_aS.end(), 0.0);
    std::fill(v_aN.begin(), v_aN.end(), 0.0);
    std::fill(v_aP.begin(), v_aP.end(), 1.0);
    v_bnd_W.assign(n_owned_v, 0.0);
    v_bnd_E.assign(n_owned_v, 0.0);
    v_bnd_S.assign(n_owned_v, 0.0);
    v_bnd_N.assign(n_owned_v, 0.0);

    const size_t v_halo_sz = static_cast<size_t>(mesh.nx_ghost * (mesh.ny_ghost + 1));
    if (v_aP_halo_scratch.size() != v_halo_sz) {
        v_aP_halo_scratch.assign(v_halo_sz, 1.0);
    } else {
        std::fill(v_aP_halo_scratch.begin(), v_aP_halo_scratch.end(), 1.0);
    }

    rows.clear();
    cols.clear();
    vals.clear();
    rows.reserve(static_cast<size_t>(n_owned_v) * 5);
    cols.reserve(static_cast<size_t>(n_owned_v) * 5);
    vals.reserve(static_cast<size_t>(n_owned_v) * 5);

    for (int j = 1; j <= v_ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            int dof = (j - 1) * nx + (i - 1);
            double rho_v = fields.rho_v[mesh.v_idx(i, j)];
            double Dv = (alpha_time * rho_v / dt_safe) * dvol;
            if (Dv <= 1.0e-30) Dv = 1.0;

            bool is_solid_obs = is_v_face_in_obstacle(i, j) && (get_v_obstacle_perm(i, j) <= 1.0e-12);
            bool is_wall = (j == 1 && mesh.is_boundary_bottom && (bc.bottom.type == BCType::DIRICHLET || bc.bottom.type == BCType::FREE_SLIP)) ||
                           (j == v_ny && mesh.is_boundary_top && (bc.top.type == BCType::DIRICHLET || bc.top.type == BCType::FREE_SLIP)) ||
                           is_solid_obs;
            if (is_wall) {
                diag_v[dof] = Dv;
                v_aP[dof] = Dv;
                v_aP_halo_scratch[mesh.v_idx(i, j)] = Dv;
                push_entry(dof, dof, Dv);
                continue;
            }
            if (j == 1 && mesh.is_boundary_bottom && bc.bottom.type == BCType::NEUMANN && v_ny >= 2) {
                diag_v[dof] = Dv;
                v_aN[dof] = Dv;
                v_aP[dof] = Dv;
                v_aP_halo_scratch[mesh.v_idx(i, j)] = Dv;
                push_entry(dof, dof, Dv);
                push_entry(dof, dof + nx, -Dv);
                continue;
            }
            if (j == v_ny && mesh.is_boundary_top && bc.top.type == BCType::NEUMANN && v_ny >= 2) {
                diag_v[dof] = Dv;
                v_aS[dof] = Dv;
                v_aP[dof] = Dv;
                v_aP_halo_scratch[mesh.v_idx(i, j)] = Dv;
                push_entry(dof, dof, Dv);
                push_entry(dof, dof - nx, -Dv);
                continue;
            }

            // Viscosite d'elongation et de cisaillement (Newtonien ou Tensoriel)
            double cN, cS, cE_raw, cW_raw;
            if (use_tens) {
                const int cN_i = mesh.cell_idx(i, j);
                const int cS_i = mesh.cell_idx(i, j - 1);
                const int nE_i = mesh.node_idx(i + 1, j);
                const int nW_i = mesh.node_idx(i, j);
                cN     = std::max(0.0, fields.kappa_v[cN_i] + fields.lambda_v[cN_i]) * (dx / dy);
                cS     = std::max(0.0, fields.kappa_v[cS_i] + fields.lambda_v[cS_i]) * (dx / dy);
                cE_raw = std::max(0.0, fields.zeta_node[nE_i] - fields.eta_node[nE_i]) * (dy / dx);
                cW_raw = std::max(0.0, fields.zeta_node[nW_i] - fields.eta_node[nW_i]) * (dy / dx);
            } else {
                cN = visc_elong_coeff * fields.mu[mesh.cell_idx(i, j)]     * (dx / dy);
                cS = visc_elong_coeff * fields.mu[mesh.cell_idx(i, j - 1)] * (dx / dy);
                cE_raw = fields.mu_node[mesh.node_idx(i + 1, j)] * (dy / dx);
                cW_raw = fields.mu_node[mesh.node_idx(i, j)]     * (dy / dx);
            }

            double cE_visc = cE_raw;
            double cW_visc = cW_raw;
            double diag_wall_x = 0.0;

            if (i == 1 && mesh.is_boundary_left) {
                if (bc.left.type == BCType::DIRICHLET) {
                    diag_wall_x += 2.0 * cW_raw;
                }
                cW_visc = 0.0;
            }
            if (i == nx && mesh.is_boundary_right) {
                if (bc.right.type == BCType::DIRICHLET) {
                    diag_wall_x += 2.0 * cE_raw;
                }
                cE_visc = 0.0;
            }

            double conv_diag = 0.0, conv_W = 0.0, conv_E = 0.0, conv_S = 0.0, conv_N = 0.0;
            if (use_conv) {
                double F_E = 0.0, F_W = 0.0, F_N = 0.0, F_S = 0.0;
                compute_v_conv_fluxes(mesh, fields, is_ab2, u_ref, v_ref, i, j, dx, dy, F_E, F_W, F_N, F_S);
                conv_diag = rho_v * (std::max(F_E, 0.0) + std::max(-F_W, 0.0) +
                                     std::max(F_N, 0.0) + std::max(-F_S, 0.0));
                conv_E = (i == nx && mesh.is_boundary_right) ? 0.0 : rho_v * std::max(-F_E, 0.0);
                conv_W = (i == 1  && mesh.is_boundary_left)  ? 0.0 : rho_v * std::max(F_W, 0.0);
                conv_N = rho_v * std::max(-F_N, 0.0);
                conv_S = rho_v * std::max(F_S, 0.0);
            }

            double al_N = 0.0, al_S = 0.0;
            if (is_al) {
                double r_N = (adaptative_al && !fields.r_aal.empty()) ? fields.r_aal[mesh.cell_idx(i, j)]     : r_al;
                double r_S = (adaptative_al && !fields.r_aal.empty()) ? fields.r_aal[mesh.cell_idx(i, j - 1)] : r_al;
                al_N = r_N * (dx / dy);
                al_S = r_S * (dx / dy);
            }

            double brink = get_v_brinkman_coeff(fields, i, j, dvol);

            double newt = 0.0;
            if (use_conv && is_newton) {
                double dv_dy = (fields.v[mesh.v_idx(i, j + 1)] - fields.v[mesh.v_idx(i, j - 1)]) / (2.0 * dy);
                newt = rho_v * std::max(0.0, dv_dy) * dvol;
            }

            double off_W = cW_visc + conv_W;
            double off_E = cE_visc + conv_E;
            double off_S = cS + conv_S + al_S;
            double off_N = cN + conv_N + al_N;

            double aP = Dv + diag_wall_x + conv_diag + brink + newt +
                        cW_visc + cE_visc + cS + cN + al_S + al_N;
            if (aP <= 1.0e-15) aP = 1.0;

            diag_v[dof] = aP;
            v_aW[dof] = off_W;
            v_aE[dof] = off_E;
            v_aS[dof] = off_S;
            v_aN[dof] = off_N;
            v_aP[dof] = aP;
            v_aP_halo_scratch[mesh.v_idx(i, j)] = aP;

            push_entry(dof, dof, aP);
            if (off_W != 0.0) {
                if (i > 1) push_entry(dof, dof - 1, -off_W);
                else if (!mesh.is_boundary_left) v_bnd_W[dof] = off_W;
            }
            if (off_E != 0.0) {
                if (i < nx) push_entry(dof, dof + 1, -off_E);
                else if (!mesh.is_boundary_right) v_bnd_E[dof] = off_E;
            }
            if (off_S != 0.0) {
                if (j > 1) push_entry(dof, dof - nx, -off_S);
                else if (!mesh.is_boundary_bottom) v_bnd_S[dof] = off_S;
            }
            if (off_N != 0.0) {
                if (j < v_ny) push_entry(dof, dof + nx, -off_N);
                else if (!mesh.is_boundary_top) v_bnd_N[dof] = off_N;
            }
        }
    }
    Fvv.set_from_triplets(n_owned_v, n_owned_v, rows, cols, vals);
    MpiComm::sync_v(mesh, v_aP_halo_scratch);

    // -------------------------------------------------------------------------
    // 3. Complément de Schur S = D * diag(F)^{-1} * G + C_p -> SchurLaplace CSR
    // -------------------------------------------------------------------------
    if (is_monolithic()) {
        diag_p.assign(n_owned_p, 1.0);
        std::fill(schur_aW.begin(), schur_aW.end(), 0.0);
        std::fill(schur_aE.begin(), schur_aE.end(), 0.0);
        std::fill(schur_aS.begin(), schur_aS.end(), 0.0);
        std::fill(schur_aN.begin(), schur_aN.end(), 0.0);
        std::fill(schur_aP.begin(), schur_aP.end(), 1.0);
        std::fill(pcd_aW.begin(), pcd_aW.end(), 0.0);
        std::fill(pcd_aE.begin(), pcd_aE.end(), 0.0);
        std::fill(pcd_aS.begin(), pcd_aS.end(), 0.0);
        std::fill(pcd_aN.begin(), pcd_aN.end(), 0.0);
        std::fill(pcd_aP.begin(), pcd_aP.end(), 1.0);
        schur_bnd_W.assign(n_owned_p, 0.0);
        schur_bnd_E.assign(n_owned_p, 0.0);
        schur_bnd_S.assign(n_owned_p, 0.0);
        schur_bnd_N.assign(n_owned_p, 0.0);

        rows.clear();
        cols.clear();
        vals.clear();
        rows.reserve(static_cast<size_t>(n_owned_p) * 5);
        cols.reserve(static_cast<size_t>(n_owned_p) * 5);
        vals.reserve(static_cast<size_t>(n_owned_p) * 5);

        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                int c = (j - 1) * nx + (i - 1);
                double aW = 0.0, aE = 0.0, aS = 0.0, aN = 0.0;
                double pw = 0.0, pe = 0.0, ps = 0.0, pn = 0.0;

                bool is_wall_W = (i == 1 && mesh.is_boundary_left &&
                                  (bc.left.type == BCType::DIRICHLET || bc.left.type == BCType::FREE_SLIP)) ||
                                 (is_u_face_in_obstacle(i, j) && get_u_obstacle_perm(i, j) <= 1.0e-12);
                if (!is_wall_W) {
                    double Du = u_aP_halo_scratch[mesh.u_idx(i, j)];
                    aW = (dy * dy) / std::max(1.0e-30, Du);
                    pw = (dy / dx) / std::max(1.0e-12, fields.rho_u[mesh.u_idx(i, j)]);
                }

                bool is_wall_E = (i == nx && mesh.is_boundary_right &&
                                  (bc.right.type == BCType::DIRICHLET || bc.right.type == BCType::FREE_SLIP)) ||
                                 (is_u_face_in_obstacle(i + 1, j) && get_u_obstacle_perm(i + 1, j) <= 1.0e-12);
                if (!is_wall_E) {
                    double Du = u_aP_halo_scratch[mesh.u_idx(i + 1, j)];
                    aE = (dy * dy) / std::max(1.0e-30, Du);
                    pe = (dy / dx) / std::max(1.0e-12, fields.rho_u[mesh.u_idx(i + 1, j)]);
                }

                bool is_wall_S = (j == 1 && mesh.is_boundary_bottom &&
                                  (bc.bottom.type == BCType::DIRICHLET || bc.bottom.type == BCType::FREE_SLIP)) ||
                                 (is_v_face_in_obstacle(i, j) && get_v_obstacle_perm(i, j) <= 1.0e-12);
                if (!is_wall_S) {
                    double Dv = v_aP_halo_scratch[mesh.v_idx(i, j)];
                    aS = (dx * dx) / std::max(1.0e-30, Dv);
                    ps = (dx / dy) / std::max(1.0e-12, fields.rho_v[mesh.v_idx(i, j)]);
                }

                bool is_wall_N = (j == ny && mesh.is_boundary_top &&
                                  (bc.top.type == BCType::DIRICHLET || bc.top.type == BCType::FREE_SLIP)) ||
                                 (is_v_face_in_obstacle(i, j + 1) && get_v_obstacle_perm(i, j + 1) <= 1.0e-12);
                if (!is_wall_N) {
                    double Dv = v_aP_halo_scratch[mesh.v_idx(i, j + 1)];
                    aN = (dx * dx) / std::max(1.0e-30, Dv);
                    pn = (dx / dy) / std::max(1.0e-12, fields.rho_v[mesh.v_idx(i, j + 1)]);
                }

                int c_glob = mesh.cell_idx(i, j);
                double chi = (fields.chi_T.size() > (size_t)c_glob) ? fields.chi_T[c_glob] : 0.0;
                double diag_comp = (compressible ? (chi / dt_safe) : 0.0) * dvol;
                double reg_p = (mesh.rank == 0 && i == 1 && j == 1 && !compressible)
                               ? (1.0e-10 * dvol)
                               : (1.0e-12 * dvol);
                double aP = aW + aE + aS + aN + diag_comp + reg_p;
                if (aP <= 1.0e-30) aP = 1.0e-12 * dvol;
                double paP = pw + pe + ps + pn + std::max(1.0e-12 * dvol, reg_p);

                schur_aW[c] = aW; schur_aE[c] = aE; schur_aS[c] = aS; schur_aN[c] = aN; schur_aP[c] = aP;
                pcd_aW[c]   = pw; pcd_aE[c]   = pe; pcd_aS[c]   = ps; pcd_aN[c]   = pn; pcd_aP[c]   = paP;

                diag_p[c] = aP;
                push_entry(c, c, aP);

                if (aW != 0.0) {
                    if (i > 1) push_entry(c, c - 1, -aW);
                    else if (!mesh.is_boundary_left) schur_bnd_W[c] = aW;
                }
                if (aE != 0.0) {
                    if (i < nx) push_entry(c, c + 1, -aE);
                    else if (!mesh.is_boundary_right) schur_bnd_E[c] = aE;
                }
                if (aS != 0.0) {
                    if (j > 1) push_entry(c, c - nx, -aS);
                    else if (!mesh.is_boundary_bottom) schur_bnd_S[c] = aS;
                }
                if (aN != 0.0) {
                    if (j < ny) push_entry(c, c + nx, -aN);
                    else if (!mesh.is_boundary_top) schur_bnd_N[c] = aN;
                }
            }
        }
        SchurLaplace.set_from_triplets(n_owned_p, n_owned_p, rows, cols, vals);

        if (schur_mg.is_init) {
            schur_mg.update_operator(schur_aW, schur_aE, schur_aS, schur_aN, schur_aP);
        }
        if (pcd_mg.is_init) {
            pcd_mg.update_operator(pcd_aW, pcd_aE, pcd_aS, pcd_aN, pcd_aP);
        }
        if (u_mg.is_init && v_mg.is_init) {
            for (int j = 1; j <= ny; ++j) {
                for (int i = 1; i <= nx; ++i) {
                    const int c = (j - 1) * nx + (i - 1);
                    const int u_dof = (j - 1) * u_nx + (i - 1);
                    mg_aW[c] = u_aW[u_dof]; mg_aE[c] = u_aE[u_dof];
                    mg_aS[c] = u_aS[u_dof]; mg_aN[c] = u_aN[u_dof];
                    mg_aP[c] = u_aP[u_dof];
                    if (i == nx && mesh.is_boundary_right) {
                        if (bc.right.type == BCType::NEUMANN) {
                            mg_aP[c] = std::max(1.0e-15, mg_aP[c] - mg_aE[c]);
                        }
                        mg_aE[c] = 0.0;
                    }
                }
            }
            u_mg.update_operator(mg_aW, mg_aE, mg_aS, mg_aN, mg_aP);

            for (int j = 1; j <= ny; ++j) {
                for (int i = 1; i <= nx; ++i) {
                    const int c = (j - 1) * nx + (i - 1);
                    mg_aW[c] = v_aW[c]; mg_aE[c] = v_aE[c];
                    mg_aS[c] = v_aS[c]; mg_aN[c] = v_aN[c];
                    mg_aP[c] = v_aP[c];
                    if (j == ny && mesh.is_boundary_top) {
                        if (bc.top.type == BCType::NEUMANN) {
                            mg_aP[c] = std::max(1.0e-15, mg_aP[c] - mg_aN[c]);
                        }
                        mg_aN[c] = 0.0;
                    }
                }
            }
            v_mg.update_operator(mg_aW, mg_aE, mg_aS, mg_aN, mg_aP);
        }
    } else {
        SchurLaplace.init(0, 0);
        diag_p.clear();
        schur_bnd_W.clear();
        schur_bnd_E.clear();
        schur_bnd_S.clear();
        schur_bnd_N.clear();
    }
}

void NavierStokesSolver::solve_energy(FlowFields& fields, double dt) const {
    // Évaluation de la condition de contrôle
    if (!enable_energy) return;

    // Échange des halos MPI pour les champs transportés et physiques
    MpiComm::sync_u(mesh, fields.u);
    MpiComm::sync_v(mesh, fields.v);
    MpiComm::sync_cell_scalar(mesh, fields.rho);
    MpiComm::sync_cell_scalar(mesh, fields.T);
    MpiComm::apply_thermal_boundary_conditions(mesh, bc, fields);

    // Déclaration de variable typée
    int nx = mesh.nx_local;
    // Déclaration de variable typée
    int ny = mesh.ny_local;
    // Déclaration de variable typée
    int n_cells = nx * ny;

    // Déclaration de variable typée
    double dx = mesh.dx;
    // Déclaration de variable typée
    double dy = mesh.dy;
    // Déclaration de variable typée
    double dvol = dx * dy;
    // Déclaration de variable typée


    // Calcul et assignation numérique
    auto cell_dof = [&](int i, int j) {
        // Retour de fonction
        return (j - 1) * nx + (i - 1);
    };

    // Déclaration de variable typée
    std::vector<int> rows;
    // Déclaration de variable typée
    std::vector<int> cols;
    // Déclaration de variable typée
    std::vector<double> vals;
    // Déclaration de variable typée
    std::vector<double> rhs(n_cells, 0.0);
    // Déclaration de variable typée
    std::vector<double> T_sol(n_cells, 0.0);
    // Coefficients de couplage aux interfaces inter-domaines MPI / périodiques
    std::vector<double> bnd_W(n_cells, 0.0);
    std::vector<double> bnd_E(n_cells, 0.0);
    std::vector<double> bnd_S(n_cells, 0.0);
    std::vector<double> bnd_N(n_cells, 0.0);

    std::vector<double> k_eff;
    const bool use_turb_k = (turbulence.enabled && !fields.mu_t.empty());
    if (use_turb_k) {
        const double inv_prt = 1.0 / std::max(1.0e-6, turbulence.Pr_t);
        k_eff.resize(fields.T.size(), k_thermal);
        for (size_t k = 0; k < fields.T.size(); ++k) {
            k_eff[k] = k_thermal + Cp * fields.mu_t[k] * inv_prt;
        }
        MpiComm::sync_cell_scalar(mesh, k_eff);
    }
    auto face_k = [&](int c1, int c2) -> double {
        if (!use_turb_k) return k_thermal;
        double k1 = k_eff[c1], k2 = k_eff[c2];
        double denom = k1 + k2;
        return (denom > 1.0e-30) ? (2.0 * k1 * k2 / denom) : 0.0;
    };

    // Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
    for (int j = 1; j <= ny; ++j) {
        // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
        for (int i = 1; i <= nx; ++i) {
            // Déclaration de variable typée
            int c_dof = cell_dof(i, j);
            // Calcul et assignation numérique
            T_sol[c_dof] = fields.T[mesh.cell_idx(i, j)];

            double rho_loc = fields.rho[mesh.cell_idx(i, j)];
            double a_c = (rho_loc * Cp / dt) * dvol;
            rhs[c_dof] = a_c * fields.T[mesh.cell_idx(i, j)];

            // Flux x-Est
            double u_e = fields.u[mesh.u_idx(i + 1, j)];
            double d_e = face_k(mesh.cell_idx(i, j), mesh.cell_idx(i + 1, j)) * dy / dx;
            double rho_e = (i < nx || !mesh.is_boundary_right) ? 0.5 * (rho_loc + fields.rho[mesh.cell_idx(i + 1, j)]) : rho_loc;
            double conv_e = rho_e * Cp * u_e * dy * 0.5;

            // Flux x-Ouest
            double u_w = fields.u[mesh.u_idx(i, j)];
            double d_w = face_k(mesh.cell_idx(i, j), mesh.cell_idx(i - 1, j)) * dy / dx;
            double rho_w = (i > 1 || !mesh.is_boundary_left) ? 0.5 * (fields.rho[mesh.cell_idx(i - 1, j)] + rho_loc) : rho_loc;
            double conv_w = rho_w * Cp * u_w * dy * 0.5;

            // Flux y-Nord
            double v_n = fields.v[mesh.v_idx(i, j + 1)];
            double d_n = face_k(mesh.cell_idx(i, j), mesh.cell_idx(i, j + 1)) * dx / dy;
            double rho_n = (j < ny || !mesh.is_boundary_top) ? 0.5 * (rho_loc + fields.rho[mesh.cell_idx(i, j + 1)]) : rho_loc;
            double conv_n = rho_n * Cp * v_n * dx * 0.5;

            // Flux y-Sud
            double v_s = fields.v[mesh.v_idx(i, j)];
            double d_s = face_k(mesh.cell_idx(i, j), mesh.cell_idx(i, j - 1)) * dx / dy;
            double rho_s = (j > 1 || !mesh.is_boundary_bottom) ? 0.5 * (fields.rho[mesh.cell_idx(i, j - 1)] + rho_loc) : rho_loc;
            double conv_s = rho_s * Cp * v_s * dx * 0.5;

            // Voisin Est
            if (i < nx) {
                // Calcul et assignation numérique
                a_c += d_e + conv_e;
                rows.push_back(c_dof);
                cols.push_back(cell_dof(i + 1, j));
                vals.push_back(-d_e + conv_e);
            } else if (mesh.is_boundary_right) {
                // Évaluation de la condition de contrôle
                if (bc.right.T_type == BCType::DIRICHLET) {
                    // Calcul et assignation numérique
                    a_c += 2.0 * d_e;
                    // Calcul et assignation numérique
                    rhs[c_dof] += 2.0 * d_e * bc.right.T_val;
                }
            } else {
                // Interface inter-domaines MPI ou périodique : couplage implicite via halo
                a_c += d_e + conv_e;
                bnd_E[c_dof] = -d_e + conv_e;
            }

            // Voisin Ouest
            if (i > 1) {
                // Calcul et assignation numérique
                a_c += d_w - conv_w;
                rows.push_back(c_dof);
                cols.push_back(cell_dof(i - 1, j));
                vals.push_back(-d_w - conv_w);
            } else if (mesh.is_boundary_left) {
                // Évaluation de la condition de contrôle
                if (bc.left.T_type == BCType::DIRICHLET) {
                    // Calcul et assignation numérique
                    a_c += 2.0 * d_w;
                    // Calcul et assignation numérique
                    rhs[c_dof] += 2.0 * d_w * bc.left.T_val;
                }
            } else {
                a_c += d_w - conv_w;
                bnd_W[c_dof] = -d_w - conv_w;
            }

            // Voisin Nord
            if (j < ny) {
                // Calcul et assignation numérique
                a_c += d_n + conv_n;
                rows.push_back(c_dof);
                cols.push_back(cell_dof(i, j + 1));
                vals.push_back(-d_n + conv_n);
            } else if (mesh.is_boundary_top) {
                // Évaluation de la condition de contrôle
                if (bc.top.T_type == BCType::DIRICHLET) {
                    // Calcul et assignation numérique
                    a_c += 2.0 * d_n;
                    // Calcul et assignation numérique
                    rhs[c_dof] += 2.0 * d_n * bc.top.T_val;
                }
            } else {
                a_c += d_n + conv_n;
                bnd_N[c_dof] = -d_n + conv_n;
            }

            // Voisin Sud
            if (j > 1) {
                // Calcul et assignation numérique
                a_c += d_s - conv_s;
                rows.push_back(c_dof);
                cols.push_back(cell_dof(i, j - 1));
                vals.push_back(-d_s - conv_s);
            } else if (mesh.is_boundary_bottom) {
                // Évaluation de la condition de contrôle
                if (bc.bottom.T_type == BCType::DIRICHLET) {
                    // Calcul et assignation numérique
                    a_c += 2.0 * d_s;
                    // Calcul et assignation numérique
                    rhs[c_dof] += 2.0 * d_s * bc.bottom.T_val;
                }
            } else {
                a_c += d_s - conv_s;
                bnd_S[c_dof] = -d_s - conv_s;
            }

            rows.push_back(c_dof);
            cols.push_back(c_dof);
            vals.push_back(a_c);
        }
    }

    CSRMatrix A;
    A.set_from_triplets(n_cells, n_cells, rows, cols, vals);

    const bool need_sync = (mesh.num_procs > 1) ||
                           !mesh.is_boundary_left || !mesh.is_boundary_right ||
                           !mesh.is_boundary_bottom || !mesh.is_boundary_top;
    std::vector<double> x_halo(need_sync ? fields.T.size() : 0, 0.0);

    // Produit matrice-vecteur global avec échange des halos MPI aux interfaces internes
    auto matvec_T = [&](const std::vector<double>& x_vec, std::vector<double>& y_vec) {
        A.matvec(x_vec, y_vec);
        if (!need_sync) return;
        for (int j = 1; j <= ny; ++j) {
            x_halo[mesh.cell_idx(1, j)]  = x_vec[cell_dof(1, j)];
            x_halo[mesh.cell_idx(nx, j)] = x_vec[cell_dof(nx, j)];
        }
        for (int i = 1; i <= nx; ++i) {
            x_halo[mesh.cell_idx(i, 1)]  = x_vec[cell_dof(i, 1)];
            x_halo[mesh.cell_idx(i, ny)] = x_vec[cell_dof(i, ny)];
        }
        MpiComm::sync_cell_scalar(mesh, x_halo);
        for (int j = 1; j <= ny; ++j) {
            if (!mesh.is_boundary_left) {
                int c = cell_dof(1, j);
                y_vec[c] += bnd_W[c] * x_halo[mesh.cell_idx(0, j)];
            }
            if (!mesh.is_boundary_right) {
                int c = cell_dof(nx, j);
                y_vec[c] += bnd_E[c] * x_halo[mesh.cell_idx(nx + 1, j)];
            }
        }
        for (int i = 1; i <= nx; ++i) {
            if (!mesh.is_boundary_bottom) {
                int c = cell_dof(i, 1);
                y_vec[c] += bnd_S[c] * x_halo[mesh.cell_idx(i, 0)];
            }
            if (!mesh.is_boundary_top) {
                int c = cell_dof(i, ny);
                y_vec[c] += bnd_N[c] * x_halo[mesh.cell_idx(i, ny + 1)];
            }
        }
    };

    // Solveur BiCGSTAB avec préconditionnement Jacobi
    std::vector<double> r = rhs;
    // Déclaration de variable typée
    std::vector<double> Ax(n_cells, 0.0);
    matvec_T(T_sol, Ax);
    // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
    for (int i = 0; i < n_cells; ++i) r[i] -= Ax[i];

    // Déclaration de variable typée
    std::vector<double> r0_hat = r;
    // Déclaration de variable typée
    std::vector<double> p = r;
    // Déclaration de variable typée
    std::vector<double> v(n_cells, 0.0);
    // Déclaration de variable typée
    std::vector<double> s(n_cells, 0.0);
    // Déclaration de variable typée
    std::vector<double> t(n_cells, 0.0);
    // Déclaration de variable typée
    std::vector<double> y_prec(n_cells, 0.0);
    // Déclaration de variable typée
    std::vector<double> z_prec(n_cells, 0.0);

    // Déclaration de variable typée
    double rho_old = 1.0;
    // Déclaration de variable typée
    double alpha = 1.0;
    // Déclaration de variable typée
    double omega = 1.0;

    // Déclaration de variable typée
    double res_init = MpiComm::global_norm2(mesh, r, n_cells);
    // Évaluation de la condition de contrôle
    if (res_init > 1e-13) {
        // Déclaration de variable typée
        int max_it = 500;
        // Boucle d'itération algorithmique
        for (int iter = 0; iter < max_it; ++iter) {
            // Déclaration de variable typée
            double rho_new = MpiComm::global_dot_product(mesh, r0_hat, r, n_cells);
            // Évaluation de la condition de contrôle
            if (std::abs(rho_new) < 1e-30) break;

            // Évaluation de la condition de contrôle
            if (iter > 0) {
                // Déclaration de variable typée
                double beta_param = (rho_new / rho_old) * (alpha / omega);
                // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
                for (int i = 0; i < n_cells; ++i) {
                    // Calcul et assignation numérique
                    p[i] = r[i] + beta_param * (p[i] - omega * v[i]);
                }
            } else {
                // Calcul et assignation numérique
                p = r;
            }

            // Préconditionnement Jacobi : y = D^{-1} p
            for (int i = 0; i < n_cells; ++i) y_prec[i] = p[i] / A.diag[i];
            matvec_T(y_prec, v);

            // Déclaration de variable typée
            double r0v = MpiComm::global_dot_product(mesh, r0_hat, v, n_cells);
            // Évaluation de la condition de contrôle
            if (std::abs(r0v) < 1e-30) break;
            // Calcul et assignation numérique
            alpha = rho_new / r0v;

            // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
            for (int i = 0; i < n_cells; ++i) s[i] = r[i] - alpha * v[i];
            // Déclaration de variable typée
            double s_norm = MpiComm::global_norm2(mesh, s, n_cells);
            // Évaluation de la condition de contrôle
            if (s_norm / res_init < 1e-8) {
                // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
                for (int i = 0; i < n_cells; ++i) T_sol[i] += alpha * y_prec[i];
                break;
            }

            // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
            for (int i = 0; i < n_cells; ++i) z_prec[i] = s[i] / A.diag[i];
            matvec_T(z_prec, t);

            // Déclaration de variable typée
            double tt = MpiComm::global_dot_product(mesh, t, t, n_cells);
            double ts = MpiComm::global_dot_product(mesh, t, s, n_cells);
            // Calcul et assignation numérique
            omega = (tt > 1e-30) ? (ts / tt) : 0.0;

            // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
            for (int i = 0; i < n_cells; ++i) {
                // Calcul et assignation numérique
                T_sol[i] += alpha * y_prec[i] + omega * z_prec[i];
                // Calcul et assignation numérique
                r[i] = s[i] - omega * t[i];
            }

            // Calcul et assignation numérique
            rho_old = rho_new;

            // Déclaration de variable typée
            double r_norm = MpiComm::global_norm2(mesh, r, n_cells);
            // Évaluation de la condition de contrôle
            if (r_norm / res_init < 1e-8) break;
        }
    }

    // Réinjecter T_sol dans fields.T
    for (int j = 1; j <= ny; ++j) {
        // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
        for (int i = 1; i <= nx; ++i) {
            // Calcul de la résolution géométrique de cellule
            fields.T[mesh.cell_idx(i, j)] = T_sol[cell_dof(i, j)];
        }
    }

    MpiComm::sync_cell_scalar(mesh, fields.T);
    MpiComm::apply_thermal_boundary_conditions(mesh, bc, fields);
}

// Déclaration de variable typée
double NavierStokesSolver::compute_mean_nusselt_hot_wall(const FlowFields& fields) const {
    // Déclaration de variable typée
    double local_nu_sum = 0.0;
    // Déclaration de variable typée
    int count = 0;
    // Évaluation de la condition de contrôle
    if (mesh.is_boundary_left) {
        // Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
        for (int j = 1; j <= mesh.ny_local; ++j) {
            // Déclaration de variable typée
            double T_w = bc.left.T_val;
            // Déclaration de variable typée
            double T_1 = fields.T[mesh.cell_idx(1, j)];
            // Déclaration de variable typée
            double delta_T = std::abs(bc.left.T_val - bc.right.T_val);
            // Évaluation de la condition de contrôle
            if (delta_T < 1e-12) delta_T = 1.0;
            // Déclaration de variable typée
            double nu_local = 2.0 * (T_w - T_1) / mesh.dx * (mesh.lx / delta_T);
            // Calcul et assignation numérique
            local_nu_sum += nu_local;
            count++;
        }
    }
    // Déclaration de variable typée
    double global_nu_sum = MpiComm::global_sum(mesh, local_nu_sum);
    // Déclaration de variable typée
    double global_count = MpiComm::global_sum(mesh, static_cast<double>(count));
    // Évaluation de la condition de contrôle
    if (global_count > 0.0) {
        // Retour de fonction
        return global_nu_sum / global_count;
    }
    // Retour de fonction
    return 1.0;
}

void NavierStokesSolver::advect_ssp_rk3_momentum(FlowFields& fields, double dt) const {
    int nx = mesh.nx_local;
    int ny = mesh.ny_local;
    double dx = mesh.dx;
    double dy = mesh.dy;

    std::vector<double> u_adv1 = fields.u;
    std::vector<double> v_adv1 = fields.v;
    std::vector<double> u_adv2 = fields.u;
    std::vector<double> v_adv2 = fields.v;

    if (fields.has_nm1 && fields.u_nm1.size() == fields.u.size() && fields.v_nm1.size() == fields.v.size()) {
        for (size_t i = 0; i < fields.u.size(); ++i) {
            u_adv1[i] = 2.0 * fields.u[i] - fields.u_nm1[i];
            u_adv2[i] = 1.5 * fields.u[i] - 0.5 * fields.u_nm1[i];
        }
        for (size_t i = 0; i < fields.v.size(); ++i) {
            v_adv1[i] = 2.0 * fields.v[i] - fields.v_nm1[i];
            v_adv2[i] = 1.5 * fields.v[i] - 0.5 * fields.v_nm1[i];
        }
    }

    auto fill_cell_ghosts = [&](std::vector<double>& arr) {
        MpiComm::sync_cell_scalar(mesh, arr);
        if (mesh.is_boundary_left)   for (int j = 0; j <= ny + 1; ++j) arr[mesh.cell_idx(0, j)] = arr[mesh.cell_idx(1, j)];
        if (mesh.is_boundary_right)  for (int j = 0; j <= ny + 1; ++j) arr[mesh.cell_idx(nx + 1, j)] = arr[mesh.cell_idx(nx, j)];
        if (mesh.is_boundary_bottom) for (int i = 0; i <= nx + 1; ++i) arr[mesh.cell_idx(i, 0)] = arr[mesh.cell_idx(i, 1)];
        if (mesh.is_boundary_top)    for (int i = 0; i <= nx + 1; ++i) arr[mesh.cell_idx(i, ny + 1)] = arr[mesh.cell_idx(i, ny)];
    };

    const bool use_cui = !enable_two_phase;
    auto cui_face = [use_cui](double q_UU, double q_U, double q_D, double q_DD, double vel, bool has_UU, bool has_DD) {
        if (!use_cui) {
            return (vel >= 0.0) ? q_U : q_D;
        }
        double dq = q_D - q_U;
        double psi = 0.0;
        if (vel >= 0.0) {
            if (has_UU && std::abs(dq) > 1.0e-14) {
                double r = (q_U - q_UU) / dq;
                psi = std::max(0.0, std::min({2.0 * r, (2.0 + r) / 3.0, 2.0}));
            }
            return q_U + 0.5 * psi * dq;
        } else {
            if (has_DD && std::abs(dq) > 1.0e-14) {
                double r = (q_DD - q_D) / dq;
                psi = std::max(0.0, std::min({2.0 * r, (2.0 + r) / 3.0, 2.0}));
            }
            return q_D - 0.5 * psi * dq;
        }
    };

    auto div_flux_cell = [&](const std::vector<double>& phi, const std::vector<double>& u_adv, const std::vector<double>& v_adv, std::vector<double>& div_f) {
        div_f.assign(phi.size(), 0.0);
        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                int c = mesh.cell_idx(i, j);
                double u_e = u_adv[mesh.u_idx(i + 1, j)];
                double u_w = u_adv[mesh.u_idx(i, j)];
                double v_n = v_adv[mesh.v_idx(i, j + 1)];
                double v_s = v_adv[mesh.v_idx(i, j)];

                bool has_im2 = (i - 2 >= 0);
                bool has_ip2 = (i + 2 <= nx + 1);
                bool has_jm2 = (j - 2 >= 0);
                bool has_jp2 = (j + 2 <= ny + 1);

                double p_c  = phi[c];
                double p_w1 = phi[mesh.cell_idx(i - 1, j)];
                double p_e1 = phi[mesh.cell_idx(i + 1, j)];
                double p_s1 = phi[mesh.cell_idx(i, j - 1)];
                double p_n1 = phi[mesh.cell_idx(i, j + 1)];
                double p_w2 = has_im2 ? phi[mesh.cell_idx(i - 2, j)] : p_w1;
                double p_e2 = has_ip2 ? phi[mesh.cell_idx(i + 2, j)] : p_e1;
                double p_s2 = has_jm2 ? phi[mesh.cell_idx(i, j - 2)] : p_s1;
                double p_n2 = has_jp2 ? phi[mesh.cell_idx(i, j + 2)] : p_n1;

                double phi_e = cui_face(p_w1, p_c, p_e1, p_e2, u_e, true, has_ip2);
                double phi_w = cui_face(p_w2, p_w1, p_c, p_e1, u_w, has_im2, true);
                double phi_n = cui_face(p_s1, p_c, p_n1, p_n2, v_n, true, has_jp2);
                double phi_s = cui_face(p_s2, p_s1, p_c, p_n1, v_s, has_jm2, true);

                double fx_e = u_e * phi_e;
                double fx_w = u_w * phi_w;
                double fy_n = v_n * phi_n;
                double fy_s = v_s * phi_s;

                div_f[c] = (fx_e - fx_w) / dx + (fy_n - fy_s) / dy;
            }
        }
    };

    auto div_flux_u = [&](const std::vector<double>& rhou, const std::vector<double>& u_adv, const std::vector<double>& v_adv, std::vector<double>& div_fu) {
        div_fu.assign(rhou.size(), 0.0);
        int u_nx = nx + (mesh.is_boundary_right ? 1 : 0);
        int i_min_w = mesh.is_boundary_left ? 1 : 0;
        int i_max_e = mesh.is_boundary_right ? u_nx : (nx + 1);
        int j_min_s = mesh.is_boundary_bottom ? 1 : 0;
        int j_max_n = mesh.is_boundary_top ? ny : (ny + 1);
        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= u_nx; ++i) {
                int idx = mesh.u_idx(i, j);
                double u_c = 0.5 * (u_adv[mesh.u_idx(i, j)] + ((i < i_max_e) ? u_adv[mesh.u_idx(i + 1, j)] : u_adv[mesh.u_idx(i, j)]));
                double u_w = 0.5 * (u_adv[mesh.u_idx(i, j)] + ((i > i_min_w) ? u_adv[mesh.u_idx(i - 1, j)] : u_adv[mesh.u_idx(i, j)]));

                double v_node_n = 0.5 * (v_adv[mesh.v_idx(std::min(nx, i), j + 1)] + v_adv[mesh.v_idx(std::max(0, i - 1), j + 1)]);
                double v_node_s = 0.5 * (v_adv[mesh.v_idx(std::min(nx, i), j)]     + v_adv[mesh.v_idx(std::max(0, i - 1), j)]);

                double val_e = cui_face(rhou[mesh.u_idx(std::max(i_min_w, i - 1), j)], rhou[idx],
                                        rhou[mesh.u_idx(std::min(i_max_e, i + 1), j)], rhou[mesh.u_idx(std::min(i_max_e, i + 2), j)],
                                        u_c, (i - 1 >= i_min_w), (i + 2 <= i_max_e));
                double val_w = cui_face(rhou[mesh.u_idx(std::max(i_min_w, i - 2), j)], rhou[mesh.u_idx(std::max(i_min_w, i - 1), j)],
                                        rhou[idx], rhou[mesh.u_idx(std::min(i_max_e, i + 1), j)],
                                        u_w, (i - 2 >= i_min_w), (i + 1 <= i_max_e));
                double val_n = cui_face(rhou[mesh.u_idx(i, std::max(j_min_s, j - 1))], rhou[idx],
                                        rhou[mesh.u_idx(i, std::min(j_max_n, j + 1))], rhou[mesh.u_idx(i, std::min(j_max_n, j + 2))],
                                        v_node_n, (j - 1 >= j_min_s), (j + 2 <= j_max_n));
                double val_s = cui_face(rhou[mesh.u_idx(i, std::max(j_min_s, j - 2))], rhou[mesh.u_idx(i, std::max(j_min_s, j - 1))],
                                        rhou[idx], rhou[mesh.u_idx(i, std::min(j_max_n, j + 1))],
                                        v_node_s, (j - 2 >= j_min_s), (j + 1 <= j_max_n));

                div_fu[idx] = (u_c * val_e - u_w * val_w) / dx + (v_node_n * val_n - v_node_s * val_s) / dy;
            }
        }
    };

    auto div_flux_v = [&](const std::vector<double>& rhov, const std::vector<double>& u_adv, const std::vector<double>& v_adv, std::vector<double>& div_fv) {
        div_fv.assign(rhov.size(), 0.0);
        int v_ny = ny + (mesh.is_boundary_top ? 1 : 0);
        int i_min_w = mesh.is_boundary_left ? 1 : 0;
        int i_max_e = mesh.is_boundary_right ? nx : (nx + 1);
        int j_min_s = mesh.is_boundary_bottom ? 1 : 0;
        int j_max_n = mesh.is_boundary_top ? v_ny : (ny + 1);
        for (int j = 1; j <= v_ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                int idx = mesh.v_idx(i, j);
                double v_c = 0.5 * (v_adv[mesh.v_idx(i, j)] + ((j < j_max_n) ? v_adv[mesh.v_idx(i, j + 1)] : v_adv[mesh.v_idx(i, j)]));
                double v_s = 0.5 * (v_adv[mesh.v_idx(i, j)] + ((j > j_min_s) ? v_adv[mesh.v_idx(i, j - 1)] : v_adv[mesh.v_idx(i, j)]));

                double u_node_e = 0.5 * (u_adv[mesh.u_idx(i + 1, std::min(ny, j))] + u_adv[mesh.u_idx(i + 1, std::max(0, j - 1))]);
                double u_node_w = 0.5 * (u_adv[mesh.u_idx(i,     std::min(ny, j))] + u_adv[mesh.u_idx(i,     std::max(0, j - 1))]);

                double val_e = cui_face(rhov[mesh.v_idx(std::max(i_min_w, i - 1), j)], rhov[idx],
                                        rhov[mesh.v_idx(std::min(i_max_e, i + 1), j)], rhov[mesh.v_idx(std::min(i_max_e, i + 2), j)],
                                        u_node_e, (i - 1 >= i_min_w), (i + 2 <= i_max_e));
                double val_w = cui_face(rhov[mesh.v_idx(std::max(i_min_w, i - 2), j)], rhov[mesh.v_idx(std::max(i_min_w, i - 1), j)],
                                        rhov[idx], rhov[mesh.v_idx(std::min(i_max_e, i + 1), j)],
                                        u_node_w, (i - 2 >= i_min_w), (i + 1 <= i_max_e));
                double val_n = cui_face(rhov[mesh.v_idx(i, std::max(j_min_s, j - 1))], rhov[idx],
                                        rhov[mesh.v_idx(i, std::min(j_max_n, j + 1))], rhov[mesh.v_idx(i, std::min(j_max_n, j + 2))],
                                        v_c, (j - 1 >= j_min_s), (j + 2 <= j_max_n));
                double val_s = cui_face(rhov[mesh.v_idx(i, std::max(j_min_s, j - 2))], rhov[mesh.v_idx(i, std::max(j_min_s, j - 1))],
                                        rhov[idx], rhov[mesh.v_idx(i, std::min(j_max_n, j + 1))],
                                        v_s, (j - 2 >= j_min_s), (j + 1 <= j_max_n));

                div_fv[idx] = (u_node_e * val_e - u_node_w * val_w) / dx + (v_c * val_n - v_s * val_s) / dy;
            }
        }
    };

    std::vector<double> rho_n = fields.rho;
    std::vector<double> rhou_n(fields.u.size(), 0.0);
    for (size_t k = 0; k < fields.u.size(); ++k) {
        rhou_n[k] = fields.rho_u[k] * fields.u[k];
    }
    std::vector<double> rhov_n(fields.v.size(), 0.0);
    for (size_t k = 0; k < fields.v.size(); ++k) {
        rhov_n[k] = fields.rho_v[k] * fields.v[k];
    }

    std::vector<double> div_rho;
    div_flux_cell(rho_n, fields.u, fields.v, div_rho);
    std::vector<double> rho_1(rho_n.size(), 0.0);
    for (size_t c = 0; c < rho_n.size(); ++c) {
        rho_1[c] = rho_n[c] - dt * div_rho[c];
    }
    fill_cell_ghosts(rho_1);
    div_flux_cell(rho_1, u_adv1, v_adv1, div_rho);
    std::vector<double> rho_2(rho_n.size(), 0.0);
    for (size_t c = 0; c < rho_n.size(); ++c) {
        rho_2[c] = 0.75 * rho_n[c] + 0.25 * rho_1[c] - 0.25 * dt * div_rho[c];
    }
    fill_cell_ghosts(rho_2);
    div_flux_cell(rho_2, u_adv2, v_adv2, div_rho);
    std::vector<double> rho_star(rho_n.size(), 0.0);
    for (size_t c = 0; c < rho_n.size(); ++c) {
        rho_star[c] = (1.0 / 3.0) * rho_n[c] + (2.0 / 3.0) * rho_2[c] - (2.0 / 3.0) * dt * div_rho[c];
    }
    fields.rho = rho_star;
    fill_cell_ghosts(fields.rho);

    for (int j = 0; j <= ny + 1; ++j) {
        for (int i = 1; i <= nx + 1; ++i) {
            fields.rho_u[mesh.u_idx(i, j)] = 0.5 * (fields.rho[mesh.cell_idx(i - 1, j)] + fields.rho[mesh.cell_idx(i, j)]);
        }
    }
    for (int j = 1; j <= ny + 1; ++j) {
        for (int i = 0; i <= nx + 1; ++i) {
            fields.rho_v[mesh.v_idx(i, j)] = 0.5 * (fields.rho[mesh.cell_idx(i, j - 1)] + fields.rho[mesh.cell_idx(i, j)]);
        }
    }
    MpiComm::sync_u(mesh, fields.rho_u);
    MpiComm::sync_v(mesh, fields.rho_v);

    std::vector<double> div_u_k;
    div_flux_u(rhou_n, fields.u, fields.v, div_u_k);
    std::vector<double> rhou_1(rhou_n.size(), 0.0);
    for (size_t k = 0; k < rhou_n.size(); ++k) {
        rhou_1[k] = rhou_n[k] - dt * div_u_k[k];
    }
    MpiComm::sync_u(mesh, rhou_1);
    div_flux_u(rhou_1, u_adv1, v_adv1, div_u_k);
    std::vector<double> rhou_2(rhou_n.size(), 0.0);
    for (size_t k = 0; k < rhou_n.size(); ++k) {
        rhou_2[k] = 0.75 * rhou_n[k] + 0.25 * rhou_1[k] - 0.25 * dt * div_u_k[k];
    }
    MpiComm::sync_u(mesh, rhou_2);
    div_flux_u(rhou_2, u_adv2, v_adv2, div_u_k);
    fields.rhou_star.resize(rhou_n.size(), 0.0);
    for (size_t k = 0; k < rhou_n.size(); ++k) {
        fields.rhou_star[k] = (1.0 / 3.0) * rhou_n[k] + (2.0 / 3.0) * rhou_2[k] - (2.0 / 3.0) * dt * div_u_k[k];
    }
    MpiComm::sync_u(mesh, fields.rhou_star);

    std::vector<double> div_v_k;
    div_flux_v(rhov_n, fields.u, fields.v, div_v_k);
    std::vector<double> rhov_1(rhov_n.size(), 0.0);
    for (size_t k = 0; k < rhov_n.size(); ++k) {
        rhov_1[k] = rhov_n[k] - dt * div_v_k[k];
    }
    MpiComm::sync_v(mesh, rhov_1);
    div_flux_v(rhov_1, u_adv1, v_adv1, div_v_k);
    std::vector<double> rhov_2(rhov_n.size(), 0.0);
    for (size_t k = 0; k < rhov_n.size(); ++k) {
        rhov_2[k] = 0.75 * rhov_n[k] + 0.25 * rhov_1[k] - 0.25 * dt * div_v_k[k];
    }
    MpiComm::sync_v(mesh, rhov_2);
    div_flux_v(rhov_2, u_adv2, v_adv2, div_v_k);
    fields.rhov_star.resize(rhov_n.size(), 0.0);
    for (size_t k = 0; k < rhov_n.size(); ++k) {
        fields.rhov_star[k] = (1.0 / 3.0) * rhov_n[k] + (2.0 / 3.0) * rhov_2[k] - (2.0 / 3.0) * dt * div_v_k[k];
    }
    MpiComm::sync_v(mesh, fields.rhov_star);

    if (compressible) {
        std::vector<double> rhoe_n(rho_n.size(), 0.0);
        for (size_t c = 0; c < rho_n.size(); ++c) {
            rhoe_n[c] = rho_n[c] * fields.energy[c];
        }
        fill_cell_ghosts(rhoe_n);
        std::vector<double> div_e;
        div_flux_cell(rhoe_n, fields.u, fields.v, div_e);
        std::vector<double> rhoe_1(rhoe_n.size(), 0.0);
        for (size_t c = 0; c < rhoe_n.size(); ++c) {
            rhoe_1[c] = rhoe_n[c] - dt * div_e[c];
        }
        fill_cell_ghosts(rhoe_1);
        div_flux_cell(rhoe_1, u_adv1, v_adv1, div_e);
        std::vector<double> rhoe_2(rhoe_n.size(), 0.0);
        for (size_t c = 0; c < rhoe_n.size(); ++c) {
            rhoe_2[c] = 0.75 * rhoe_n[c] + 0.25 * rhoe_1[c] - 0.25 * dt * div_e[c];
        }
        fill_cell_ghosts(rhoe_2);
        div_flux_cell(rhoe_2, u_adv2, v_adv2, div_e);
        fields.rhoe_star.resize(rhoe_n.size(), 0.0);
        for (size_t c = 0; c < rhoe_n.size(); ++c) {
            fields.rhoe_star[c] = (1.0 / 3.0) * rhoe_n[c] + (2.0 / 3.0) * rhoe_2[c] - (2.0 / 3.0) * dt * div_e[c];
        }
        fill_cell_ghosts(fields.rhoe_star);
    }
}

void NavierStokesSolver::solve_total_energy(FlowFields& fields, double dt) const {
    if (!compressible) return;

    int nx = mesh.nx_local;
    int ny = mesh.ny_local;
    double dx = mesh.dx;
    double dy = mesh.dy;

    // Précalcul du tenseur des contraintes visqueuses (tau_xx, tau_yy aux cellules; tau_xy, tau_yx aux noeuds)
    const bool use_tens = (viscous_model == "TENSORIAL" && !fields.kappa_v.empty() && !fields.zeta_node.empty());
    std::vector<double> tau_xx(mesh.nx_ghost * mesh.ny_ghost, 0.0);
    std::vector<double> tau_yy(mesh.nx_ghost * mesh.ny_ghost, 0.0);
    std::vector<double> tau_xy((mesh.nx_ghost + 1) * (mesh.ny_ghost + 1), 0.0);
    std::vector<double> tau_yx((mesh.nx_ghost + 1) * (mesh.ny_ghost + 1), 0.0);

    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            int c = mesh.cell_idx(i, j);
            double du_dx = (fields.u[mesh.u_idx(i + 1, j)] - fields.u[mesh.u_idx(i, j)]) / dx;
            double dv_dy = (fields.v[mesh.v_idx(i, j + 1)] - fields.v[mesh.v_idx(i, j)]) / dy;
            double div_c = du_dx + dv_dy;
            if (use_tens) {
                tau_xx[c] = fields.kappa_v[c] * du_dx + fields.lambda_v[c] * div_c;
                tau_yy[c] = fields.kappa_v[c] * dv_dy + fields.lambda_v[c] * div_c;
            } else {
                tau_xx[c] = fields.mu[c] * (2.0 * du_dx - (2.0 / 3.0) * div_c);
                tau_yy[c] = fields.mu[c] * (2.0 * dv_dy - (2.0 / 3.0) * div_c);
            }
        }
    }
    MpiComm::sync_cell_scalar(mesh, tau_xx);
    MpiComm::sync_cell_scalar(mesh, tau_yy);
    if (mesh.is_boundary_left) {
        for (int j = 0; j <= ny + 1; ++j) { tau_xx[mesh.cell_idx(0, j)] = tau_xx[mesh.cell_idx(1, j)]; tau_yy[mesh.cell_idx(0, j)] = tau_yy[mesh.cell_idx(1, j)]; }
    }
    if (mesh.is_boundary_right) {
        for (int j = 0; j <= ny + 1; ++j) { tau_xx[mesh.cell_idx(nx + 1, j)] = tau_xx[mesh.cell_idx(nx, j)]; tau_yy[mesh.cell_idx(nx + 1, j)] = tau_yy[mesh.cell_idx(nx, j)]; }
    }
    if (mesh.is_boundary_bottom) {
        for (int i = 0; i <= nx + 1; ++i) { tau_xx[mesh.cell_idx(i, 0)] = tau_xx[mesh.cell_idx(i, 1)]; tau_yy[mesh.cell_idx(i, 0)] = tau_yy[mesh.cell_idx(i, 1)]; }
    }
    if (mesh.is_boundary_top) {
        for (int i = 0; i <= nx + 1; ++i) { tau_xx[mesh.cell_idx(i, ny + 1)] = tau_xx[mesh.cell_idx(i, ny)]; tau_yy[mesh.cell_idx(i, ny + 1)] = tau_yy[mesh.cell_idx(i, ny)]; }
    }

    for (int j = 1; j <= ny + 1; ++j) {
        for (int i = 1; i <= nx + 1; ++i) {
            double du_dy = (fields.u[mesh.u_idx(i, j)] - fields.u[mesh.u_idx(i, j - 1)]) / dy;
            double dv_dx = (fields.v[mesh.v_idx(i, j)] - fields.v[mesh.v_idx(i - 1, j)]) / dx;
            const int n_idx = mesh.node_idx(i, j);
            if (use_tens) {
                double mu_rot = fields.eta_node[n_idx];
                double mu_sh  = fields.zeta_node[n_idx] - mu_rot;
                tau_xy[n_idx] = mu_sh * du_dy + mu_rot * dv_dx;
                tau_yx[n_idx] = mu_sh * dv_dx + mu_rot * du_dy;
            } else {
                double t_val = fields.mu_node[n_idx] * (du_dy + dv_dx);
                tau_xy[n_idx] = t_val;
                tau_yx[n_idx] = t_val;
            }
        }
    }

    EOS::Type eos1 = EOS::parse_type(fluid1.eos);
    EOS::Type eos2 = EOS::parse_type(fluid2.eos);

    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            int c = mesh.cell_idx(i, j);

            double u_e = fields.u[mesh.u_idx(i + 1, j)];
            double u_w = fields.u[mesh.u_idx(i, j)];
            double v_n = fields.v[mesh.v_idx(i, j + 1)];
            double v_s = fields.v[mesh.v_idx(i, j)];

            double p_e = 0.5 * (fields.p[c] + fields.p[mesh.cell_idx(i + 1, j)]);
            double p_w = 0.5 * (fields.p[c] + fields.p[mesh.cell_idx(i - 1, j)]);
            double p_n = 0.5 * (fields.p[c] + fields.p[mesh.cell_idx(i, j + 1)]);
            double p_s = 0.5 * (fields.p[c] + fields.p[mesh.cell_idx(i, j - 1)]);

            double div_vp = (u_e * p_e - u_w * p_w) / dx + (v_n * p_n - v_s * p_s) / dy;

            double v_e = 0.25 * (fields.v[mesh.v_idx(i, j)] + fields.v[mesh.v_idx(i + 1, j)] +
                                 fields.v[mesh.v_idx(i, j + 1)] + fields.v[mesh.v_idx(i + 1, j + 1)]);
            double v_w = 0.25 * (fields.v[mesh.v_idx(i - 1, j)] + fields.v[mesh.v_idx(i, j)] +
                                 fields.v[mesh.v_idx(i - 1, j + 1)] + fields.v[mesh.v_idx(i, j + 1)]);
            double u_n = 0.25 * (fields.u[mesh.u_idx(i, j)] + fields.u[mesh.u_idx(i + 1, j)] +
                                 fields.u[mesh.u_idx(i, j + 1)] + fields.u[mesh.u_idx(i + 1, j + 1)]);
            double u_s = 0.25 * (fields.u[mesh.u_idx(i, j - 1)] + fields.u[mesh.u_idx(i + 1, j - 1)] +
                                 fields.u[mesh.u_idx(i, j)] + fields.u[mesh.u_idx(i + 1, j)]);

            double txx_e = 0.5 * (tau_xx[c] + tau_xx[mesh.cell_idx(i + 1, j)]);
            double txx_w = 0.5 * (tau_xx[mesh.cell_idx(i - 1, j)] + tau_xx[c]);
            double txy_e = 0.5 * (tau_yx[mesh.node_idx(i + 1, j)] + tau_yx[mesh.node_idx(i + 1, j + 1)]);
            double txy_w = 0.5 * (tau_yx[mesh.node_idx(i, j)] + tau_yx[mesh.node_idx(i, j + 1)]);
            double tyy_n = 0.5 * (tau_yy[c] + tau_yy[mesh.cell_idx(i, j + 1)]);
            double tyy_s = 0.5 * (tau_yy[mesh.cell_idx(i, j - 1)] + tau_yy[c]);
            double txy_n = 0.5 * (tau_xy[mesh.node_idx(i, j + 1)] + tau_xy[mesh.node_idx(i + 1, j + 1)]);
            double txy_s = 0.5 * (tau_xy[mesh.node_idx(i, j)] + tau_xy[mesh.node_idx(i + 1, j)]);

            double tv_e = u_e * txx_e + v_e * txy_e;
            double tv_w = u_w * txx_w + v_w * txy_w;
            double tv_n = u_n * txy_n + v_n * tyy_n;
            double tv_s = u_s * txy_s + v_s * tyy_s;
            double visc_work = (tv_e - tv_w) / dx + (tv_n - tv_s) / dy;

            double uc = 0.5 * (u_e + u_w);
            double vc = 0.5 * (v_n + v_s);
            double v_sq = uc * uc + vc * vc;

            double grav_work = fields.rho[c] * (gx * uc + gy * vc);
            double cap_work = 0.0;
            if (enable_two_phase) {
                double fx_c = 0.5 * (fields.F_sigma_x[mesh.u_idx(i, j)] + fields.F_sigma_x[mesh.u_idx(i + 1, j)]);
                double fy_c = 0.5 * (fields.F_sigma_y[mesh.v_idx(i, j)] + fields.F_sigma_y[mesh.v_idx(i, j + 1)]);
                cap_work = fx_c * uc + fy_c * vc;
            }

            double rhoe_star_val = (enable_ssp_rk3_momentum && fields.rhoe_star.size() > (size_t)c)
                                       ? fields.rhoe_star[c]
                                       : (fields.rho[c] * fields.energy[c]);
            double rhoe_new = rhoe_star_val + dt * (-div_vp + visc_work + grav_work + cap_work);

            double rho_new = std::max(1.0e-6, fields.rho[c]);
            double e_new = rhoe_new / rho_new;

            fields.rho_e[c] = rhoe_new;
            fields.energy[c] = e_new;

            if (!enable_two_phase) {
                fields.T[c] = EOS::compute_temperature(eos1, fluid1, e_new, v_sq, rho_new);
            } else {
                double c_frac = std::clamp(fields.C[c], 0.0, 1.0);
                auto phase_cv = [](const FluidProperties& fl) {
                    double gam = (fl.gamma > 1.0) ? fl.gamma : 1.4;
                    return (fl.cv > 0.0) ? fl.cv : ((fl.r_gas > 0.0) ? fl.r_gas / (gam - 1.0) : 717.5);
                };
                if ((eos1 == EOS::Type::INCOMPRESSIBLE || eos1 == EOS::Type::LINEAR) &&
                    (eos2 == EOS::Type::INCOMPRESSIBLE || eos2 == EOS::Type::LINEAR)) {
                    fields.T[c] = 300.0;
                } else {
                    double cv_eff = c_frac * phase_cv(fluid1) + (1.0 - c_frac) * phase_cv(fluid2);
                    double q_eff = c_frac * fluid1.q_nasg + (1.0 - c_frac) * fluid2.q_nasg;
                    double pinf_eff = c_frac * fluid1.p_inf + (1.0 - c_frac) * fluid2.p_inf;
                    double b_eff = c_frac * fluid1.b_nasg + (1.0 - c_frac) * fluid2.b_nasg;
                    double covol = std::max(0.0, 1.0 / rho_new - b_eff);
                    fields.T[c] = std::max(1.0e-12, (e_new - 0.5 * v_sq - q_eff - pinf_eff * covol) / std::max(1.0e-12, cv_eff));
                }
            }
        }
    }
    MpiComm::sync_cell_scalar(mesh, fields.rho_e);
    MpiComm::sync_cell_scalar(mesh, fields.energy);
    MpiComm::sync_cell_scalar(mesh, fields.T);
    MpiComm::apply_thermal_boundary_conditions(mesh, bc, fields);
}

void NavierStokesSolver::apply_Fuv(const FlowFields& fields, const std::vector<double>& rv_halo,
                                   std::vector<double>& rhs_u) const {
    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    const int u_nx = nx + (mesh.is_boundary_right ? 1 : 0);
    const double dx = mesh.dx;
    const double dy = mesh.dy;
    const bool use_tens = (viscous_model == "TENSORIAL" && !fields.eta_node.empty() && !fields.lambda_v.empty());
    const bool has_obs = !obstacles.empty();

    for (int j = 1; j <= ny; ++j) {
        const bool rough_bot = (j == 1 && mesh.is_boundary_bottom && bc.bottom.type == BCType::DIRICHLET &&
                                has_bottom_rough_log_wall());
        for (int i = 1; i <= u_nx; ++i) {
            const bool is_wall = (i == 1 && mesh.is_boundary_left) ||
                                 (i == u_nx && mesh.is_boundary_right) ||
                                 (has_obs && is_u_face_in_obstacle(i, j) && get_u_obstacle_perm(i, j) <= 1.0e-12);
            if (is_wall) continue;

            const int dof = (j - 1) * u_nx + (i - 1);
            const double dv_dy_E = (rv_halo[mesh.v_idx(i,     j + 1)] - rv_halo[mesh.v_idx(i,     j)]) / dy;
            const double dv_dy_W = (rv_halo[mesh.v_idx(i - 1, j + 1)] - rv_halo[mesh.v_idx(i - 1, j)]) / dy;
            const double dv_dx_N = (rv_halo[mesh.v_idx(i,     j + 1)] - rv_halo[mesh.v_idx(i - 1, j + 1)]) / dx;
            const double dv_dx_S = (rv_halo[mesh.v_idx(i,     j    )] - rv_halo[mesh.v_idx(i - 1, j    )]) / dx;

            double c_term = 0.0;
            if (use_tens) {
                const double tn = fields.eta_node[mesh.node_idx(i, j + 1)] * dv_dx_N;
                const double ts = (rough_bot && !(has_obs && is_u_face_in_obstacle(i, j)))
                                  ? 0.0 : fields.eta_node[mesh.node_idx(i, j)] * dv_dx_S;
                c_term = -(tn - ts) * dx - dy * (fields.lambda_v[mesh.cell_idx(i, j)] * dv_dy_E -
                                                 fields.lambda_v[mesh.cell_idx(i - 1, j)] * dv_dy_W);
            } else {
                const double tn = fields.mu_node[mesh.node_idx(i, j + 1)] * dv_dx_N;
                const double ts = (rough_bot && !(has_obs && is_u_face_in_obstacle(i, j)))
                                  ? 0.0 : fields.mu_node[mesh.node_idx(i, j)] * dv_dx_S;
                c_term = -(tn - ts) * dx;
                if (compressible) {
                    c_term += (2.0 / 3.0) * dy * (fields.mu[mesh.cell_idx(i, j)] * dv_dy_E -
                                                  fields.mu[mesh.cell_idx(i - 1, j)] * dv_dy_W);
                }
            }
            rhs_u[dof] -= c_term;
        }
    }
}

void NavierStokesSolver::apply_Np(const FlowFields& fields, const std::vector<double>& phi_halo,
                                  std::vector<double>& np_out) const {
    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    const double dx = mesh.dx;
    const double dy = mesh.dy;
    np_out.resize(static_cast<size_t>(nx * ny));

    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            const double ue = fields.u[mesh.u_idx(i + 1, j)];
            const double uw = fields.u[mesh.u_idx(i,     j)];
            const double vn = fields.v[mesh.v_idx(i, j + 1)];
            const double vs = fields.v[mesh.v_idx(i, j    )];
            const double phi_c = phi_halo[mesh.cell_idx(i, j)];
            const double fe = (std::max(ue, 0.0) * phi_c + std::min(ue, 0.0) * phi_halo[mesh.cell_idx(i + 1, j)]) * dy;
            const double fw = (std::max(uw, 0.0) * phi_halo[mesh.cell_idx(i - 1, j)] + std::min(uw, 0.0) * phi_c) * dy;
            const double fn = (std::max(vn, 0.0) * phi_c + std::min(vn, 0.0) * phi_halo[mesh.cell_idx(i, j + 1)]) * dx;
            const double fs = (std::max(vs, 0.0) * phi_halo[mesh.cell_idx(i, j - 1)] + std::min(vs, 0.0) * phi_c) * dx;
            np_out[(j - 1) * nx + (i - 1)] = (fe - fw) + (fn - fs);
        }
    }
}

} // namespace covof

