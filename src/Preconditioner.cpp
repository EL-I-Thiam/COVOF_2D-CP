#include "covof/Preconditioner.hpp"
#include "covof/NavierStokesSolver.hpp"
#include "covof/MpiComm.hpp"
#include <cmath>
#include <iostream>
#include <algorithm>

namespace covof {
namespace {
    template <typename IdxFn, typename SyncFn>
    void solve_csr_block_ssor(const CSRMatrix& A,
                              const Mesh2D& mesh,
                              int ni, int nj,
                              IdxFn halo_idx, SyncFn sync_fn,
                              const std::vector<double>& bnd_W,
                              const std::vector<double>& bnd_E,
                              const std::vector<double>& bnd_S,
                              const std::vector<double>& bnd_N,
                              const std::vector<double>& rhs, int rhs_offset,
                              std::vector<double>& x_flat,
                              std::vector<double>& x_halo,
                              int n_sweeps, double omega,
                              bool sync_all_interior = false) {
        const int n_rows = ni * nj;
        if (A.nrows != n_rows || n_rows == 0) return;

        std::fill(x_flat.begin(), x_flat.begin() + n_rows, 0.0);
        std::fill(x_halo.begin(), x_halo.end(), 0.0);

        const bool need_sync = (mesh.num_procs > 1) ||
                               !mesh.is_boundary_left || !mesh.is_boundary_right ||
                               !mesh.is_boundary_bottom || !mesh.is_boundary_top;
        const double w = (omega > 0.1 && omega < 1.95) ? omega : 1.0;

        auto relax_row = [&](int i, int j) {
            int row = (j - 1) * ni + (i - 1);
            double d = A.diag[row];
            if (std::abs(d) < 1.0e-30) d = 1.0;

            double rhs_eff = rhs[rhs_offset + row] - A.offdiag_dot(row, x_flat);
            if (i == 1   && bnd_W[row] != 0.0) rhs_eff += bnd_W[row] * x_halo[halo_idx(0, j)];
            if (i == ni  && bnd_E[row] != 0.0) rhs_eff += bnd_E[row] * x_halo[halo_idx(ni + 1, j)];
            if (j == 1   && bnd_S[row] != 0.0) rhs_eff += bnd_S[row] * x_halo[halo_idx(i, 0)];
            if (j == nj  && bnd_N[row] != 0.0) rhs_eff += bnd_N[row] * x_halo[halo_idx(i, nj + 1)];

            double val = (1.0 - w) * x_flat[row] + w * (rhs_eff / d);
            x_flat[row] = val;
            if (sync_all_interior || i == 1 || i == ni || j == 1 || j == nj) {
                x_halo[halo_idx(i, j)] = val;
            }
        };

        for (int sweep = 0; sweep < n_sweeps; ++sweep) {
            if (need_sync && sweep > 0) sync_fn(mesh, x_halo);
            for (int j = 1; j <= nj; ++j) {
                for (int i = 1; i <= ni; ++i) {
                    relax_row(i, j);
                }
            }
            if (need_sync) sync_fn(mesh, x_halo);
            for (int j = nj; j >= 1; --j) {
                for (int i = ni; i >= 1; --i) {
                    relax_row(i, j);
                }
            }
        }
    }
} // namespace
// =============================================================================
// 1. Préconditionneur Jacobi Diagonal
// =============================================================================
void JacobiPreconditioner::init(const NavierStokesSolver* solver) {
    // Calcul et assignation numérique
    ns_solver = solver;
}

void JacobiPreconditioner::update(const FlowFields& fields, double dt) {
    // Les diagonales sont calculées dans ns_solver->assemble_preconditioner_blocks
}

void JacobiPreconditioner::apply(const std::vector<double>& z, std::vector<double>& r) const {
    // Évaluation de la condition de contrôle
    if (!ns_solver) return;

    // Déclaration de variable typée
    int nu = ns_solver->n_owned_u;
    // Déclaration de variable typée
    int nv = ns_solver->n_owned_v;
    // Déclaration de variable typée
    int n  = ns_solver->n_owned_total;

    r.assign(n, 0.0);

    // Bloc u
    for (int i = 0; i < nu; ++i) {
        // Déclaration de variable typée
        double d = (ns_solver->diag_u.size() > (size_t)i && std::abs(ns_solver->diag_u[i]) > 1.0e-15)
                   ? ns_solver->diag_u[i] : 1.0;
        // Calcul et assignation numérique
        r[i] = z[i] / d;
    }

    // Bloc v
    for (int i = 0; i < nv; ++i) {
        // Déclaration de variable typée
        double d = (ns_solver->diag_v.size() > (size_t)i && std::abs(ns_solver->diag_v[i]) > 1.0e-15)
                   ? ns_solver->diag_v[i] : 1.0;
        // Calcul et assignation numérique
        r[nu + i] = z[nu + i] / d;
    }

    // Bloc p (si monolithique régularisé)
    if (ns_solver->is_monolithic()) {
        // Déclaration de variable typée
        int np = ns_solver->n_owned_p;
        // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
        for (int i = 0; i < np; ++i) {
            // Déclaration de variable typée
            double d = (ns_solver->diag_p.size() > (size_t)i && std::abs(ns_solver->diag_p[i]) > 1.0e-15)
                       ? ns_solver->diag_p[i] : 1.0;
            // Calcul et assignation numérique
            r[nu + nv + i] = z[nu + nv + i] / d;
        }
    }
}

// =============================================================================
// 2. Préconditionneur SSOR (Symmetric Successive Over-Relaxation)
// =============================================================================
void SSORPreconditioner::init(const NavierStokesSolver* solver) {
    // Calcul et assignation numérique
    ns_solver = solver;
}

void SSORPreconditioner::update(const FlowFields& fields, double dt) {
}

void SSORPreconditioner::apply(const std::vector<double>& z, std::vector<double>& r) const {
    if (!ns_solver) return;

    const Mesh2D& mesh = ns_solver->mesh;
    const int nu = ns_solver->n_owned_u;
    const int nv = ns_solver->n_owned_v;
    const int np = ns_solver->n_owned_p;
    const int n  = ns_solver->n_owned_total;
    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    const int u_nx = nx + (mesh.is_boundary_right ? 1 : 0);
    const int v_ny = ny + (mesh.is_boundary_top ? 1 : 0);

    r.assign(n, 0.0);
    double w = (omega > 0.1 && omega < 1.95) ? omega : 1.0;

    if (ns_solver->Fuu.nrows == nu && ns_solver->Fvv.nrows == nv) {
        std::vector<double> r_u(nu, 0.0), r_v(nv, 0.0);
        std::vector<double> ru_halo(static_cast<size_t>((mesh.nx_ghost + 1) * mesh.ny_ghost), 0.0);
        std::vector<double> rv_halo(static_cast<size_t>(mesh.nx_ghost * (mesh.ny_ghost + 1)), 0.0);

        solve_csr_block_ssor(
            ns_solver->Fuu, mesh, u_nx, ny,
            [&](int i, int j) { return mesh.u_idx(i, j); }, MpiComm::sync_u,
            ns_solver->u_bnd_W, ns_solver->u_bnd_E, ns_solver->u_bnd_S, ns_solver->u_bnd_N,
            z, 0, r_u, ru_halo, 2, w);

        solve_csr_block_ssor(
            ns_solver->Fvv, mesh, nx, v_ny,
            [&](int i, int j) { return mesh.v_idx(i, j); }, MpiComm::sync_v,
            ns_solver->v_bnd_W, ns_solver->v_bnd_E, ns_solver->v_bnd_S, ns_solver->v_bnd_N,
            z, nu, r_v, rv_halo, 2, w);

        std::copy(r_u.begin(), r_u.end(), r.begin());
        std::copy(r_v.begin(), r_v.end(), r.begin() + nu);

        if (ns_solver->is_monolithic() && ns_solver->SchurLaplace.nrows == np) {
            std::vector<double> r_p(np, 0.0);
            std::vector<double> rp_halo(static_cast<size_t>(mesh.nx_ghost * mesh.ny_ghost), 0.0);
            solve_csr_block_ssor(
                ns_solver->SchurLaplace, mesh, nx, ny,
                [&](int i, int j) { return mesh.cell_idx(i, j); }, MpiComm::sync_cell_scalar,
                ns_solver->schur_bnd_W, ns_solver->schur_bnd_E, ns_solver->schur_bnd_S, ns_solver->schur_bnd_N,
                z, nu + nv, r_p, rp_halo, 2, w);
            std::copy(r_p.begin(), r_p.end(), r.begin() + nu + nv);
        }
        return;
    }

    // Repli diagonal si les matrices CSR ne sont pas assemblees
    for (int i = 0; i < nu; ++i) {
        double d = (ns_solver->diag_u.size() > (size_t)i && std::abs(ns_solver->diag_u[i]) > 1.0e-15)
                   ? ns_solver->diag_u[i] : 1.0;
        r[i] = z[i] / d;
    }
    for (int i = 0; i < nv; ++i) {
        double d = (ns_solver->diag_v.size() > (size_t)i && std::abs(ns_solver->diag_v[i]) > 1.0e-15)
                   ? ns_solver->diag_v[i] : 1.0;
        r[nu + i] = z[nu + i] / d;
    }
}

// =============================================================================
// 2b. Préconditionneur Red-Black SSOR
// =============================================================================
void RBSSORPreconditioner::init(const NavierStokesSolver* solver) {
    ns_solver = solver;
}

void RBSSORPreconditioner::update(const FlowFields& fields, double dt) {
    (void)fields;
    (void)dt;
}

void RBSSORPreconditioner::apply(const std::vector<double>& z, std::vector<double>& r) const {
    if (!ns_solver) return;
    const Mesh2D& mesh = ns_solver->mesh;
    const int nu = ns_solver->n_owned_u;
    const int nv = ns_solver->n_owned_v;
    const int np = ns_solver->n_owned_p;
    const int n  = ns_solver->n_owned_total;
    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    const int u_nx = nx + (mesh.is_boundary_right ? 1 : 0);
    const int v_ny = ny + (mesh.is_boundary_top ? 1 : 0);
    const bool need_sync = (mesh.num_procs > 1) ||
                           !mesh.is_boundary_left || !mesh.is_boundary_right ||
                           !mesh.is_boundary_bottom || !mesh.is_boundary_top;
    const double w = (omega > 0.1 && omega < 1.95) ? omega : 1.0;

    r.assign(n, 0.0);
    std::vector<double> zu(z.begin(), z.begin() + nu);
    std::vector<double> zv(z.begin() + nu, z.begin() + nu + nv);
    std::vector<double> ru_h(static_cast<size_t>((mesh.nx_ghost + 1) * mesh.ny_ghost), 0.0);
    std::vector<double> rv_h(static_cast<size_t>(mesh.nx_ghost * (mesh.ny_ghost + 1)), 0.0);

    auto u_idx_wrap = [](const Mesh2D& m, int i, int j) { return m.u_idx(i, j); };
    auto v_idx_wrap = [](const Mesh2D& m, int i, int j) { return m.v_idx(i, j); };
    auto p_idx_wrap = [](const Mesh2D& m, int i, int j) { return m.cell_idx(i, j); };

    rb_gs_5pt_2d(mesh, u_nx, ny, ns_solver->u_aW, ns_solver->u_aE,
                 ns_solver->u_aS, ns_solver->u_aN, ns_solver->u_aP,
                 zu, ru_h, 2, w, MpiComm::sync_u, u_idx_wrap, need_sync);
    rb_gs_5pt_2d(mesh, nx, v_ny, ns_solver->v_aW, ns_solver->v_aE,
                 ns_solver->v_aS, ns_solver->v_aN, ns_solver->v_aP,
                 zv, rv_h, 2, w, MpiComm::sync_v, v_idx_wrap, need_sync);

    for (int j = 1; j <= ny; ++j)
        for (int i = 1; i <= u_nx; ++i)
            r[(j - 1) * u_nx + (i - 1)] = ru_h[mesh.u_idx(i, j)];
    for (int j = 1; j <= v_ny; ++j)
        for (int i = 1; i <= nx; ++i)
            r[nu + (j - 1) * nx + (i - 1)] = rv_h[mesh.v_idx(i, j)];

    if (ns_solver->is_monolithic() && np > 0) {
        std::vector<double> zp(z.begin() + nu + nv, z.begin() + nu + nv + np);
        std::vector<double> rp_h(static_cast<size_t>(mesh.nx_ghost * mesh.ny_ghost), 0.0);
        rb_gs_5pt_2d(mesh, nx, ny, ns_solver->schur_aW, ns_solver->schur_aE,
                     ns_solver->schur_aS, ns_solver->schur_aN, ns_solver->schur_aP,
                     zp, rp_h, 2, w, MpiComm::sync_cell_scalar, p_idx_wrap, need_sync);
        for (int j = 1; j <= ny; ++j)
            for (int i = 1; i <= nx; ++i)
                r[nu + nv + (j - 1) * nx + (i - 1)] = rp_h[mesh.cell_idx(i, j)];
    }
}

// =============================================================================
// 3. Préconditionneur ILU(0) (Factorisation Incomplète Locale CSR)
// =============================================================================
void CSRILU0::factorize(const CSRMatrix& mat) {
    nrows = mat.nrows;
    if (nrows <= 0) {
        row_ptr.clear(); col_idx.clear(); diag_pos.clear(); lu_vals.clear();
        return;
    }
    row_ptr = mat.row_ptr;
    col_idx = mat.col_idx;
    lu_vals = mat.values;
    diag_pos.assign(nrows, -1);

    // Tri local par ligne sur col_idx (indispensable car set_from_triplets pousse la diagonale en premier)
    for (int r = 0; r < nrows; ++r) {
        const int start = row_ptr[r];
        const int end   = row_ptr[r + 1];
        for (int a = start + 1; a < end; ++a) {
            const int kc = col_idx[a];
            const double kv = lu_vals[a];
            int b = a - 1;
            while (b >= start && col_idx[b] > kc) {
                col_idx[b + 1] = col_idx[b];
                lu_vals[b + 1] = lu_vals[b];
                --b;
            }
            col_idx[b + 1] = kc;
            lu_vals[b + 1] = kv;
        }
        for (int p = start; p < end; ++p) {
            if (col_idx[p] == r) {
                diag_pos[r] = p;
                break;
            }
        }
    }

    // Factorisation IKJ in-place sans remplissage ILU(0)
    for (int r = 0; r < nrows; ++r) {
        const int dp = diag_pos[r];
        if (dp < 0) continue;
        const int row_end = row_ptr[r + 1];

        for (int k = row_ptr[r]; k < dp; ++k) {
            const int col_k = col_idx[k];
            const int dk = diag_pos[col_k];
            if (dk < 0) continue;
            double piv = lu_vals[dk];
            if (std::abs(piv) < 1.0e-15) piv = (piv >= 0.0) ? 1.0e-15 : -1.0e-15;
            const double lik = lu_vals[k] / piv;
            lu_vals[k] = lik;

            int j = dk + 1;
            const int colk_end = row_ptr[col_k + 1];
            int m = k + 1;
            while (j < colk_end && m < row_end) {
                const int cj = col_idx[j];
                const int cm = col_idx[m];
                if (cj == cm) {
                    lu_vals[m] -= lik * lu_vals[j];
                    ++j; ++m;
                } else if (cj < cm) {
                    ++j;
                } else {
                    ++m;
                }
            }
        }
        if (std::abs(lu_vals[dp]) < 1.0e-15) {
            lu_vals[dp] = (lu_vals[dp] >= 0.0) ? 1.0e-15 : -1.0e-15;
        }
    }
}

void CSRILU0::solve(const std::vector<double>& rhs, int offset, std::vector<double>& sol) const {
    if (nrows <= 0) return;
    // Substitution avant L * y = rhs (L a des 1 sur la diagonale)
    for (int r = 0; r < nrows; ++r) {
        double sum = rhs[offset + r];
        const int dp = diag_pos[r];
        if (dp >= 0) {
            for (int k = row_ptr[r]; k < dp; ++k) {
                sum -= lu_vals[k] * sol[offset + col_idx[k]];
            }
        }
        sol[offset + r] = sum;
    }
    // Substitution arrière U * x = y
    for (int r = nrows - 1; r >= 0; --r) {
        double sum = sol[offset + r];
        const int dp = diag_pos[r];
        if (dp >= 0) {
            for (int k = dp + 1; k < row_ptr[r + 1]; ++k) {
                sum -= lu_vals[k] * sol[offset + col_idx[k]];
            }
            sol[offset + r] = sum / lu_vals[dp];
        }
    }
}

void ILU0Preconditioner::init(const NavierStokesSolver* solver) {
    ns_solver = solver;
}

void ILU0Preconditioner::update(const FlowFields& fields, double dt) {
    (void)fields;
    (void)dt;
    if (!ns_solver) return;
    const int n  = ns_solver->n_owned_total;
    const int nu = ns_solver->n_owned_u;
    const int nv = ns_solver->n_owned_v;

    ilu_diag.assign(n, 1.0);
    for (int i = 0; i < nu; ++i) {
        ilu_diag[i] = (ns_solver->diag_u.size() > (size_t)i && std::abs(ns_solver->diag_u[i]) > 1.0e-15)
                      ? 1.0 / ns_solver->diag_u[i] : 1.0;
    }
    for (int i = 0; i < nv; ++i) {
        ilu_diag[nu + i] = (ns_solver->diag_v.size() > (size_t)i && std::abs(ns_solver->diag_v[i]) > 1.0e-15)
                           ? 1.0 / ns_solver->diag_v[i] : 1.0;
    }
    if (ns_solver->is_monolithic()) {
        const int np = ns_solver->n_owned_p;
        for (int i = 0; i < np; ++i) {
            ilu_diag[nu + nv + i] = (ns_solver->diag_p.size() > (size_t)i && std::abs(ns_solver->diag_p[i]) > 1.0e-15)
                                    ? 1.0 / ns_solver->diag_p[i] : 1.0;
        }
    }

    use_csr_ilu = (ns_solver->Fuu.nrows == nu && ns_solver->Fvv.nrows == nv);
    if (use_csr_ilu) {
        ilu_u.factorize(ns_solver->Fuu);
        ilu_v.factorize(ns_solver->Fvv);
        if (ns_solver->is_monolithic() && ns_solver->SchurLaplace.nrows == ns_solver->n_owned_p) {
            ilu_p.factorize(ns_solver->SchurLaplace);
        }
    }
}

void ILU0Preconditioner::apply(const std::vector<double>& z, std::vector<double>& r) const {
    const int n = static_cast<int>(z.size());
    r.resize(n);
    if (use_csr_ilu && ns_solver) {
        const int nu = ns_solver->n_owned_u;
        const int nv = ns_solver->n_owned_v;
        ilu_u.solve(z, 0, r);
        ilu_v.solve(z, nu, r);
        if (ns_solver->is_monolithic()) {
            const int np = ns_solver->n_owned_p;
            if (ns_solver->SchurLaplace.nrows == np && ilu_p.nrows == np) {
                ilu_p.solve(z, nu + nv, r);
            } else {
                for (int i = 0; i < np; ++i) {
                    r[nu + nv + i] = z[nu + nv + i] * ilu_diag[nu + nv + i];
                }
            }
        }
        return;
    }
    for (int i = 0; i < n; ++i) {
        const double d_inv = (ilu_diag.size() > (size_t)i) ? ilu_diag[i] : 1.0;
        r[i] = z[i] * d_inv;
    }
}

// =============================================================================
// 4. Préconditionneur par Blocs Triangulaires (Annexe E thèse M. El Ouafa / 2023)
// =============================================================================
void BlockTriangularPreconditioner::init(const NavierStokesSolver* solver) {
    ns_solver = solver;
}

void BlockTriangularPreconditioner::update(const FlowFields& fields, double dt) {
    if (!ns_solver) return;

    fields_ptr = &fields;
    last_dt = (dt > 1.0e-30) ? dt : 1.0;

    const Mesh2D& mesh = ns_solver->mesh;
    nx = mesh.nx_local;
    ny = mesh.ny_local;
    u_nx = nx + (mesh.is_boundary_right ? 1 : 0);
    v_ny = ny + (mesh.is_boundary_top ? 1 : 0);
    dx = mesh.dx;
    dy = mesh.dy;
    dvol = dx * dy;
    r_al = ns_solver->r_al;

    const int nu = ns_solver->n_owned_u;
    const int nv = ns_solver->n_owned_v;
    const int np = ns_solver->n_owned_p;

    if (r_p.size() != static_cast<size_t>(np)) r_p.assign(np, 0.0);
    if (rhs_u.size() != static_cast<size_t>(nu)) rhs_u.assign(nu, 0.0);
    if (rhs_v.size() != static_cast<size_t>(nv)) rhs_v.assign(nv, 0.0);
    if (r_u.size() != static_cast<size_t>(nu)) r_u.assign(nu, 0.0);
    if (r_v.size() != static_cast<size_t>(nv)) r_v.assign(nv, 0.0);
    if (pcd_rhs.size() != static_cast<size_t>(np)) pcd_rhs.assign(np, 0.0);
    if (rp_visc.size() != static_cast<size_t>(np)) rp_visc.assign(np, 0.0);
    if (b_mg_u.size() != static_cast<size_t>(np)) b_mg_u.assign(np, 0.0);
    if (b_mg_v.size() != static_cast<size_t>(np)) b_mg_v.assign(np, 0.0);

    const size_t p_halo_sz = static_cast<size_t>(mesh.nx_ghost * mesh.ny_ghost);
    const size_t u_halo_sz = static_cast<size_t>((mesh.nx_ghost + 1) * mesh.ny_ghost);
    const size_t v_halo_sz = static_cast<size_t>(mesh.nx_ghost * (mesh.ny_ghost + 1));
    if (rp_halo.size() != p_halo_sz) rp_halo.assign(p_halo_sz, 0.0);
    if (pcd_tmp.size() != p_halo_sz) pcd_tmp.assign(p_halo_sz, 0.0);
    if (ru_halo.size() != u_halo_sz) ru_halo.assign(u_halo_sz, 0.0);
    if (rv_halo.size() != v_halo_sz) rv_halo.assign(v_halo_sz, 0.0);
}

void BlockTriangularPreconditioner::apply(const std::vector<double>& z, std::vector<double>& r) const {
    if (!ns_solver) return;

    const Mesh2D& mesh = ns_solver->mesh;
    const int nu = ns_solver->n_owned_u;
    const int nv = ns_solver->n_owned_v;
    const int np = ns_solver->n_owned_p;
    const int n  = ns_solver->n_owned_total;
    const bool need_sync = (mesh.num_procs > 1) ||
                           !mesh.is_boundary_left || !mesh.is_boundary_right ||
                           !mesh.is_boundary_bottom || !mesh.is_boundary_top;

    r.assign(n, 0.0);

    if (ns_solver->is_monolithic()) {
        const int p_offset = nu + nv;
        const std::string& ptype = ns_solver->precond_type;
        const bool is_pcd = (ptype == "BT_PCD" || ptype == "BT_PCD_GMG");
        const bool is_gmg = (ptype == "BT_SBP_GMG" || ptype == "BT_PCD_GMG");
        const bool use_mg_vel = is_gmg && ns_solver->u_mg.is_init && ns_solver->v_mg.is_init;

        // 1. Inversion approchée du complément de Schur pression S_p^{-1}
        if (is_pcd && !ns_solver->compressible && fields_ptr != nullptr) {
            // PCD (El Ouafa C&F 2023 Éq. 20) :
            // r_p = (mu/dvol)*z_p + A_p^(1/rho)^{-1} [ (N_p^(1) + alpha/dt * M_p)(z_p/dvol) ]
            std::fill(pcd_tmp.begin(), pcd_tmp.end(), 0.0);
            const double c_time = (ns_solver->is_gear() && fields_ptr->has_nm1) ? 1.5 : 1.0;
            for (int j = 1; j <= ny; ++j) {
                for (int i = 1; i <= nx; ++i) {
                    const int c = (j - 1) * nx + (i - 1);
                    const int mc = mesh.cell_idx(i, j);
                    const double zp_ij = z[p_offset + c];
                    pcd_tmp[mc] = zp_ij / dvol;
                    rp_visc[c]  = (fields_ptr->mu[mc] / dvol) * zp_ij;
                }
            }
            if (need_sync) MpiComm::sync_cell_scalar(mesh, pcd_tmp);
            if (mesh.is_boundary_left)   for (int j = 0; j <= ny + 1; ++j) pcd_tmp[mesh.cell_idx(0, j)]      = pcd_tmp[mesh.cell_idx(1, j)];
            if (mesh.is_boundary_right)  for (int j = 0; j <= ny + 1; ++j) pcd_tmp[mesh.cell_idx(nx + 1, j)] = pcd_tmp[mesh.cell_idx(nx, j)];
            if (mesh.is_boundary_bottom) for (int i = 0; i <= nx + 1; ++i) pcd_tmp[mesh.cell_idx(i, 0)]      = pcd_tmp[mesh.cell_idx(i, 1)];
            if (mesh.is_boundary_top)    for (int i = 0; i <= nx + 1; ++i) pcd_tmp[mesh.cell_idx(i, ny + 1)] = pcd_tmp[mesh.cell_idx(i, ny)];

            if (ns_solver->enable_convection) {
                ns_solver->apply_Np(*fields_ptr, pcd_tmp, pcd_rhs);
            } else {
                std::fill(pcd_rhs.begin(), pcd_rhs.end(), 0.0);
            }
            for (int c = 0; c < np; ++c) {
                pcd_rhs[c] += (c_time / last_dt) * z[p_offset + c];
            }
            if (ptype == "BT_PCD_GMG" && ns_solver->pcd_mg.is_init) {
                std::fill(rp_halo.begin(), rp_halo.end(), 0.0);
                ns_solver->pcd_mg.vcycle(pcd_rhs, rp_halo, 1, true);
                for (int j = 1; j <= ny; ++j)
                    for (int i = 1; i <= nx; ++i) {
                        const int c = (j - 1) * nx + (i - 1);
                        r_p[c] = rp_halo[mesh.cell_idx(i, j)] + rp_visc[c];
                    }
            } else {
                auto p_idx_wrap = [](const Mesh2D& m, int i, int j) { return m.cell_idx(i, j); };
                rb_gs_5pt_2d(mesh, nx, ny, ns_solver->pcd_aW, ns_solver->pcd_aE,
                             ns_solver->pcd_aS, ns_solver->pcd_aN, ns_solver->pcd_aP,
                             pcd_rhs, rp_halo, 8, 1.15, MpiComm::sync_cell_scalar, p_idx_wrap, need_sync);
                for (int j = 1; j <= ny; ++j)
                    for (int i = 1; i <= nx; ++i) {
                        const int c = (j - 1) * nx + (i - 1);
                        r_p[c] = rp_halo[mesh.cell_idx(i, j)] + rp_visc[c];
                    }
            }
        } else if (is_gmg && ns_solver->schur_mg.is_init) {
            std::vector<double> rhs_p(z.begin() + p_offset, z.begin() + p_offset + np);
            std::fill(rp_halo.begin(), rp_halo.end(), 0.0);
            ns_solver->schur_mg.vcycle(rhs_p, rp_halo, 1, true);
            for (int j = 1; j <= ny; ++j)
                for (int i = 1; i <= nx; ++i)
                    r_p[(j - 1) * nx + (i - 1)] = rp_halo[mesh.cell_idx(i, j)];
        } else {
            solve_csr_block_ssor(
                ns_solver->SchurLaplace, mesh, nx, ny,
                [&](int i, int j) { return mesh.cell_idx(i, j); }, MpiComm::sync_cell_scalar,
                ns_solver->schur_bnd_W, ns_solver->schur_bnd_E,
                ns_solver->schur_bnd_S, ns_solver->schur_bnd_N,
                z, p_offset, r_p, rp_halo, n_schur_sweeps, ssor_omega, true);
        }

        // Élimination GLOBALE du mode constant de pression + synchronisation des halos pour G * r_p
        if (!ns_solver->compressible) {
            double local_sum = 0.0;
            for (int c = 0; c < np; ++c) local_sum += r_p[c];
            double global_sum_rp = MpiComm::global_sum(mesh, local_sum);
            double mean_rp = global_sum_rp / static_cast<double>(mesh.nx_global * mesh.ny_global);
            for (int j = 1; j <= ny; ++j) {
                for (int i = 1; i <= nx; ++i) {
                    int c = (j - 1) * nx + (i - 1);
                    r_p[c] -= mean_rp;
                    rp_halo[mesh.cell_idx(i, j)] = r_p[c];
                }
            }
        } else {
            for (int j = 1; j <= ny; ++j)
                for (int i = 1; i <= nx; ++i)
                    rp_halo[mesh.cell_idx(i, j)] = r_p[(j - 1) * nx + (i - 1)];
        }
        if (need_sync) {
            MpiComm::sync_cell_scalar(mesh, rp_halo);
        }

        // 2. Second membre pour vitesse : rhs_u = z_u - G_u * r_p, rhs_v = z_v - G_v * r_p
        rhs_u.assign(nu, 0.0);
        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= u_nx; ++i) {
                int dof = (j - 1) * u_nx + (i - 1);
                bool is_wall = (i == 1 && mesh.is_boundary_left) ||
                               (i == u_nx && mesh.is_boundary_right) ||
                               (ns_solver->is_u_face_in_obstacle(i, j) && ns_solver->get_u_obstacle_perm(i, j) <= 1.0e-12);
                if (is_wall) {
                    rhs_u[dof] = z[dof];
                } else {
                    double grad_p = (rp_halo[mesh.cell_idx(i, j)] - rp_halo[mesh.cell_idx(i - 1, j)]) * dy;
                    rhs_u[dof] = z[dof] - grad_p;
                }
            }
        }

        rhs_v.assign(nv, 0.0);
        for (int j = 1; j <= v_ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                int dof = (j - 1) * nx + (i - 1);
                bool is_wall = (j == 1 && mesh.is_boundary_bottom) ||
                               (j == v_ny && mesh.is_boundary_top) ||
                               (ns_solver->is_v_face_in_obstacle(i, j) && ns_solver->get_v_obstacle_perm(i, j) <= 1.0e-12);
                if (is_wall) {
                    rhs_v[dof] = z[nu + dof];
                } else {
                    double grad_p = (rp_halo[mesh.cell_idx(i, j)] - rp_halo[mesh.cell_idx(i, j - 1)]) * dx;
                    rhs_v[dof] = z[nu + dof] - grad_p;
                }
            }
        }

        // 3. Remontée Block Gauss-Seidel supérieure complète (El Ouafa C&F 2023 Alg. 2) :
        //    v -> sync_v + rhs_u -= F_uv * r_v -> u
        // 3a. Résolution Fvv * r_v = rhs_v
        if (use_mg_vel) {
            std::fill(rv_halo.begin(), rv_halo.end(), 0.0);
            for (int j = 1; j <= ny; ++j)
                for (int i = 1; i <= nx; ++i)
                    b_mg_v[(j - 1) * nx + (i - 1)] = rhs_v[(j - 1) * nx + (i - 1)];

            if (mesh.is_boundary_top) {
                for (int i = 1; i <= nx; ++i) {
                    const int d_top = ny * nx + (i - 1);
                    const int d_int = (ny - 1) * nx + (i - 1);
                    const double rhs_top = rhs_v[d_top] / std::max(1.0e-30, ns_solver->v_aP[d_top]);
                    if (ns_solver->bc.top.type == BCType::NEUMANN) {
                        b_mg_v[d_int] += ns_solver->v_aN[d_int] * rhs_top;
                    } else {
                        rv_halo[mesh.v_idx(i, ny + 1)] = rhs_top;
                        r_v[d_top] = rhs_top;
                        b_mg_v[d_int] += ns_solver->v_aN[d_int] * rhs_top;
                    }
                }
            }
            std::fill(rp_halo.begin(), rp_halo.end(), 0.0);
            ns_solver->v_mg.vcycle(b_mg_v, rp_halo, 1, true);
            for (int j = 1; j <= ny; ++j) {
                for (int i = 1; i <= nx; ++i) {
                    const double val = rp_halo[mesh.cell_idx(i, j)];
                    r_v[(j - 1) * nx + (i - 1)] = val;
                    rv_halo[mesh.v_idx(i, j)] = val;
                }
            }
            if (mesh.is_boundary_top) {
                for (int i = 1; i <= nx; ++i) {
                    const int d_top = ny * nx + (i - 1);
                    const int d_int = (ny - 1) * nx + (i - 1);
                    if (ns_solver->bc.top.type == BCType::NEUMANN) {
                        const double val = r_v[d_int] + rhs_v[d_top] / std::max(1.0e-30, ns_solver->v_aP[d_top]);
                        r_v[d_top] = val;
                        rv_halo[mesh.v_idx(i, ny + 1)] = val;
                    }
                }
            }
        } else {
            solve_csr_block_ssor(
                ns_solver->Fvv, mesh, nx, v_ny,
                [&](int i, int j) { return mesh.v_idx(i, j); }, MpiComm::sync_v,
                ns_solver->v_bnd_W, ns_solver->v_bnd_E,
                ns_solver->v_bnd_S, ns_solver->v_bnd_N,
                rhs_v, 0, r_v, rv_halo, n_sweeps, 1.0, true);
        }

        // 3b. Couplage BGS supérieur : rhs_u -= F_uv * r_v
        if (fields_ptr != nullptr) {
            if (need_sync) MpiComm::sync_v(mesh, rv_halo);
            ns_solver->apply_Fuv(*fields_ptr, rv_halo, rhs_u);
        }

        // 3c. Résolution Fuu * r_u = rhs_u
        if (use_mg_vel) {
            std::fill(ru_halo.begin(), ru_halo.end(), 0.0);
            for (int j = 1; j <= ny; ++j)
                for (int i = 1; i <= nx; ++i)
                    b_mg_u[(j - 1) * nx + (i - 1)] = rhs_u[(j - 1) * u_nx + (i - 1)];

            if (mesh.is_boundary_right) {
                for (int j = 1; j <= ny; ++j) {
                    const int d_rgt = (j - 1) * u_nx + nx;
                    const int d_int_u = (j - 1) * u_nx + (nx - 1);
                    const int d_int_p = (j - 1) * nx + (nx - 1);
                    const double rhs_rgt = rhs_u[d_rgt] / std::max(1.0e-30, ns_solver->u_aP[d_rgt]);
                    if (ns_solver->bc.right.type == BCType::NEUMANN) {
                        b_mg_u[d_int_p] += ns_solver->u_aE[d_int_u] * rhs_rgt;
                    } else {
                        r_u[d_rgt] = rhs_rgt;
                        b_mg_u[d_int_p] += ns_solver->u_aE[d_int_u] * rhs_rgt;
                    }
                }
            }
            std::fill(rp_halo.begin(), rp_halo.end(), 0.0);
            ns_solver->u_mg.vcycle(b_mg_u, rp_halo, 1, true);
            for (int j = 1; j <= ny; ++j) {
                for (int i = 1; i <= nx; ++i) {
                    r_u[(j - 1) * u_nx + (i - 1)] = rp_halo[mesh.cell_idx(i, j)];
                }
            }
            if (mesh.is_boundary_right) {
                for (int j = 1; j <= ny; ++j) {
                    const int d_rgt = (j - 1) * u_nx + nx;
                    const int d_int_u = (j - 1) * u_nx + (nx - 1);
                    if (ns_solver->bc.right.type == BCType::NEUMANN) {
                        r_u[d_rgt] = r_u[d_int_u] + rhs_u[d_rgt] / std::max(1.0e-30, ns_solver->u_aP[d_rgt]);
                    }
                }
            }
        } else {
            solve_csr_block_ssor(
                ns_solver->Fuu, mesh, u_nx, ny,
                [&](int i, int j) { return mesh.u_idx(i, j); }, MpiComm::sync_u,
                ns_solver->u_bnd_W, ns_solver->u_bnd_E,
                ns_solver->u_bnd_S, ns_solver->u_bnd_N,
                rhs_u, 0, r_u, ru_halo, n_sweeps, 1.0);
        }

        // 4. Assemblage dans r
        for (int i = 0; i < nu; ++i) r[i] = r_u[i];
        for (int i = 0; i < nv; ++i) r[nu + i] = r_v[i];
        for (int i = 0; i < np; ++i) r[p_offset + i] = r_p[i];

    } else {
        // Mode Lagrangien augmenté : préconditionnement parallèle sur Fuu et Fvv (CSR)
        if (ns_solver->Fuu.nrows == nu && ns_solver->Fvv.nrows == nv) {
            solve_csr_block_ssor(
                ns_solver->Fuu, mesh, u_nx, ny,
                [&](int i, int j) { return mesh.u_idx(i, j); }, MpiComm::sync_u,
                ns_solver->u_bnd_W, ns_solver->u_bnd_E,
                ns_solver->u_bnd_S, ns_solver->u_bnd_N,
                z, 0, r_u, ru_halo, 2, 1.0);

            solve_csr_block_ssor(
                ns_solver->Fvv, mesh, nx, v_ny,
                [&](int i, int j) { return mesh.v_idx(i, j); }, MpiComm::sync_v,
                ns_solver->v_bnd_W, ns_solver->v_bnd_E,
                ns_solver->v_bnd_S, ns_solver->v_bnd_N,
                z, nu, r_v, rv_halo, 2, 1.0);

            for (int i = 0; i < nu; ++i) r[i] = r_u[i];
            for (int i = 0; i < nv; ++i) r[nu + i] = r_v[i];
        } else {
            for (int i = 0; i < nu; ++i) {
                double du = (ns_solver->diag_u.size() > (size_t)i && std::abs(ns_solver->diag_u[i]) > 1.0e-15)
                            ? ns_solver->diag_u[i] : 1.0;
                r[i] = z[i] / du;
            }
            for (int i = 0; i < nv; ++i) {
                double dv = (ns_solver->diag_v.size() > (size_t)i && std::abs(ns_solver->diag_v[i]) > 1.0e-15)
                            ? ns_solver->diag_v[i] : 1.0;
                r[nu + i] = z[nu + i] / dv;
            }
        }
    }
}

// =============================================================================
// 5. Préconditionneur Personnalisé (Hook développeur)
// =============================================================================
void CustomPreconditioner::init(const NavierStokesSolver* solver) {
}

void CustomPreconditioner::update(const FlowFields& fields, double dt) {
}

void CustomPreconditioner::apply(const std::vector<double>& z, std::vector<double>& r) const {
    // Évaluation de la condition de contrôle
    if (custom_apply) {
        custom_apply(z, r);
    } else {
        // Calcul et assignation numérique
        r = z; // Préconditionneur identité par défaut
    }
}

// =============================================================================
// 6. Fabrique de Préconditionneurs (Factory Pattern)
// =============================================================================
std::unique_ptr<PreconditionerBase> PreconditionerFactory::create(const std::string& type) {
    // Déclaration de variable typée
    std::string upper_type = type;
    std::transform(upper_type.begin(), upper_type.end(), upper_type.begin(), ::toupper);

    // Évaluation de la condition de contrôle
    if (upper_type == "JACOBI" || upper_type == "DIAGONAL") {
        // Retour de fonction
        return std::make_unique<JacobiPreconditioner>();
    // Calcul et assignation numérique
    } else if (upper_type == "SSOR" || upper_type == "GAUSS_SEIDEL") {
        // Retour de fonction
        return std::make_unique<SSORPreconditioner>();
    // Calcul et assignation numérique
    } else if (upper_type == "RB_SSOR" || upper_type == "RB-SSOR" ||
               upper_type == "RB_GS" || upper_type == "RB-GS") {
        return std::make_unique<RBSSORPreconditioner>();
    } else if (upper_type == "ILU0" || upper_type == "ILU") {
        return std::make_unique<ILU0Preconditioner>();
    } else if (upper_type == "BLOCK_TRIANGULAR" || upper_type == "SCHUR" ||
               upper_type == "BT_SBP" || upper_type == "BT-SBP" ||
               upper_type == "BT_SBP_GMG" || upper_type == "BT-SBP-GMG" ||
               upper_type == "BT_PCD" || upper_type == "BT-PCD" ||
               upper_type == "BT_PCD_GMG" || upper_type == "BT-PCD-GMG" ||
               upper_type == "BT_GMG" || upper_type == "GMG" || upper_type == "PCD" ||
               upper_type == "PCD_GMG" ||
               upper_type == "BLOCK" || upper_type == "BLOCK_PRECONDITIONER" || upper_type == "BLOCK_PRECOND") {
        return std::make_unique<BlockTriangularPreconditioner>();
    // Calcul et assignation numérique
    } else if (upper_type == "CUSTOM") {
        // Retour de fonction
        return std::make_unique<CustomPreconditioner>();
    } else {
        // Défaut standard COVOF / Référence Académique : Jacobi diagonal
        return std::make_unique<JacobiPreconditioner>();
    }
}

} // namespace covof
