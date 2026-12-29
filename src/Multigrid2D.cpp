#include "covof/Multigrid2D.hpp"
#include "covof/MpiComm.hpp"
#include <algorithm>
#include <cmath>

namespace covof {

void MGLevel2D::exchange_halos() const {
    auto* self = const_cast<MGLevel2D*>(this);
    const int nx = nx_local;
    const int ny = ny_local;

    if (num_procs <= 1) {
        if (!is_boundary_left) {
            for (int j = 0; j <= ny + 1; ++j) {
                self->x[hidx(0, j)]      = self->x[hidx(nx, j)];
                self->x[hidx(nx + 1, j)] = self->x[hidx(1, j)];
            }
        }
        if (!is_boundary_bottom) {
            for (int i = 0; i <= nx + 1; ++i) {
                self->x[hidx(i, 0)]      = self->x[hidx(i, ny)];
                self->x[hidx(i, ny + 1)] = self->x[hidx(i, 1)];
            }
        }
        return;
    }

    MPI_Request reqs[8];
    int n_reqs = 0;

    for (int j = 1; j <= ny; ++j) {
        self->s_left[j - 1]  = x[hidx(1, j)];
        self->s_right[j - 1] = x[hidx(nx, j)];
    }
    if (rank_left != MPI_PROC_NULL) {
        MPI_Irecv(self->r_left.data(),  ny, MPI_DOUBLE, rank_left,  10, comm, &reqs[n_reqs++]);
        MPI_Isend(self->s_left.data(),  ny, MPI_DOUBLE, rank_left,  11, comm, &reqs[n_reqs++]);
    }
    if (rank_right != MPI_PROC_NULL) {
        MPI_Irecv(self->r_right.data(), ny, MPI_DOUBLE, rank_right, 11, comm, &reqs[n_reqs++]);
        MPI_Isend(self->s_right.data(), ny, MPI_DOUBLE, rank_right, 10, comm, &reqs[n_reqs++]);
    }
    if (n_reqs > 0) MPI_Waitall(n_reqs, reqs, MPI_STATUSES_IGNORE);
    if (rank_left != MPI_PROC_NULL) {
        for (int j = 1; j <= ny; ++j) self->x[hidx(0, j)] = r_left[j - 1];
    }
    if (rank_right != MPI_PROC_NULL) {
        for (int j = 1; j <= ny; ++j) self->x[hidx(nx + 1, j)] = r_right[j - 1];
    }

    n_reqs = 0;
    for (int i = 0; i <= nx + 1; ++i) {
        self->s_bot[i] = x[hidx(i, 1)];
        self->s_top[i] = x[hidx(i, ny)];
    }
    if (rank_bottom != MPI_PROC_NULL) {
        MPI_Irecv(self->r_bot.data(), nx + 2, MPI_DOUBLE, rank_bottom, 20, comm, &reqs[n_reqs++]);
        MPI_Isend(self->s_bot.data(), nx + 2, MPI_DOUBLE, rank_bottom, 21, comm, &reqs[n_reqs++]);
    }
    if (rank_top != MPI_PROC_NULL) {
        MPI_Irecv(self->r_top.data(), nx + 2, MPI_DOUBLE, rank_top,    21, comm, &reqs[n_reqs++]);
        MPI_Isend(self->s_top.data(), nx + 2, MPI_DOUBLE, rank_top,    20, comm, &reqs[n_reqs++]);
    }
    if (n_reqs > 0) MPI_Waitall(n_reqs, reqs, MPI_STATUSES_IGNORE);
    if (rank_bottom != MPI_PROC_NULL) {
        for (int i = 0; i <= nx + 1; ++i) self->x[hidx(i, 0)] = r_bot[i];
    }
    if (rank_top != MPI_PROC_NULL) {
        for (int i = 0; i <= nx + 1; ++i) self->x[hidx(i, ny + 1)] = r_top[i];
    }
}

void Multigrid2D::destroy() {
    lvl.clear();
    n_levels = 0;
    is_init = false;
}

void Multigrid2D::init(const Mesh2D& fine_mesh, int max_levels_in, int nu_pre_in,
                       int nu_post_in, int coarse_sweeps_in, double omega_in, bool zero_mean_in) {
    destroy();

    const int n_max = std::max(1, max_levels_in);
    std::vector<MGLevel2D> tmp_levels;
    tmp_levels.reserve(static_cast<size_t>(n_max));

    MGLevel2D base;
    base.nx_global = fine_mesh.nx_global;
    base.ny_global = fine_mesh.ny_global;
    base.nx_local  = fine_mesh.nx_local;
    base.ny_local  = fine_mesh.ny_local;
    base.i_offset  = fine_mesh.i_offset;
    base.j_offset  = fine_mesh.j_offset;
    base.dx = fine_mesh.dx;
    base.dy = fine_mesh.dy;
    base.comm = fine_mesh.comm;
    base.num_procs = fine_mesh.num_procs;
    base.rank_left   = fine_mesh.rank_left;
    base.rank_right  = fine_mesh.rank_right;
    base.rank_bottom = fine_mesh.rank_bottom;
    base.rank_top    = fine_mesh.rank_top;
    base.is_boundary_left   = fine_mesh.is_boundary_left;
    base.is_boundary_right  = fine_mesh.is_boundary_right;
    base.is_boundary_bottom = fine_mesh.is_boundary_bottom;
    base.is_boundary_top    = fine_mesh.is_boundary_top;
    tmp_levels.push_back(base);

    for (int l = 0; l < n_max - 1; ++l) {
        const MGLevel2D& cur = tmp_levels[l];
        bool cx = MpiComm::global_all_bool(fine_mesh, cur.nx_local >= 2 && (cur.nx_local % 2 == 0));
        bool cy = MpiComm::global_all_bool(fine_mesh, cur.ny_local >= 2 && (cur.ny_local % 2 == 0));
        if (!cx && !cy) break;

        tmp_levels[l].coarsen_x = cx;
        tmp_levels[l].coarsen_y = cy;

        MGLevel2D nxt = cur;
        nxt.coarsen_x = false;
        nxt.coarsen_y = false;
        if (cx) {
            nxt.nx_global /= 2;
            nxt.nx_local  /= 2;
            nxt.i_offset  /= 2;
            nxt.dx        *= 2.0;
        }
        if (cy) {
            nxt.ny_global /= 2;
            nxt.ny_local  /= 2;
            nxt.j_offset  /= 2;
            nxt.dy        *= 2.0;
        }
        tmp_levels.push_back(nxt);
        if (nxt.nx_global <= 2 && nxt.ny_global <= 2) break;
    }

    lvl = std::move(tmp_levels);
    n_levels = static_cast<int>(lvl.size());
    for (int l = 0; l < n_levels; ++l) {
        auto& lv = lvl[l];
        const size_t n_cell = static_cast<size_t>(lv.nx_local * lv.ny_local);
        const size_t n_halo = static_cast<size_t>((lv.nx_local + 2) * (lv.ny_local + 2));
        lv.aW.assign(n_cell, 0.0);
        lv.aE.assign(n_cell, 0.0);
        lv.aS.assign(n_cell, 0.0);
        lv.aN.assign(n_cell, 0.0);
        lv.aP.assign(n_cell, 1.0);
        lv.b.assign(n_cell, 0.0);
        lv.r.assign(n_cell, 0.0);
        lv.x.assign(n_halo, 0.0);

        lv.s_left.assign(static_cast<size_t>(lv.ny_local), 0.0);
        lv.r_left.assign(static_cast<size_t>(lv.ny_local), 0.0);
        lv.s_right.assign(static_cast<size_t>(lv.ny_local), 0.0);
        lv.r_right.assign(static_cast<size_t>(lv.ny_local), 0.0);
        lv.s_bot.assign(static_cast<size_t>(lv.nx_local + 2), 0.0);
        lv.r_bot.assign(static_cast<size_t>(lv.nx_local + 2), 0.0);
        lv.s_top.assign(static_cast<size_t>(lv.nx_local + 2), 0.0);
        lv.r_top.assign(static_cast<size_t>(lv.nx_local + 2), 0.0);
    }

    nu_pre = std::max(1, nu_pre_in);
    nu_post = std::max(1, nu_post_in);
    coarse_sweeps = std::max(4, coarse_sweeps_in);
    omega = omega_in;
    zero_mean = zero_mean_in;
    is_init = true;
}

void Multigrid2D::update_operator(const std::vector<double>& aW, const std::vector<double>& aE,
                                  const std::vector<double>& aS, const std::vector<double>& aN,
                                  const std::vector<double>& aP) {
    if (!is_init || lvl.empty()) return;
    lvl[0].aW = aW;
    lvl[0].aE = aE;
    lvl[0].aS = aS;
    lvl[0].aN = aN;
    lvl[0].aP = aP;

    for (int l = 0; l < n_levels - 1; ++l) {
        const auto& fine = lvl[l];
        auto& coarse = lvl[l + 1];
        const int nx_c = coarse.nx_local;
        const int ny_c = coarse.ny_local;
        const double sx = fine.coarsen_x ? 0.5 : 1.0;
        const double sy = fine.coarsen_y ? 0.5 : 1.0;
        const double s_m = 0.5 * (sx + sy);

        for (int jc = 1; jc <= ny_c; ++jc) {
            const int j0 = fine.coarsen_y ? (2 * jc - 1) : jc;
            const int j1 = fine.coarsen_y ? (2 * jc)     : jc;
            for (int ic = 1; ic <= nx_c; ++ic) {
                const int i0 = fine.coarsen_x ? (2 * ic - 1) : ic;
                const int i1 = fine.coarsen_x ? (2 * ic)     : ic;

                double sum_w = 0.0, sum_e = 0.0;
                for (int j = j0; j <= j1; ++j) {
                    sum_w += fine.aW[fine.cidx(i0, j)];
                    sum_e += fine.aE[fine.cidx(i1, j)];
                }
                double sum_s = 0.0, sum_n = 0.0;
                for (int i = i0; i <= i1; ++i) {
                    sum_s += fine.aS[fine.cidx(i, j0)];
                    sum_n += fine.aN[fine.cidx(i, j1)];
                }
                double sum_m = 0.0;
                for (int j = j0; j <= j1; ++j) {
                    for (int i = i0; i <= i1; ++i) {
                        const int fidx = fine.cidx(i, j);
                        const double m_f = fine.aP[fidx] - (fine.aW[fidx] + fine.aE[fidx] + fine.aS[fidx] + fine.aN[fidx]);
                        sum_m += std::max(0.0, m_f);
                    }
                }
                const int cidx = coarse.cidx(ic, jc);
                coarse.aW[cidx] = sx * sum_w;
                coarse.aE[cidx] = sx * sum_e;
                coarse.aS[cidx] = sy * sum_s;
                coarse.aN[cidx] = sy * sum_n;
                double ap_c = coarse.aW[cidx] + coarse.aE[cidx] + coarse.aS[cidx] + coarse.aN[cidx] + s_m * sum_m;
                if (ap_c <= 1.0e-30) ap_c = 1.0;
                coarse.aP[cidx] = ap_c;
            }
        }
    }
}

void Multigrid2D::rb_gs_smooth(int l, int n_sweeps, double w, bool skip_first_sync) const {
    auto& lv = lvl[l];
    const int nx = lv.nx_local;
    const int ny = lv.ny_local;
    const int ig0 = lv.i_offset;
    const int jg0 = lv.j_offset;
    const double om1 = 1.0 - w;

    for (int sweep = 0; sweep < n_sweeps; ++sweep) {
        for (int color = 0; color <= 1; ++color) {
            if (!(skip_first_sync && sweep == 0 && color == 0)) {
                lv.exchange_halos();
            }
            for (int j = 1; j <= ny; ++j) {
                const int i_start = 1 + ((color + ig0 + jg0 + j + 1) & 1);
                for (int i = i_start; i <= nx; i += 2) {
                    const int c = lv.cidx(i, j);
                    const double rhs_eff = lv.b[c]
                        + lv.aW[c] * lv.x[lv.hidx(i - 1, j)] + lv.aE[c] * lv.x[lv.hidx(i + 1, j)]
                        + lv.aS[c] * lv.x[lv.hidx(i, j - 1)] + lv.aN[c] * lv.x[lv.hidx(i, j + 1)];
                    const double x_new = rhs_eff / lv.aP[c];
                    lv.x[lv.hidx(i, j)] = om1 * lv.x[lv.hidx(i, j)] + w * x_new;
                }
            }
        }
    }
}

void Multigrid2D::compute_residual_and_restrict(int l) const {
    auto& fine = lvl[l];
    auto& coarse = lvl[l + 1];
    const int nx = fine.nx_local;
    const int ny = fine.ny_local;

    fine.exchange_halos();
    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            const int c = fine.cidx(i, j);
            const double ax = fine.aP[c] * fine.x[fine.hidx(i, j)]
                - fine.aW[c] * fine.x[fine.hidx(i - 1, j)] - fine.aE[c] * fine.x[fine.hidx(i + 1, j)]
                - fine.aS[c] * fine.x[fine.hidx(i, j - 1)] - fine.aN[c] * fine.x[fine.hidx(i, j + 1)];
            fine.r[c] = fine.b[c] - ax;
        }
    }

    const int nx_c = coarse.nx_local;
    const int ny_c = coarse.ny_local;
    for (int jc = 1; jc <= ny_c; ++jc) {
        const int j0 = fine.coarsen_y ? (2 * jc - 1) : jc;
        const int j1 = fine.coarsen_y ? (2 * jc)     : jc;
        for (int ic = 1; ic <= nx_c; ++ic) {
            const int i0 = fine.coarsen_x ? (2 * ic - 1) : ic;
            const int i1 = fine.coarsen_x ? (2 * ic)     : ic;
            double s = 0.0;
            for (int j = j0; j <= j1; ++j) {
                for (int i = i0; i <= i1; ++i) {
                    s += fine.r[fine.cidx(i, j)];
                }
            }
            coarse.b[coarse.cidx(ic, jc)] = s;
        }
    }
}

void Multigrid2D::prolongate_and_add(int l_coarse, int l_fine) const {
    const auto& coarse = lvl[l_coarse];
    auto& fine = lvl[l_fine];
    const int nx_c = coarse.nx_local;
    const int ny_c = coarse.ny_local;

    for (int jc = 1; jc <= ny_c; ++jc) {
        const int j0 = fine.coarsen_y ? (2 * jc - 1) : jc;
        const int j1 = fine.coarsen_y ? (2 * jc)     : jc;
        for (int ic = 1; ic <= nx_c; ++ic) {
            const int i0 = fine.coarsen_x ? (2 * ic - 1) : ic;
            const int i1 = fine.coarsen_x ? (2 * ic)     : ic;
            const double val = coarse.x[coarse.hidx(ic, jc)];
            for (int j = j0; j <= j1; ++j) {
                for (int i = i0; i <= i1; ++i) {
                    fine.x[fine.hidx(i, j)] += val;
                }
            }
        }
    }
}

void Multigrid2D::vcycle_recursive(int l, bool is_zero) const {
    if (l == n_levels - 1) {
        rb_gs_smooth(l, coarse_sweeps, omega, is_zero);
        if (zero_mean) {
            auto& lv = lvl[l];
            double s_loc = 0.0;
            for (int j = 1; j <= lv.ny_local; ++j) {
                for (int i = 1; i <= lv.nx_local; ++i) {
                    s_loc += lv.x[lv.hidx(i, j)];
                }
            }
            double s_glob = s_loc;
            if (lv.num_procs > 1) {
                MPI_Allreduce(&s_loc, &s_glob, 1, MPI_DOUBLE, MPI_SUM, lv.comm);
            }
            const double n_glob = std::max(1.0, static_cast<double>(lv.nx_global) * static_cast<double>(lv.ny_global));
            const double mean_x = s_glob / n_glob;
            for (int j = 1; j <= lv.ny_local; ++j) {
                for (int i = 1; i <= lv.nx_local; ++i) {
                    lv.x[lv.hidx(i, j)] -= mean_x;
                }
            }
        }
        return;
    }

    rb_gs_smooth(l, nu_pre, omega, is_zero);
    compute_residual_and_restrict(l);
    std::fill(lvl[l + 1].x.begin(), lvl[l + 1].x.end(), 0.0);
    vcycle_recursive(l + 1, true);
    prolongate_and_add(l + 1, l);
    rb_gs_smooth(l, nu_post, omega, false);
}

void Multigrid2D::vcycle(const std::vector<double>& rhs, std::vector<double>& sol_halo,
                         int n_cycles, bool zero_init) const {
    if (!is_init || lvl.empty()) return;
    auto& lv0 = lvl[0];
    const int nx = lv0.nx_local;
    const int ny = lv0.ny_local;
    lv0.b = rhs;

    if (zero_init) {
        std::fill(lv0.x.begin(), lv0.x.end(), 0.0);
    } else {
        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                lv0.x[lv0.hidx(i, j)] = sol_halo[j * (nx + 2) + i];
            }
        }
    }

    for (int cyc = 0; cyc < std::max(1, n_cycles); ++cyc) {
        vcycle_recursive(0, zero_init && (cyc == 0));
    }

    if (zero_mean) {
        double s_loc = 0.0;
        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                s_loc += lv0.x[lv0.hidx(i, j)];
            }
        }
        double s_glob = s_loc;
        if (lv0.num_procs > 1) {
            MPI_Allreduce(&s_loc, &s_glob, 1, MPI_DOUBLE, MPI_SUM, lv0.comm);
        }
        const double n_glob = std::max(1.0, static_cast<double>(lv0.nx_global) * static_cast<double>(lv0.ny_global));
        const double mean_x = s_glob / n_glob;
        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                lv0.x[lv0.hidx(i, j)] -= mean_x;
            }
        }
    }

    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            sol_halo[j * (nx + 2) + i] = lv0.x[lv0.hidx(i, j)];
        }
    }
}

void rb_gs_5pt_2d(const Mesh2D& mesh, int nx_loc, int ny_loc,
                  const std::vector<double>& aW, const std::vector<double>& aE,
                  const std::vector<double>& aS, const std::vector<double>& aN,
                  const std::vector<double>& aP, const std::vector<double>& rhs,
                  std::vector<double>& sol_halo, int n_sweeps, double omega,
                  void (*sync_fn)(const Mesh2D&, std::vector<double>&),
                  int (*idx_fn)(const Mesh2D&, int, int), bool need_sync) {
    std::fill(sol_halo.begin(), sol_halo.end(), 0.0);
    const int ig0 = mesh.i_offset;
    const int jg0 = mesh.j_offset;
    const double om1 = 1.0 - omega;

    for (int sweep = 0; sweep < n_sweeps; ++sweep) {
        for (int color = 0; color <= 1; ++color) {
            if (need_sync && !(sweep == 0 && color == 0)) {
                sync_fn(mesh, sol_halo);
            }
            for (int j = 1; j <= ny_loc; ++j) {
                const int i_start = 1 + ((color + ig0 + jg0 + j + 1) & 1);
                for (int i = i_start; i <= nx_loc; i += 2) {
                    const int dof = (j - 1) * nx_loc + (i - 1);
                    const double rhs_eff = rhs[dof]
                        + aW[dof] * sol_halo[idx_fn(mesh, i - 1, j)]
                        + aE[dof] * sol_halo[idx_fn(mesh, i + 1, j)]
                        + aS[dof] * sol_halo[idx_fn(mesh, i, j - 1)]
                        + aN[dof] * sol_halo[idx_fn(mesh, i, j + 1)];
                    const int cidx = idx_fn(mesh, i, j);
                    const double ap = std::max(1.0e-30, aP[dof]);
                    sol_halo[cidx] = om1 * sol_halo[cidx] + omega * (rhs_eff / ap);
                }
            }
        }
    }
}

} // namespace covof
