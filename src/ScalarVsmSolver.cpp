#include "covof/ScalarVsmSolver.hpp"
#include "covof/VelocityInterpolator.hpp"
#include "covof/MpiComm.hpp"
#include "covof/CSRMatrix.hpp"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>

namespace covof {

namespace {

inline double superbee_limiter(double r) {
    if (!std::isfinite(r) || r <= 0.0) return 0.0;
    return std::max({0.0, std::min(2.0 * r, 1.0), std::min(r, 2.0)});
}

inline double tvd_face_value(double phi_uu, double phi_u, double phi_d, double vel) {
    if (vel >= 0.0) {
        double denom = phi_d - phi_u;
        if (std::abs(denom) < 1.0e-30) return phi_u;
        double r = (phi_u - phi_uu) / denom;
        return phi_u + 0.5 * superbee_limiter(r) * denom;
    } else {
        double denom = phi_u - phi_d;
        if (std::abs(denom) < 1.0e-30) return phi_d;
        double r = (phi_d - phi_uu) / denom;
        return phi_d + 0.5 * superbee_limiter(r) * denom;
    }
}

inline bool is_cell_p2g_active(const Mesh2D& mesh, const int* active_mask, int ci, int cj, bool allow_bot_ghost) {
    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    if (ci < 0 || ci > nx + 1 || cj < 0 || cj > ny + 1) return false;
    if (ci == 0 && mesh.is_boundary_left) return false;
    if (ci == nx + 1 && mesh.is_boundary_right) return false;
    if (cj == 0 && mesh.is_boundary_bottom && !allow_bot_ghost) return false;
    if (cj == ny + 1 && mesh.is_boundary_top) return false;
    if (active_mask != nullptr && active_mask[mesh.cell_idx(ci, cj)] == 0) return false;
    return true;
}

void accumulate_p2g_overlaps(const Mesh2D& mesh, const std::vector<VsmParticle>& particles,
                             const int* active_mask, bool allow_bot_ghost, bool renorm_to_wp,
                             std::vector<double>& num_acc, std::vector<double>& den_acc) {
    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    const int total = mesh.nx_ghost * mesh.ny_ghost;
    num_acc.assign(static_cast<size_t>(total), 0.0);
    den_acc.assign(static_cast<size_t>(total), 0.0);

    for (const auto& p : particles) {
        if (!p.active) continue;
        const double wp = p.wx * p.wy;
        if (wp <= 1.0e-30) continue;
        const double xmin_p = p.x - 0.5 * p.wx;
        const double xmax_p = p.x + 0.5 * p.wx;
        const double ymin_p = p.y - 0.5 * p.wy;
        const double ymax_p = p.y + 0.5 * p.wy;

        double ov[9];
        int cidx[9];
        int cnt = 0;
        double ov_sum = 0.0;

        for (int dj = -1; dj <= 1; ++dj) {
            const int cj = p.cell_j + dj;
            if (cj < 0 || cj > ny + 1) continue;
            const double oy = std::max(0.0, std::min(ymax_p, mesh.yv(cj + 1)) - std::max(ymin_p, mesh.yv(cj)));
            if (oy <= 0.0) continue;
            for (int di = -1; di <= 1; ++di) {
                const int ci = p.cell_i + di;
                if (ci < 0 || ci > nx + 1) continue;
                if (!is_cell_p2g_active(mesh, active_mask, ci, cj, allow_bot_ghost)) continue;
                const double ox = std::max(0.0, std::min(xmax_p, mesh.xv(ci + 1)) - std::max(xmin_p, mesh.xv(ci)));
                if (ox <= 0.0) continue;
                const double w = ox * oy;
                ov[cnt] = w;
                cidx[cnt] = mesh.cell_idx(ci, cj);
                ov_sum += w;
                ++cnt;
            }
        }
        if (cnt > 0 && ov_sum > 1.0e-30) {
            const double scale_ov = renorm_to_wp ? (wp / ov_sum) : 1.0;
            for (int k = 0; k < cnt; ++k) {
                const double w = ov[k] * scale_ov;
                num_acc[cidx[k]] += p.phi * w;
                den_acc[cidx[k]] += w;
            }
        }
    }

    MpiComm::accumulate_cell_halo(mesh, num_acc);
    MpiComm::accumulate_cell_halo(mesh, den_acc);
}

void finalize_conservative_p2g(const Mesh2D& mesh, const std::vector<double>& num_acc,
                               const std::vector<double>& den_acc, const std::vector<double>& phi_fallback,
                               const std::vector<int>& active_mask, const std::vector<int>& cons_mask,
                               const std::vector<double>& vol_p2g, bool allow_compression,
                               double max_clip, std::vector<double>& phi_star) {
    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    const int total = mesh.nx_ghost * mesh.ny_ghost;
    phi_star.assign(static_cast<size_t>(total), 0.0);

    std::vector<double> phi_tilde(static_cast<size_t>(total), 0.0);
    std::vector<double> lo_c(static_cast<size_t>(total), 0.0);
    std::vector<double> hi_c(static_cast<size_t>(total), 0.0);

    double loc_min_t = std::numeric_limits<double>::max();
    double loc_max_t = std::numeric_limits<double>::lowest();

    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            const int idx = mesh.cell_idx(i, j);
            if (!active_mask.empty() && active_mask[idx] == 0) {
                phi_tilde[idx] = 0.0;
                phi_star[idx] = 0.0;
                continue;
            }
            const double v_eff = std::max(1.0e-30, vol_p2g[idx]);
            if (cons_mask[idx] != 0) {
                if (den_acc[idx] > 1.0e-30) {
                    phi_tilde[idx] = num_acc[idx] / den_acc[idx];
                } else {
                    phi_tilde[idx] = (phi_fallback.size() == static_cast<size_t>(total)) ? phi_fallback[idx] : 0.0;
                }
                phi_star[idx] = num_acc[idx] / v_eff;
                loc_min_t = std::min(loc_min_t, phi_tilde[idx]);
                loc_max_t = std::max(loc_max_t, phi_tilde[idx]);
            } else {
                phi_star[idx] = (den_acc[idx] > 1.0e-30) ? (num_acc[idx] / std::max(v_eff, den_acc[idx])) : 0.0;
                phi_tilde[idx] = phi_star[idx];
            }
        }
    }

    if (allow_compression) {
        if (max_clip > 0.0) {
            const int max_passes = std::max(1, std::max(nx, ny));
            for (int pass = 0; pass < max_passes; ++pass) {
                MpiComm::sync_cell_scalar(mesh, phi_star);
                std::vector<double> delta_recv(static_cast<size_t>(total), 0.0);
                double loc_moved = 0.0;
                for (int j = 1; j <= ny; ++j) {
                    for (int i = 1; i <= nx; ++i) {
                        const int idx = mesh.cell_idx(i, j);
                        if (cons_mask[idx] == 0 || phi_star[idx] <= max_clip) continue;
                        const double v_c = std::max(1.0e-30, vol_p2g[idx]);
                        const double ex = (phi_star[idx] - max_clip) * v_c;
                        double cap_sum = 0.0;
                        int nbrs[8];
                        double caps[8];
                        int ncnt = 0;
                        for (int dj = -1; dj <= 1; ++dj) {
                            for (int di = -1; di <= 1; ++di) {
                                if (di == 0 && dj == 0) continue;
                                const int ni = i + di, nj = j + dj;
                                if ((ni == 0 && mesh.is_boundary_left) || (ni == nx + 1 && mesh.is_boundary_right) ||
                                    (nj == 0 && mesh.is_boundary_bottom) || (nj == ny + 1 && mesh.is_boundary_top)) continue;
                                const int nidx = mesh.cell_idx(ni, nj);
                                if (!active_mask.empty() && active_mask[nidx] == 0) continue;
                                const double cap = std::max(0.0, (max_clip - phi_star[nidx]) * mesh.dx * mesh.dy);
                                if (cap > 0.0) {
                                    nbrs[ncnt] = nidx;
                                    caps[ncnt] = cap;
                                    cap_sum += cap;
                                    ++ncnt;
                                }
                            }
                        }
                        if (cap_sum > 1.0e-30) {
                            const double give = std::min(ex, 0.125 * cap_sum);
                            phi_star[idx] -= give / v_c;
                            loc_moved += give;
                            for (int k = 0; k < ncnt; ++k) delta_recv[nbrs[k]] += (give / cap_sum) * caps[k];
                        }
                    }
                }
                MpiComm::accumulate_cell_halo(mesh, delta_recv);
                for (int j = 1; j <= ny; ++j) {
                    for (int i = 1; i <= nx; ++i) {
                        const int idx = mesh.cell_idx(i, j);
                        if (cons_mask[idx] != 0) phi_star[idx] += delta_recv[idx] / std::max(1.0e-30, vol_p2g[idx]);
                    }
                }
                if (MpiComm::global_max(mesh, loc_moved) <= 1.0e-30) break;
            }
        }
        return;
    }

    const double glob_min_t = -MpiComm::global_max(mesh, (loc_min_t > 1.0e200) ? 0.0 : -loc_min_t);
    const bool non_neg = (glob_min_t >= -1.0e-14);
    MpiComm::sync_cell_scalar(mesh, phi_tilde);

    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            const int idx = mesh.cell_idx(i, j);
            if (cons_mask[idx] == 0) continue;
            double lo = phi_tilde[idx];
            double hi = phi_tilde[idx];
            for (int dj = -1; dj <= 1; ++dj) {
                for (int di = -1; di <= 1; ++di) {
                    const int ni = i + di, nj = j + dj;
                    if ((ni == 0 && mesh.is_boundary_left) || (ni == nx + 1 && mesh.is_boundary_right) ||
                        (nj == 0 && mesh.is_boundary_bottom) || (nj == ny + 1 && mesh.is_boundary_top)) continue;
                    const int nidx = mesh.cell_idx(ni, nj);
                    if (!active_mask.empty() && active_mask[nidx] == 0) continue;
                    lo = std::min(lo, phi_tilde[nidx]);
                    hi = std::max(hi, phi_tilde[nidx]);
                }
            }
            lo_c[idx] = non_neg ? std::max(0.0, lo) : lo;
            hi_c[idx] = non_neg ? std::max(0.0, hi) : hi;
        }
    }
    MpiComm::sync_cell_scalar(mesh, lo_c);
    MpiComm::sync_cell_scalar(mesh, hi_c);

    const int max_passes = std::max(1, std::max(nx, ny));
    for (int pass = 0; pass < max_passes; ++pass) {
        MpiComm::sync_cell_scalar(mesh, phi_star);
        std::vector<double> delta_recv(static_cast<size_t>(total), 0.0);
        double loc_moved = 0.0;
        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                const int idx = mesh.cell_idx(i, j);
                if (cons_mask[idx] == 0) continue;
                const double v_c = std::max(1.0e-30, vol_p2g[idx]);
                const double val = phi_star[idx];
                if (val <= hi_c[idx] && val >= lo_c[idx]) continue;

                const bool over = (val > hi_c[idx]);
                const double amt = over ? (val - hi_c[idx]) * v_c : (lo_c[idx] - val) * v_c;
                int nbrs[8];
                double caps[8];
                int ncnt = 0;
                double cap_sum = 0.0;
                for (int dj = -1; dj <= 1; ++dj) {
                    for (int di = -1; di <= 1; ++di) {
                        if (di == 0 && dj == 0) continue;
                        const int ni = i + di, nj = j + dj;
                        if ((ni == 0 && mesh.is_boundary_left) || (ni == nx + 1 && mesh.is_boundary_right) ||
                            (nj == 0 && mesh.is_boundary_bottom) || (nj == ny + 1 && mesh.is_boundary_top)) continue;
                        const int nidx = mesh.cell_idx(ni, nj);
                        if (!active_mask.empty() && active_mask[nidx] == 0) continue;
                        const double cap = over ? std::max(0.0, (hi_c[nidx] - phi_star[nidx]) * mesh.dx * mesh.dy)
                                                : std::max(0.0, (phi_star[nidx] - lo_c[nidx]) * mesh.dx * mesh.dy);
                        if (cap > 0.0) {
                            nbrs[ncnt] = nidx;
                            caps[ncnt] = cap;
                            cap_sum += cap;
                            ++ncnt;
                        }
                    }
                }
                if (cap_sum > 1.0e-30) {
                    const double move_m = std::min(amt, 0.125 * cap_sum);
                    phi_star[idx] += (over ? -move_m : move_m) / v_c;
                    loc_moved += move_m;
                    for (int k = 0; k < ncnt; ++k) {
                        delta_recv[nbrs[k]] += (over ? 1.0 : -1.0) * (move_m / cap_sum) * caps[k];
                    }
                }
            }
        }
        MpiComm::accumulate_cell_halo(mesh, delta_recv);
        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                const int idx = mesh.cell_idx(i, j);
                if (cons_mask[idx] != 0) phi_star[idx] += delta_recv[idx] / std::max(1.0e-30, vol_p2g[idx]);
            }
        }
        if (MpiComm::global_max(mesh, loc_moved) <= 1.0e-30) break;
    }
}

void apply_conservative_overlap_flip(const Mesh2D& mesh, std::vector<VsmParticle>& particles,
                                     const int* active_mask, bool allow_bot_ghost, bool renorm_to_wp,
                                     bool non_neg, const std::vector<double>& num_acc,
                                     const std::vector<double>& den_acc, const std::vector<double>& vol_p2g,
                                     const std::vector<double>& phi_star, const std::vector<double>& phi_np1) {
    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    const int total = mesh.nx_ghost * mesh.ny_ghost;

    std::vector<double> m_target(static_cast<size_t>(total), 0.0);
    std::vector<double> scale_cell(static_cast<size_t>(total), 1.0);
    std::vector<double> add_cell(static_cast<size_t>(total), 0.0);

    double loc_def = 0.0, loc_avail = 0.0;
    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            const int idx = mesh.cell_idx(i, j);
            if (active_mask != nullptr && active_mask[idx] == 0) continue;
            const double v_c = std::max(1.0e-30, vol_p2g[idx]);
            const double dm = (phi_np1[idx] - phi_star[idx]) * v_c;
            double mt = num_acc[idx] + dm;
            if (non_neg && mt < 0.0) {
                loc_def += (-mt);
                mt = 0.0;
            }
            m_target[idx] = mt;
            if (non_neg && mt > 0.0) loc_avail += mt;
        }
    }
    if (non_neg) {
        const double g_def = MpiComm::global_sum(mesh, loc_def);
        const double g_avail = MpiComm::global_sum(mesh, loc_avail);
        if (g_def > 1.0e-30 && g_avail > g_def) {
            const double f = 1.0 - g_def / g_avail;
            for (int j = 1; j <= ny; ++j) {
                for (int i = 1; i <= nx; ++i) {
                    const int idx = mesh.cell_idx(i, j);
                    if (m_target[idx] > 0.0) m_target[idx] *= f;
                }
            }
        }
    }

    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            const int idx = mesh.cell_idx(i, j);
            if (active_mask != nullptr && active_mask[idx] == 0) {
                scale_cell[idx] = 1.0;
                add_cell[idx] = 0.0;
                continue;
            }
            if (den_acc[idx] <= 1.0e-30) {
                scale_cell[idx] = 0.0;
                add_cell[idx] = phi_np1[idx];
            } else if (m_target[idx] >= num_acc[idx] || !non_neg) {
                scale_cell[idx] = 1.0;
                add_cell[idx] = (m_target[idx] - num_acc[idx]) / den_acc[idx];
            } else if (num_acc[idx] > 1.0e-30) {
                scale_cell[idx] = m_target[idx] / num_acc[idx];
                add_cell[idx] = 0.0;
            } else {
                scale_cell[idx] = 0.0;
                add_cell[idx] = 0.0;
            }
        }
    }

    MpiComm::sync_cell_scalar(mesh, scale_cell);
    MpiComm::sync_cell_scalar(mesh, add_cell);
    if (allow_bot_ghost && mesh.is_boundary_bottom) {
        for (int i = 0; i <= nx + 1; ++i) {
            scale_cell[mesh.cell_idx(i, 0)] = 1.0;
            add_cell[mesh.cell_idx(i, 0)] = 0.0;
        }
    }

    for (auto& p : particles) {
        if (!p.active) continue;
        const double wp = p.wx * p.wy;
        if (wp <= 1.0e-30) continue;
        const double xmin_p = p.x - 0.5 * p.wx;
        const double xmax_p = p.x + 0.5 * p.wx;
        const double ymin_p = p.y - 0.5 * p.wy;
        const double ymax_p = p.y + 0.5 * p.wy;

        double ov[9];
        int cidx[9];
        int cnt = 0;
        double ov_sum = 0.0;

        for (int dj = -1; dj <= 1; ++dj) {
            const int cj = p.cell_j + dj;
            if (cj < 0 || cj > ny + 1) continue;
            const double oy = std::max(0.0, std::min(ymax_p, mesh.yv(cj + 1)) - std::max(ymin_p, mesh.yv(cj)));
            if (oy <= 0.0) continue;
            for (int di = -1; di <= 1; ++di) {
                const int ci = p.cell_i + di;
                if (ci < 0 || ci > nx + 1) continue;
                if (!is_cell_p2g_active(mesh, active_mask, ci, cj, allow_bot_ghost)) continue;
                const double ox = std::max(0.0, std::min(xmax_p, mesh.xv(ci + 1)) - std::max(xmin_p, mesh.xv(ci)));
                if (ox <= 0.0) continue;
                const double w = ox * oy;
                ov[cnt] = w;
                cidx[cnt] = mesh.cell_idx(ci, cj);
                ov_sum += w;
                ++cnt;
            }
        }
        if (cnt > 0 && ov_sum > 1.0e-30) {
            const double denom = renorm_to_wp ? ov_sum : wp;
            double acc_phi = (renorm_to_wp ? 0.0 : (1.0 - std::min(1.0, ov_sum / wp)) * p.phi);
            for (int k = 0; k < cnt; ++k) {
                const double w_frac = ov[k] / denom;
                const int cid = cidx[k];
                acc_phi += w_frac * (scale_cell[cid] * p.phi + add_cell[cid]);
            }
            p.phi = non_neg ? std::max(0.0, acc_phi) : acc_phi;
        }
    }
}

bool confine_air_particles_to_liquid(const Mesh2D& mesh, const std::vector<int>& active_mask,
                                     const FlowFields& fields_np1, bool enable_two_phase,
                                     const ScalarTransportConfig& s_cfg, std::vector<VsmParticle>& particles) {
    if (!enable_two_phase || !s_cfg.phase_confined) return false;
    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    const double dx = mesh.dx;
    const double dy = mesh.dy;
    bool moved_to_halo = false;

    for (auto& p : particles) {
        if (!p.active) continue;
        const int c_idx = mesh.cell_idx(p.cell_i, p.cell_j);
        if (active_mask[c_idx] != 0) continue;
        if (s_cfg.mask_obstacles && !fields_np1.solid_mask.empty() && fields_np1.solid_mask[c_idx] != 0) {
            p.active = false;
            continue;
        }
        int best_i = -1, best_j = -1;
        double best_d2 = std::numeric_limits<double>::max();
        double best_C = -1.0;

        // Priorité au voisinage immédiat (1 anneau incluant les halos MPI pour indépendance au découpage)
        for (int dj = -1; dj <= 1; ++dj) {
            for (int di = -1; di <= 1; ++di) {
                const int ni = p.cell_i + di;
                const int nj = p.cell_j + dj;
                if (!is_cell_p2g_active(mesh, active_mask.data(), ni, nj, false)) continue;
                const double ddx = p.x - mesh.xc(ni);
                const double ddy = p.y - mesh.yc(nj);
                const double d2 = ddx * ddx + ddy * ddy;
                const double cv = fields_np1.C[mesh.cell_idx(ni, nj)];
                if (d2 < best_d2 - 1.0e-15 || (std::abs(d2 - best_d2) <= 1.0e-15 && cv > best_C)) {
                    best_d2 = d2;
                    best_C = cv;
                    best_i = ni;
                    best_j = nj;
                }
            }
        }

        const int r_max_loc = std::max(nx, ny);
        for (int r = 2; r <= r_max_loc && best_i < 0; ++r) {
            const int i0 = std::max(1, p.cell_i - r);
            const int i1 = std::min(nx, p.cell_i + r);
            const int j0 = std::max(1, p.cell_j - r);
            const int j1 = std::min(ny, p.cell_j + r);
            for (int nj = j0; nj <= j1; ++nj) {
                for (int ni = i0; ni <= i1; ++ni) {
                    const int nidx = mesh.cell_idx(ni, nj);
                    if (active_mask[nidx] == 0) continue;
                    const double ddx = p.x - mesh.xc(ni);
                    const double ddy = p.y - mesh.yc(nj);
                    const double d2 = ddx * ddx + ddy * ddy;
                    const double cv = fields_np1.C[nidx];
                    if (d2 < best_d2 - 1.0e-15 || (std::abs(d2 - best_d2) <= 1.0e-15 && cv > best_C)) {
                        best_d2 = d2;
                        best_C = cv;
                        best_i = ni;
                        best_j = nj;
                    }
                }
            }
        }
        if (best_i >= 1 && best_i <= nx && best_j >= 1 && best_j <= ny) {
            const double mx = std::min(0.25 * dx, 0.25 * p.wx);
            const double my = std::min(0.25 * dy, 0.25 * p.wy);
            p.x = std::clamp(p.x, mesh.xv(best_i) + mx, mesh.xv(best_i + 1) - mx);
            p.y = std::clamp(p.y, mesh.yv(best_j) + my, mesh.yv(best_j + 1) - my);
            p.cell_i = best_i;
            p.cell_j = best_j;
            continue;
        }
        if (best_i >= 0) {
            const double mx = std::min(0.25 * dx, 0.25 * p.wx);
            const double my = std::min(0.25 * dy, 0.25 * p.wy);
            p.x = std::clamp(p.x, mesh.xv(best_i) + mx, mesh.xv(best_i + 1) - mx);
            p.y = std::clamp(p.y, mesh.yv(best_j) + my, mesh.yv(best_j + 1) - my);
            moved_to_halo = true;
        }
    }
    return MpiComm::global_max(mesh, moved_to_halo ? 1.0 : 0.0) > 0.5;
}

void redistribute_drying_air_cells(const Mesh2D& mesh, const std::vector<int>& active_mask,
                                   const FlowFields& fields_np1, bool enable_two_phase,
                                   bool phase_confined, bool mask_obstacles,
                                   std::vector<double>& S) {
    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    if (enable_two_phase && phase_confined) {
        MpiComm::sync_cell_scalar(mesh, S);
        std::vector<double> dS_evac(S.size(), 0.0);
        double loc_orphan = 0.0;
        double loc_act_cnt = 0.0;
        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                const int idx = mesh.cell_idx(i, j);
                if (active_mask[idx] != 0) {
                    loc_act_cnt += 1.0;
                    continue;
                }
                const bool in_solid = mask_obstacles && !fields_np1.solid_mask.empty() && (fields_np1.solid_mask[idx] != 0);
                if (in_solid || S[idx] <= 0.0) continue;
                int nbrs[8];
                int ncnt = 0;
                for (int dj = -1; dj <= 1; ++dj) {
                    for (int di = -1; di <= 1; ++di) {
                        if (di == 0 && dj == 0) continue;
                        const int ni = i + di, nj = j + dj;
                        if ((ni == 0 && mesh.is_boundary_left) || (ni == nx + 1 && mesh.is_boundary_right) ||
                            (nj == 0 && mesh.is_boundary_bottom) || (nj == ny + 1 && mesh.is_boundary_top)) continue;
                        const int nidx = mesh.cell_idx(ni, nj);
                        if (active_mask[nidx] != 0) nbrs[ncnt++] = nidx;
                    }
                }
                if (ncnt > 0) {
                    const double share = S[idx] / static_cast<double>(ncnt);
                    for (int k = 0; k < ncnt; ++k) dS_evac[nbrs[k]] += share;
                    S[idx] = 0.0;
                } else {
                    int best_idx = -1;
                    int best_d2 = std::numeric_limits<int>::max();
                    const int r_max = std::max(nx, ny);
                    for (int r = 2; r <= r_max && best_idx < 0; ++r) {
                        for (int dj = -r; dj <= r; ++dj) {
                            const int nj = j + dj;
                            if (nj < 1 || nj > ny) continue;
                            for (int di = -r; di <= r; ++di) {
                                const int ni = i + di;
                                if (ni < 1 || ni > nx) continue;
                                const int nidx = mesh.cell_idx(ni, nj);
                                if (active_mask[nidx] != 0) {
                                    const int d2 = di * di + dj * dj;
                                    if (d2 < best_d2) {
                                        best_d2 = d2;
                                        best_idx = nidx;
                                    }
                                }
                            }
                        }
                    }
                    if (best_idx >= 0) {
                        dS_evac[best_idx] += S[idx];
                    } else {
                        loc_orphan += S[idx];
                    }
                    S[idx] = 0.0;
                }
            }
        }
        MpiComm::accumulate_cell_halo(mesh, dS_evac);
        const double g_orphan = MpiComm::global_sum(mesh, loc_orphan);
        const double g_act_cnt = MpiComm::global_sum(mesh, loc_act_cnt);
        const double orphan_add = (g_orphan > 0.0 && g_act_cnt > 0.5) ? (g_orphan / g_act_cnt) : 0.0;
        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                const int idx = mesh.cell_idx(i, j);
                S[idx] = (active_mask[idx] != 0) ? std::max(0.0, S[idx] + dS_evac[idx] + orphan_add) : 0.0;
            }
        }
        return;
    }
    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            const int idx = mesh.cell_idx(i, j);
            S[idx] = (active_mask[idx] != 0) ? std::max(0.0, S[idx]) : 0.0;
        }
    }
}

void exchange_tvd_mpi_face_values(const Mesh2D& mesh, const std::vector<double>& state,
                                  const FlowFields& fields, const int* active_mask,
                                  std::vector<double>& phi_L_pos, std::vector<double>& phi_L_neg,
                                  std::vector<double>& phi_R_pos, std::vector<double>& phi_R_neg,
                                  std::vector<double>& phi_B_pos, std::vector<double>& phi_B_neg,
                                  std::vector<double>& phi_T_pos, std::vector<double>& phi_T_neg) {
    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    auto is_act = [&](int i, int j) {
        return (active_mask == nullptr) || (active_mask[mesh.cell_idx(i, j)] != 0);
    };

    if (mesh.dims[0] > 1) {
        phi_L_pos.assign(static_cast<size_t>(ny + 2), 0.0);
        phi_L_neg.assign(static_cast<size_t>(ny + 2), 0.0);
        phi_R_pos.assign(static_cast<size_t>(ny + 2), 0.0);
        phi_R_neg.assign(static_cast<size_t>(ny + 2), 0.0);

        if (!mesh.is_boundary_right) {
            const int i_uu = std::max(0, nx - 1);
            for (int j = 1; j <= ny; ++j) {
                if (!is_act(nx, j) || !is_act(nx + 1, j)) continue;
                const double u_f = fields.u[mesh.u_idx(nx + 1, j)];
                if (u_f >= 0.0) {
                    phi_R_pos[j] = tvd_face_value(state[mesh.cell_idx(i_uu, j)],
                                                  state[mesh.cell_idx(nx, j)],
                                                  state[mesh.cell_idx(nx + 1, j)], u_f);
                }
            }
        }
        if (!mesh.is_boundary_left) {
            const int i_uu = std::min(nx + 1, 2);
            for (int j = 1; j <= ny; ++j) {
                if (!is_act(0, j) || !is_act(1, j)) continue;
                const double u_f = fields.u[mesh.u_idx(1, j)];
                if (u_f < 0.0) {
                    phi_L_neg[j] = tvd_face_value(state[mesh.cell_idx(i_uu, j)],
                                                  state[mesh.cell_idx(0, j)],
                                                  state[mesh.cell_idx(1, j)], u_f);
                }
            }
        }
        MPI_Sendrecv(phi_R_pos.data(), ny + 2, MPI_DOUBLE, mesh.rank_right, 751,
                     phi_L_pos.data(), ny + 2, MPI_DOUBLE, mesh.rank_left,  751,
                     mesh.comm, MPI_STATUS_IGNORE);
        MPI_Sendrecv(phi_L_neg.data(), ny + 2, MPI_DOUBLE, mesh.rank_left,  752,
                     phi_R_neg.data(), ny + 2, MPI_DOUBLE, mesh.rank_right, 752,
                     mesh.comm, MPI_STATUS_IGNORE);
    }

    if (mesh.dims[1] > 1) {
        phi_B_pos.assign(static_cast<size_t>(nx + 2), 0.0);
        phi_B_neg.assign(static_cast<size_t>(nx + 2), 0.0);
        phi_T_pos.assign(static_cast<size_t>(nx + 2), 0.0);
        phi_T_neg.assign(static_cast<size_t>(nx + 2), 0.0);

        if (!mesh.is_boundary_top) {
            const int j_uu = std::max(0, ny - 1);
            for (int i = 1; i <= nx; ++i) {
                if (!is_act(i, ny) || !is_act(i, ny + 1)) continue;
                const double v_f = fields.v[mesh.v_idx(i, ny + 1)];
                if (v_f >= 0.0) {
                    phi_T_pos[i] = tvd_face_value(state[mesh.cell_idx(i, j_uu)],
                                                  state[mesh.cell_idx(i, ny)],
                                                  state[mesh.cell_idx(i, ny + 1)], v_f);
                }
            }
        }
        if (!mesh.is_boundary_bottom) {
            const int j_uu = std::min(ny + 1, 2);
            for (int i = 1; i <= nx; ++i) {
                if (!is_act(i, 0) || !is_act(i, 1)) continue;
                const double v_f = fields.v[mesh.v_idx(i, 1)];
                if (v_f < 0.0) {
                    phi_B_neg[i] = tvd_face_value(state[mesh.cell_idx(i, j_uu)],
                                                  state[mesh.cell_idx(i, 0)],
                                                  state[mesh.cell_idx(i, 1)], v_f);
                }
            }
        }
        MPI_Sendrecv(phi_T_pos.data(), nx + 2, MPI_DOUBLE, mesh.rank_top,    753,
                     phi_B_pos.data(), nx + 2, MPI_DOUBLE, mesh.rank_bottom, 753,
                     mesh.comm, MPI_STATUS_IGNORE);
        MPI_Sendrecv(phi_B_neg.data(), nx + 2, MPI_DOUBLE, mesh.rank_bottom, 754,
                     phi_T_neg.data(), nx + 2, MPI_DOUBLE, mesh.rank_top,    754,
                     mesh.comm, MPI_STATUS_IGNORE);
    }
}

void build_effective_diffusivity(const Mesh2D& mesh, double gamma_mol, double sc_t,
                                 const FlowFields& fields, const TurbulenceConfig* turb_cfg,
                                 const BiofilmConfig* bio_cfg,
                                 std::vector<double>& gamma_eff) {
    const bool turb_on = (turb_cfg && turb_cfg->enabled && !fields.mu_t.empty());
    const bool bio_on = (bio_cfg && bio_cfg->enabled && !fields.B.empty() && !fields.eps_f.empty());
    if (!turb_on && !bio_on) {
        gamma_eff.clear();
        return;
    }
    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    const double inv_sct = 1.0 / std::max(1.0e-6, sc_t);
    const size_t ncells = static_cast<size_t>(mesh.nx_ghost * mesh.ny_ghost);
    gamma_eff.assign(ncells, std::max(0.0, gamma_mol));
    for (size_t k = 0; k < ncells; ++k) {
        double g_mol_loc = std::max(0.0, gamma_mol);
        if (bio_on) {
            g_mol_loc *= biofilm_diffusivity_factor(fields.B[k], fields.eps_f[k], *bio_cfg);
        }
        double g_turb_loc = 0.0;
        if (turb_on) {
            const double rho_k = (!fields.rho.empty()) ? std::max(1.0e-12, fields.rho[k]) : 1.0;
            g_turb_loc = std::max(0.0, fields.mu_t[k]) * inv_sct / rho_k;
        }
        gamma_eff[k] = g_mol_loc + g_turb_loc;
    }
    MpiComm::sync_cell_scalar(mesh, gamma_eff);
    if (mesh.is_boundary_left)   for (int j = 0; j <= ny + 1; ++j) gamma_eff[mesh.cell_idx(0, j)]      = gamma_eff[mesh.cell_idx(1, j)];
    if (mesh.is_boundary_right)  for (int j = 0; j <= ny + 1; ++j) gamma_eff[mesh.cell_idx(nx + 1, j)] = gamma_eff[mesh.cell_idx(nx, j)];
    if (mesh.is_boundary_bottom) for (int i = 0; i <= nx + 1; ++i) gamma_eff[mesh.cell_idx(i, 0)]      = gamma_eff[mesh.cell_idx(i, 1)];
    if (mesh.is_boundary_top)    for (int i = 0; i <= nx + 1; ++i) gamma_eff[mesh.cell_idx(i, ny + 1)] = gamma_eff[mesh.cell_idx(i, ny)];
}

inline double compute_bed_shear_stress(const Mesh2D& mesh, const FlowFields& fields,
                                       const DomainBC& bc_s, const TurbulenceConfig* turb_cfg,
                                       int i, int j, bool is_obs_top) {
    const int idx = mesh.cell_idx(i, j);
    const double dy = mesh.dy;
    const double u_c = 0.5 * (fields.u[mesh.u_idx(i, j)] + fields.u[mesh.u_idx(i + 1, j)]);
    double du = 0.0;
    if (is_obs_top) {
        du = std::abs(u_c);
    } else if (bc_s.bottom.type == BCType::DIRICHLET) {
        du = std::abs(u_c - bc_s.bottom.u_val);
    } else {
        return 0.0;
    }

    if (turb_cfg && turb_cfg->enabled) {
        const double rho_c = (!fields.rho.empty()) ? std::max(1.0e-12, fields.rho[idx]) : 1.0;
        if (turb_cfg->wall_stress_model == "QUADRATIC_CD") {
            return rho_c * std::max(0.0, turb_cfg->bed_Cd) * du * du;
        }
        if (turb_cfg->wall_stress_model == "LOG_LAW") {
            if (turb_cfg->roughness_ks > 0.0) {
                return rho_c * nikuradse_log_coeff(dy, turb_cfg->roughness_ks) * du * du;
            }
            if (turb_cfg->u_star > 0.0) {
                return rho_c * turb_cfg->u_star * turb_cfg->u_star;
            }
            const double cd_eff = std::max(1.0e-5, turb_cfg->bed_Cd);
            return rho_c * cd_eff * du * du;
        }
    }
    const double mu_w = std::max(1.0e-12, fields.mu[idx]);
    return mu_w * du / (0.5 * dy);
}

} // namespace

void ScalarVsmSolver::apply_scalar_bc(const Mesh2D& mesh, const DomainBC& bc, std::vector<double>& phi) {
    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;

    if (bc.left.T_type == BCType::PERIODIC && mesh.dims[0] == 1) {
        for (int j = 1; j <= ny; ++j) {
            phi[mesh.cell_idx(0, j)]      = phi[mesh.cell_idx(nx, j)];
            phi[mesh.cell_idx(nx + 1, j)] = phi[mesh.cell_idx(1, j)];
        }
    }
    if (bc.bottom.T_type == BCType::PERIODIC && mesh.dims[1] == 1) {
        for (int i = 1; i <= nx; ++i) {
            phi[mesh.cell_idx(i, 0)]      = phi[mesh.cell_idx(i, ny)];
            phi[mesh.cell_idx(i, ny + 1)] = phi[mesh.cell_idx(i, 1)];
        }
    }

    if (mesh.is_boundary_left) {
        for (int j = 1; j <= ny; ++j) {
            phi[mesh.cell_idx(0, j)] = (bc.left.T_type == BCType::DIRICHLET)
                                           ? (2.0 * bc.left.T_val - phi[mesh.cell_idx(1, j)])
                                           : phi[mesh.cell_idx(1, j)];
        }
    }
    if (mesh.is_boundary_right) {
        for (int j = 1; j <= ny; ++j) {
            phi[mesh.cell_idx(nx + 1, j)] = (bc.right.T_type == BCType::DIRICHLET)
                                                ? (2.0 * bc.right.T_val - phi[mesh.cell_idx(nx, j)])
                                                : phi[mesh.cell_idx(nx, j)];
        }
    }
    if (mesh.is_boundary_bottom) {
        for (int i = 1; i <= nx; ++i) {
            phi[mesh.cell_idx(i, 0)] = (bc.bottom.T_type == BCType::DIRICHLET)
                                           ? (2.0 * bc.bottom.T_val - phi[mesh.cell_idx(i, 1)])
                                           : phi[mesh.cell_idx(i, 1)];
        }
    }
    if (mesh.is_boundary_top) {
        for (int i = 1; i <= nx; ++i) {
            phi[mesh.cell_idx(i, ny + 1)] = (bc.top.T_type == BCType::DIRICHLET)
                                                ? (2.0 * bc.top.T_val - phi[mesh.cell_idx(i, ny)])
                                                : phi[mesh.cell_idx(i, ny)];
        }
    }

    // Raccord des 4 coins fantômes pour l'interpolation bilinéaire G2P
    if (mesh.is_boundary_left && mesh.is_boundary_bottom) {
        phi[mesh.cell_idx(0, 0)] = 0.5 * (phi[mesh.cell_idx(1, 0)] + phi[mesh.cell_idx(0, 1)]);
    }
    if (mesh.is_boundary_right && mesh.is_boundary_bottom) {
        phi[mesh.cell_idx(nx + 1, 0)] = 0.5 * (phi[mesh.cell_idx(nx, 0)] + phi[mesh.cell_idx(nx + 1, 1)]);
    }
    if (mesh.is_boundary_left && mesh.is_boundary_top) {
        phi[mesh.cell_idx(0, ny + 1)] = 0.5 * (phi[mesh.cell_idx(1, ny + 1)] + phi[mesh.cell_idx(0, ny)]);
    }
    if (mesh.is_boundary_right && mesh.is_boundary_top) {
        phi[mesh.cell_idx(nx + 1, ny + 1)] = 0.5 * (phi[mesh.cell_idx(nx, ny + 1)] + phi[mesh.cell_idx(nx + 1, ny)]);
    }
}

void ScalarVsmSolver::init_particles(const Mesh2D& mesh, const VsmConfig& vsm_cfg,
                                     const std::function<double(double, double)>& init_fn) {
    particles.clear();
    last_reseeding_ops = 0;

    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    const int P = std::max(1, vsm_cfg.ppdpc);
    const double wx = mesh.dx / static_cast<double>(P);
    const double wy = mesh.dy / static_cast<double>(P);

    particles.reserve(static_cast<size_t>(nx) * static_cast<size_t>(ny) * static_cast<size_t>(P * P));

    for (int j = 1; j <= ny; ++j) {
        double ymin = mesh.yv(j);
        for (int i = 1; i <= nx; ++i) {
            double xmin = mesh.xv(i);
            for (int py = 0; py < P; ++py) {
                double yp = ymin + (static_cast<double>(py) + 0.5) * wy;
                for (int px = 0; px < P; ++px) {
                    double xp = xmin + (static_cast<double>(px) + 0.5) * wx;
                    VsmParticle p;
                    p.x = xp;
                    p.y = yp;
                    p.phi = init_fn(xp, yp);
                    p.wx = wx;
                    p.wy = wy;
                    p.cell_i = i;
                    p.cell_j = j;
                    p.active = true;
                    particles.push_back(p);
                }
            }
        }
    }
}

void ScalarVsmSolver::init_particles_from_field(const Mesh2D& mesh, const VsmConfig& vsm_cfg,
                                                const std::vector<double>& phi) {
    init_particles(mesh, vsm_cfg, [&](double xp, double yp) {
        return VelocityInterpolator::scalar_cell_bilinear(mesh, phi, xp, yp);
    });
}

void ScalarVsmSolver::advect_rk2(const Mesh2D& mesh, const VsmConfig& vsm_cfg, const DomainBC& bc,
                                 const FlowFields& fields_stage1, const FlowFields& fields_stage2, double dt,
                                 bool keep_bottom_overlapping) {
    const bool use_bilinear = (vsm_cfg.advection_scheme == "BILINEAR_RK2" ||
                               vsm_cfg.advection_scheme == "BILINEAR" ||
                               vsm_cfg.advection_scheme == "Q1");
    const bool per_x = (bc.left.type == BCType::PERIODIC || bc.right.type == BCType::PERIODIC);
    const bool per_y = (bc.bottom.type == BCType::PERIODIC || bc.top.type == BCType::PERIODIC);

    const double x_min_loc = mesh.xu(1);
    const double x_max_loc = mesh.xu(mesh.nx_local + 1);
    const double y_min_loc = mesh.yv(1);
    const double y_max_loc = mesh.yv(mesh.ny_local + 1);
    const double eps_b = 1.0e-12;

    auto eval_vel = [&](const FlowFields& fld, double px, double py, double& ux, double& vy) {
        if (use_bilinear) {
            VelocityInterpolator::bilinear(mesh, fld, px, py, ux, vy);
        } else {
            VelocityInterpolator::cvi(mesh, fld, px, py, ux, vy);
        }
        if (!std::isfinite(ux) || !std::isfinite(vy)) {
            ux = 0.0;
            vy = 0.0;
        }
    };

    struct RemoteQuery {
        size_t p_idx;
        double x0, y0, u1, v1;
    };
    struct PassItem {
        int q_id;
        int dir_x;
        int dir_y;
        double x, y, u2, v2;
    };

    std::vector<RemoteQuery> remote_queries;
    std::vector<PassItem> mid_items;

    for (size_t idx = 0; idx < particles.size(); ++idx) {
        auto& mk = particles[idx];
        if (!mk.active) continue;

        const double x0 = mk.x;
        const double y0 = mk.y;
        double u1 = 0.0, v1 = 0.0;
        eval_vel(fields_stage1, x0, y0, u1, v1);

        double x_star = x0 + dt * u1;
        double y_star = y0 + dt * v1;

        if (per_x && mesh.dims[0] == 1) {
            x_star = x_star - mesh.lx * std::floor(x_star / mesh.lx);
            if (x_star >= mesh.lx) x_star = 0.0;
        } else if (!per_x) {
            if (mesh.is_boundary_left  && x_star < 0.0)      x_star = eps_b * mesh.dx;
            if (mesh.is_boundary_right && x_star >= mesh.lx) x_star = mesh.lx - eps_b * mesh.dx;
        }

        if (per_y && mesh.dims[1] == 1) {
            y_star = y_star - mesh.ly * std::floor(y_star / mesh.ly);
            if (y_star >= mesh.ly) y_star = 0.0;
        } else if (!per_y) {
            if (mesh.is_boundary_bottom && y_star < 0.0)      y_star = eps_b * mesh.dy;
            if (mesh.is_boundary_top    && y_star >= mesh.ly) y_star = mesh.ly - eps_b * mesh.dy;
        }

        const bool out_x = (mesh.dims[0] > 1) && ((x_star < x_min_loc && mesh.rank_left != MPI_PROC_NULL) ||
                                                  (x_star >= x_max_loc && mesh.rank_right != MPI_PROC_NULL));
        const bool out_y = (mesh.dims[1] > 1) && ((y_star < y_min_loc && mesh.rank_bottom != MPI_PROC_NULL) ||
                                                  (y_star >= y_max_loc && mesh.rank_top != MPI_PROC_NULL));

        if (mesh.num_procs == 1 || (!out_x && !out_y)) {
            double u2 = 0.0, v2 = 0.0;
            eval_vel(fields_stage2, x_star, y_star, u2, v2);
            mk.x = x0 + 0.5 * dt * (u1 + u2);
            mk.y = y0 + 0.5 * dt * (v1 + v2);
        } else {
            const int q_id = static_cast<int>(remote_queries.size());
            remote_queries.push_back({idx, x0, y0, u1, v1});
            mid_items.push_back({q_id, 0, 0, x_star, y_star, 0.0, 0.0});
        }
    }

    if (mesh.num_procs > 1) {
        // --- PASSE X ALLER ---
        std::vector<PassItem> stay_x;
        if (mesh.dims[0] > 1) {
            std::vector<double> send_L, send_R;
            for (const auto& it : mid_items) {
                if (it.x < x_min_loc && mesh.rank_left != MPI_PROC_NULL) {
                    double xs = it.x + ((per_x && mesh.coords[0] == 0) ? mesh.lx : 0.0);
                    send_L.insert(send_L.end(), {static_cast<double>(it.q_id), xs, it.y});
                } else if (it.x >= x_max_loc && mesh.rank_right != MPI_PROC_NULL) {
                    double xs = it.x - ((per_x && mesh.coords[0] == mesh.dims[0] - 1) ? mesh.lx : 0.0);
                    send_R.insert(send_R.end(), {static_cast<double>(it.q_id), xs, it.y});
                } else {
                    stay_x.push_back(it);
                }
            }
            int n_sL = static_cast<int>(send_L.size() / 3), n_sR = static_cast<int>(send_R.size() / 3);
            int n_rL = 0, n_rR = 0;
            MPI_Sendrecv(&n_sL, 1, MPI_INT, mesh.rank_left,  701, &n_rR, 1, MPI_INT, mesh.rank_right, 701, mesh.comm, MPI_STATUS_IGNORE);
            MPI_Sendrecv(&n_sR, 1, MPI_INT, mesh.rank_right, 702, &n_rL, 1, MPI_INT, mesh.rank_left,  702, mesh.comm, MPI_STATUS_IGNORE);
            std::vector<double> recv_L(static_cast<size_t>(std::max(1, 3 * n_rL)), 0.0);
            std::vector<double> recv_R(static_cast<size_t>(std::max(1, 3 * n_rR)), 0.0);
            if (send_L.empty()) send_L.push_back(0.0);
            if (send_R.empty()) send_R.push_back(0.0);
            MPI_Sendrecv(send_L.data(), 3 * n_sL, MPI_DOUBLE, mesh.rank_left,  703, recv_R.data(), 3 * n_rR, MPI_DOUBLE, mesh.rank_right, 703, mesh.comm, MPI_STATUS_IGNORE);
            MPI_Sendrecv(send_R.data(), 3 * n_sR, MPI_DOUBLE, mesh.rank_right, 704, recv_L.data(), 3 * n_rL, MPI_DOUBLE, mesh.rank_left,  704, mesh.comm, MPI_STATUS_IGNORE);
            for (int k = 0; k < n_rR; ++k) {
                stay_x.push_back({static_cast<int>(std::llround(recv_R[3 * k])), -1, 0, recv_R[3 * k + 1], recv_R[3 * k + 2], 0.0, 0.0});
            }
            for (int k = 0; k < n_rL; ++k) {
                stay_x.push_back({static_cast<int>(std::llround(recv_L[3 * k])), +1, 0, recv_L[3 * k + 1], recv_L[3 * k + 2], 0.0, 0.0});
            }
        } else {
            stay_x = std::move(mid_items);
        }

        // --- PASSE Y ALLER ---
        std::vector<PassItem> eval_items;
        if (mesh.dims[1] > 1) {
            std::vector<double> send_B, send_T;
            for (const auto& it : stay_x) {
                if (it.y < y_min_loc && mesh.rank_bottom != MPI_PROC_NULL) {
                    double ys = it.y + ((per_y && mesh.coords[1] == 0) ? mesh.ly : 0.0);
                    send_B.insert(send_B.end(), {static_cast<double>(it.q_id), static_cast<double>(it.dir_x), it.x, ys});
                } else if (it.y >= y_max_loc && mesh.rank_top != MPI_PROC_NULL) {
                    double ys = it.y - ((per_y && mesh.coords[1] == mesh.dims[1] - 1) ? mesh.ly : 0.0);
                    send_T.insert(send_T.end(), {static_cast<double>(it.q_id), static_cast<double>(it.dir_x), it.x, ys});
                } else {
                    eval_items.push_back(it);
                }
            }
            int n_sB = static_cast<int>(send_B.size() / 4), n_sT = static_cast<int>(send_T.size() / 4);
            int n_rB = 0, n_rT = 0;
            MPI_Sendrecv(&n_sB, 1, MPI_INT, mesh.rank_bottom, 705, &n_rT, 1, MPI_INT, mesh.rank_top,    705, mesh.comm, MPI_STATUS_IGNORE);
            MPI_Sendrecv(&n_sT, 1, MPI_INT, mesh.rank_top,    706, &n_rB, 1, MPI_INT, mesh.rank_bottom, 706, mesh.comm, MPI_STATUS_IGNORE);
            std::vector<double> recv_B(static_cast<size_t>(std::max(1, 4 * n_rB)), 0.0);
            std::vector<double> recv_T(static_cast<size_t>(std::max(1, 4 * n_rT)), 0.0);
            if (send_B.empty()) send_B.push_back(0.0);
            if (send_T.empty()) send_T.push_back(0.0);
            MPI_Sendrecv(send_B.data(), 4 * n_sB, MPI_DOUBLE, mesh.rank_bottom, 707, recv_T.data(), 4 * n_rT, MPI_DOUBLE, mesh.rank_top,    707, mesh.comm, MPI_STATUS_IGNORE);
            MPI_Sendrecv(send_T.data(), 4 * n_sT, MPI_DOUBLE, mesh.rank_top,    708, recv_B.data(), 4 * n_rB, MPI_DOUBLE, mesh.rank_bottom, 708, mesh.comm, MPI_STATUS_IGNORE);
            for (int k = 0; k < n_rT; ++k) {
                eval_items.push_back({static_cast<int>(std::llround(recv_T[4 * k])),
                                      static_cast<int>(std::llround(recv_T[4 * k + 1])), -1,
                                      recv_T[4 * k + 2], recv_T[4 * k + 3], 0.0, 0.0});
            }
            for (int k = 0; k < n_rB; ++k) {
                eval_items.push_back({static_cast<int>(std::llround(recv_B[4 * k])),
                                      static_cast<int>(std::llround(recv_B[4 * k + 1])), +1,
                                      recv_B[4 * k + 2], recv_B[4 * k + 3], 0.0, 0.0});
            }
        } else {
            eval_items = std::move(stay_x);
        }

        // --- ÉVALUATION (u2, v2) SUR LE RANG PROPRIÉTAIRE ---
        for (auto& it : eval_items) {
            eval_vel(fields_stage2, it.x, it.y, it.u2, it.v2);
        }

        // --- PASSE Y RETOUR ---
        std::vector<PassItem> mid_replies;
        if (mesh.dims[1] > 1) {
            std::vector<double> rsend_B, rsend_T;
            for (const auto& it : eval_items) {
                if (it.dir_y == +1) {
                    rsend_B.insert(rsend_B.end(), {static_cast<double>(it.q_id), static_cast<double>(it.dir_x), it.u2, it.v2});
                } else if (it.dir_y == -1) {
                    rsend_T.insert(rsend_T.end(), {static_cast<double>(it.q_id), static_cast<double>(it.dir_x), it.u2, it.v2});
                } else {
                    mid_replies.push_back(it);
                }
            }
            int n_sB = static_cast<int>(rsend_B.size() / 4), n_sT = static_cast<int>(rsend_T.size() / 4);
            int n_rB = 0, n_rT = 0;
            MPI_Sendrecv(&n_sB, 1, MPI_INT, mesh.rank_bottom, 709, &n_rT, 1, MPI_INT, mesh.rank_top,    709, mesh.comm, MPI_STATUS_IGNORE);
            MPI_Sendrecv(&n_sT, 1, MPI_INT, mesh.rank_top,    710, &n_rB, 1, MPI_INT, mesh.rank_bottom, 710, mesh.comm, MPI_STATUS_IGNORE);
            std::vector<double> rrecv_B(static_cast<size_t>(std::max(1, 4 * n_rB)), 0.0);
            std::vector<double> rrecv_T(static_cast<size_t>(std::max(1, 4 * n_rT)), 0.0);
            if (rsend_B.empty()) rsend_B.push_back(0.0);
            if (rsend_T.empty()) rsend_T.push_back(0.0);
            MPI_Sendrecv(rsend_B.data(), 4 * n_sB, MPI_DOUBLE, mesh.rank_bottom, 711, rrecv_T.data(), 4 * n_rT, MPI_DOUBLE, mesh.rank_top,    711, mesh.comm, MPI_STATUS_IGNORE);
            MPI_Sendrecv(rsend_T.data(), 4 * n_sT, MPI_DOUBLE, mesh.rank_top,    712, rrecv_B.data(), 4 * n_rB, MPI_DOUBLE, mesh.rank_bottom, 712, mesh.comm, MPI_STATUS_IGNORE);
            for (int k = 0; k < n_rT; ++k) {
                mid_replies.push_back({static_cast<int>(std::llround(rrecv_T[4 * k])),
                                       static_cast<int>(std::llround(rrecv_T[4 * k + 1])), 0,
                                       0.0, 0.0, rrecv_T[4 * k + 2], rrecv_T[4 * k + 3]});
            }
            for (int k = 0; k < n_rB; ++k) {
                mid_replies.push_back({static_cast<int>(std::llround(rrecv_B[4 * k])),
                                       static_cast<int>(std::llround(rrecv_B[4 * k + 1])), 0,
                                       0.0, 0.0, rrecv_B[4 * k + 2], rrecv_B[4 * k + 3]});
            }
        } else {
            mid_replies = std::move(eval_items);
        }

        // --- PASSE X RETOUR ---
        std::vector<PassItem> final_replies;
        if (mesh.dims[0] > 1) {
            std::vector<double> rsend_L, rsend_R;
            for (const auto& it : mid_replies) {
                if (it.dir_x == +1) {
                    rsend_L.insert(rsend_L.end(), {static_cast<double>(it.q_id), it.u2, it.v2});
                } else if (it.dir_x == -1) {
                    rsend_R.insert(rsend_R.end(), {static_cast<double>(it.q_id), it.u2, it.v2});
                } else {
                    final_replies.push_back(it);
                }
            }
            int n_sL = static_cast<int>(rsend_L.size() / 3), n_sR = static_cast<int>(rsend_R.size() / 3);
            int n_rL = 0, n_rR = 0;
            MPI_Sendrecv(&n_sL, 1, MPI_INT, mesh.rank_left,  713, &n_rR, 1, MPI_INT, mesh.rank_right, 713, mesh.comm, MPI_STATUS_IGNORE);
            MPI_Sendrecv(&n_sR, 1, MPI_INT, mesh.rank_right, 714, &n_rL, 1, MPI_INT, mesh.rank_left,  714, mesh.comm, MPI_STATUS_IGNORE);
            std::vector<double> rrecv_L(static_cast<size_t>(std::max(1, 3 * n_rL)), 0.0);
            std::vector<double> rrecv_R(static_cast<size_t>(std::max(1, 3 * n_rR)), 0.0);
            if (rsend_L.empty()) rsend_L.push_back(0.0);
            if (rsend_R.empty()) rsend_R.push_back(0.0);
            MPI_Sendrecv(rsend_L.data(), 3 * n_sL, MPI_DOUBLE, mesh.rank_left,  715, rrecv_R.data(), 3 * n_rR, MPI_DOUBLE, mesh.rank_right, 715, mesh.comm, MPI_STATUS_IGNORE);
            MPI_Sendrecv(rsend_R.data(), 3 * n_sR, MPI_DOUBLE, mesh.rank_right, 716, rrecv_L.data(), 3 * n_rL, MPI_DOUBLE, mesh.rank_left,  716, mesh.comm, MPI_STATUS_IGNORE);
            for (int k = 0; k < n_rR; ++k) {
                final_replies.push_back({static_cast<int>(std::llround(rrecv_R[3 * k])), 0, 0, 0.0, 0.0, rrecv_R[3 * k + 1], rrecv_R[3 * k + 2]});
            }
            for (int k = 0; k < n_rL; ++k) {
                final_replies.push_back({static_cast<int>(std::llround(rrecv_L[3 * k])), 0, 0, 0.0, 0.0, rrecv_L[3 * k + 1], rrecv_L[3 * k + 2]});
            }
        } else {
            final_replies = std::move(mid_replies);
        }

        for (const auto& rep : final_replies) {
            if (rep.q_id >= 0 && rep.q_id < static_cast<int>(remote_queries.size())) {
                const auto& rq = remote_queries[static_cast<size_t>(rep.q_id)];
                auto& mk = particles[rq.p_idx];
                mk.x = rq.x0 + 0.5 * dt * (rq.u1 + rep.u2);
                mk.y = rq.y0 + 0.5 * dt * (rq.v1 + rep.v2);
            }
        }
    }

    // Désactivation des particules ayant franchi une paroi solide imperméable (Trouette 2020 §2.3.3)
    for (auto& mk : particles) {
        if (!mk.active) continue;
        if (!std::isfinite(mk.x) || !std::isfinite(mk.y)) {
            mk.active = false;
            continue;
        }
        if (!per_x && (mk.x < 0.0 || mk.x >= mesh.lx)) {
            mk.active = false;
            continue;
        }
        if (!per_y) {
            if ((!(keep_bottom_overlapping && mesh.is_boundary_bottom) && mk.y < 0.0) || mk.y >= mesh.ly) {
                mk.active = false;
                continue;
            }
        }
    }
}

void ScalarVsmSolver::migrate_mpi(const Mesh2D& mesh, const DomainBC& bc) {
    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    const double dx = mesh.dx;
    const double dy = mesh.dy;

    const double x_min_loc = mesh.xu(1);
    const double x_max_loc = mesh.xu(nx + 1);
    const double y_min_loc = mesh.yv(1);
    const double y_max_loc = mesh.yv(ny + 1);

    const bool per_x = (bc.left.type == BCType::PERIODIC || bc.right.type == BCType::PERIODIC);
    const bool per_y = (bc.bottom.type == BCType::PERIODIC || bc.top.type == BCType::PERIODIC);

    // Repliement périodique si 1 processeur selon une direction
    for (auto& mk : particles) {
        if (!mk.active) continue;
        if (per_x && mesh.dims[0] == 1) {
            mk.x -= mesh.lx * std::floor(mk.x / mesh.lx);
            if (mk.x >= mesh.lx) mk.x = 0.0;
        }
        if (per_y && mesh.dims[1] == 1) {
            mk.y -= mesh.ly * std::floor(mk.y / mesh.ly);
            if (mk.y >= mesh.ly) mk.y = 0.0;
        }
    }

    // Passe 1 : migration X (5 doubles : x, y, phi, wx, wy)
    if (mesh.dims[0] > 1) {
        std::vector<double> send_L, send_R;
        std::vector<VsmParticle> stay_x;
        stay_x.reserve(particles.size());

        for (const auto& mk : particles) {
            if (!mk.active) continue;
            if (mk.x < x_min_loc && mesh.rank_left != MPI_PROC_NULL) {
                double xs = mk.x + ((per_x && mesh.coords[0] == 0) ? mesh.lx : 0.0);
                send_L.insert(send_L.end(), {xs, mk.y, mk.phi, mk.wx, mk.wy});
            } else if (mk.x >= x_max_loc && mesh.rank_right != MPI_PROC_NULL) {
                double xs = mk.x - ((per_x && mesh.coords[0] == mesh.dims[0] - 1) ? mesh.lx : 0.0);
                send_R.insert(send_R.end(), {xs, mk.y, mk.phi, mk.wx, mk.wy});
            } else {
                stay_x.push_back(mk);
            }
        }

        int n_sL = static_cast<int>(send_L.size() / 5), n_sR = static_cast<int>(send_R.size() / 5);
        int n_rL = 0, n_rR = 0;
        MPI_Sendrecv(&n_sL, 1, MPI_INT, mesh.rank_left,  721, &n_rR, 1, MPI_INT, mesh.rank_right, 721, mesh.comm, MPI_STATUS_IGNORE);
        MPI_Sendrecv(&n_sR, 1, MPI_INT, mesh.rank_right, 722, &n_rL, 1, MPI_INT, mesh.rank_left,  722, mesh.comm, MPI_STATUS_IGNORE);

        std::vector<double> recv_L(static_cast<size_t>(std::max(1, 5 * n_rL)), 0.0);
        std::vector<double> recv_R(static_cast<size_t>(std::max(1, 5 * n_rR)), 0.0);
        if (send_L.empty()) send_L.push_back(0.0);
        if (send_R.empty()) send_R.push_back(0.0);

        MPI_Sendrecv(send_L.data(), 5 * n_sL, MPI_DOUBLE, mesh.rank_left,  723, recv_R.data(), 5 * n_rR, MPI_DOUBLE, mesh.rank_right, 723, mesh.comm, MPI_STATUS_IGNORE);
        MPI_Sendrecv(send_R.data(), 5 * n_sR, MPI_DOUBLE, mesh.rank_right, 724, recv_L.data(), 5 * n_rL, MPI_DOUBLE, mesh.rank_left,  724, mesh.comm, MPI_STATUS_IGNORE);

        for (int k = 0; k < n_rL; ++k) {
            VsmParticle mk;
            mk.x = recv_L[5 * k]; mk.y = recv_L[5 * k + 1]; mk.phi = recv_L[5 * k + 2];
            mk.wx = recv_L[5 * k + 3]; mk.wy = recv_L[5 * k + 4]; mk.active = true;
            stay_x.push_back(mk);
        }
        for (int k = 0; k < n_rR; ++k) {
            VsmParticle mk;
            mk.x = recv_R[5 * k]; mk.y = recv_R[5 * k + 1]; mk.phi = recv_R[5 * k + 2];
            mk.wx = recv_R[5 * k + 3]; mk.wy = recv_R[5 * k + 4]; mk.active = true;
            stay_x.push_back(mk);
        }
        particles = std::move(stay_x);
    }

    // Passe 2 : migration Y
    if (mesh.dims[1] > 1) {
        std::vector<double> send_B, send_T;
        std::vector<VsmParticle> stay_y;
        stay_y.reserve(particles.size());

        for (const auto& mk : particles) {
            if (!mk.active) continue;
            if (mk.y < y_min_loc && mesh.rank_bottom != MPI_PROC_NULL) {
                double ys = mk.y + ((per_y && mesh.coords[1] == 0) ? mesh.ly : 0.0);
                send_B.insert(send_B.end(), {mk.x, ys, mk.phi, mk.wx, mk.wy});
            } else if (mk.y >= y_max_loc && mesh.rank_top != MPI_PROC_NULL) {
                double ys = mk.y - ((per_y && mesh.coords[1] == mesh.dims[1] - 1) ? mesh.ly : 0.0);
                send_T.insert(send_T.end(), {mk.x, ys, mk.phi, mk.wx, mk.wy});
            } else {
                stay_y.push_back(mk);
            }
        }

        int n_sB = static_cast<int>(send_B.size() / 5), n_sT = static_cast<int>(send_T.size() / 5);
        int n_rB = 0, n_rT = 0;
        MPI_Sendrecv(&n_sB, 1, MPI_INT, mesh.rank_bottom, 725, &n_rT, 1, MPI_INT, mesh.rank_top,    725, mesh.comm, MPI_STATUS_IGNORE);
        MPI_Sendrecv(&n_sT, 1, MPI_INT, mesh.rank_top,    726, &n_rB, 1, MPI_INT, mesh.rank_bottom, 726, mesh.comm, MPI_STATUS_IGNORE);

        std::vector<double> recv_B(static_cast<size_t>(std::max(1, 5 * n_rB)), 0.0);
        std::vector<double> recv_T(static_cast<size_t>(std::max(1, 5 * n_rT)), 0.0);
        if (send_B.empty()) send_B.push_back(0.0);
        if (send_T.empty()) send_T.push_back(0.0);

        MPI_Sendrecv(send_B.data(), 5 * n_sB, MPI_DOUBLE, mesh.rank_bottom, 727, recv_T.data(), 5 * n_rT, MPI_DOUBLE, mesh.rank_top,    727, mesh.comm, MPI_STATUS_IGNORE);
        MPI_Sendrecv(send_T.data(), 5 * n_sT, MPI_DOUBLE, mesh.rank_top,    728, recv_B.data(), 5 * n_rB, MPI_DOUBLE, mesh.rank_bottom, 728, mesh.comm, MPI_STATUS_IGNORE);

        for (int k = 0; k < n_rB; ++k) {
            VsmParticle mk;
            mk.x = recv_B[5 * k]; mk.y = recv_B[5 * k + 1]; mk.phi = recv_B[5 * k + 2];
            mk.wx = recv_B[5 * k + 3]; mk.wy = recv_B[5 * k + 4]; mk.active = true;
            stay_y.push_back(mk);
        }
        for (int k = 0; k < n_rT; ++k) {
            VsmParticle mk;
            mk.x = recv_T[5 * k]; mk.y = recv_T[5 * k + 1]; mk.phi = recv_T[5 * k + 2];
            mk.wx = recv_T[5 * k + 3]; mk.wy = recv_T[5 * k + 4]; mk.active = true;
            stay_y.push_back(mk);
        }
        particles = std::move(stay_y);
    }

    // Compactage et mise à jour des indices de cellule hôte
    particles.erase(std::remove_if(particles.begin(), particles.end(),
                                   [](const VsmParticle& p) { return !p.active; }),
                    particles.end());

    for (auto& mk : particles) {
        int i = static_cast<int>(std::floor((mk.x - x_min_loc) / dx)) + 1;
        int j = static_cast<int>(std::floor((mk.y - y_min_loc) / dy)) + 1;
        mk.cell_i = std::clamp(i, 1, nx);
        mk.cell_j = std::clamp(j, 1, ny);
    }
}

void ScalarVsmSolver::project_to_grid(const Mesh2D& mesh, const DomainBC& bc,
                                      const std::vector<double>& phi_fallback,
                                      std::vector<double>& phi_star) const {
    const int total = mesh.nx_ghost * mesh.ny_ghost;
    const double dvol = mesh.dx * mesh.dy;

    last_active_mask.assign(static_cast<size_t>(total), 1);
    std::vector<int> cons_mask(static_cast<size_t>(total), 1);
    last_vol_p2g.assign(static_cast<size_t>(total), dvol);

    accumulate_p2g_overlaps(mesh, particles, last_active_mask.data(), false, true, last_num_acc, last_den_acc);
    finalize_conservative_p2g(mesh, last_num_acc, last_den_acc, phi_fallback,
                              last_active_mask, cons_mask, last_vol_p2g, false, -1.0, phi_star);

    MpiComm::sync_cell_scalar(mesh, phi_star);
    apply_scalar_bc(mesh, bc, phi_star);
}

void ScalarVsmSolver::solve_diffusion(const Mesh2D& mesh, const DomainBC& bc,
                                      double gamma, double dt, double theta,
                                      std::vector<double>& phi) {
    MpiComm::sync_cell_scalar(mesh, phi);
    apply_scalar_bc(mesh, bc, phi);

    if (gamma <= 0.0 || dt <= 0.0) return;

    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    const int n_cells = nx * ny;
    const double dx = mesh.dx;
    const double dy = mesh.dy;
    const double dvol = dx * dy;

    const double d_x = gamma * dy / dx;
    const double d_y = gamma * dx / dy;
    const double imp = std::clamp(theta, 0.0, 1.0);
    const double exp_w = 1.0 - imp;

    auto cell_dof = [&](int i, int j) {
        return (j - 1) * nx + (i - 1);
    };

    std::vector<int> rows, cols;
    std::vector<double> vals;
    rows.reserve(static_cast<size_t>(5 * n_cells));
    cols.reserve(static_cast<size_t>(5 * n_cells));
    vals.reserve(static_cast<size_t>(5 * n_cells));

    std::vector<double> rhs(n_cells, 0.0);
    std::vector<double> sol(n_cells, 0.0);
    std::vector<double> bnd_W(n_cells, 0.0), bnd_E(n_cells, 0.0), bnd_S(n_cells, 0.0), bnd_N(n_cells, 0.0);

    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            const int c_dof = cell_dof(i, j);
            const int c_idx = mesh.cell_idx(i, j);
            const double phi_c = phi[c_idx];
            sol[c_dof] = phi_c;

            double a_c = dvol / dt;
            double b_rhs = (dvol / dt) * phi_c;

            // Est
            if (i < nx) {
                a_c += imp * d_x;
                rows.push_back(c_dof); cols.push_back(cell_dof(i + 1, j)); vals.push_back(-imp * d_x);
                b_rhs += exp_w * d_x * (phi[mesh.cell_idx(i + 1, j)] - phi_c);
            } else if (mesh.is_boundary_right) {
                if (bc.right.T_type == BCType::DIRICHLET) {
                    a_c += imp * 2.0 * d_x;
                    b_rhs += 2.0 * d_x * bc.right.T_val - exp_w * 2.0 * d_x * phi_c;
                }
            } else {
                a_c += imp * d_x;
                bnd_E[c_dof] = -imp * d_x;
                b_rhs += exp_w * d_x * (phi[mesh.cell_idx(i + 1, j)] - phi_c);
            }

            // Ouest
            if (i > 1) {
                a_c += imp * d_x;
                rows.push_back(c_dof); cols.push_back(cell_dof(i - 1, j)); vals.push_back(-imp * d_x);
                b_rhs += exp_w * d_x * (phi[mesh.cell_idx(i - 1, j)] - phi_c);
            } else if (mesh.is_boundary_left) {
                if (bc.left.T_type == BCType::DIRICHLET) {
                    a_c += imp * 2.0 * d_x;
                    b_rhs += 2.0 * d_x * bc.left.T_val - exp_w * 2.0 * d_x * phi_c;
                }
            } else {
                a_c += imp * d_x;
                bnd_W[c_dof] = -imp * d_x;
                b_rhs += exp_w * d_x * (phi[mesh.cell_idx(i - 1, j)] - phi_c);
            }

            // Nord
            if (j < ny) {
                a_c += imp * d_y;
                rows.push_back(c_dof); cols.push_back(cell_dof(i, j + 1)); vals.push_back(-imp * d_y);
                b_rhs += exp_w * d_y * (phi[mesh.cell_idx(i, j + 1)] - phi_c);
            } else if (mesh.is_boundary_top) {
                if (bc.top.T_type == BCType::DIRICHLET) {
                    a_c += imp * 2.0 * d_y;
                    b_rhs += 2.0 * d_y * bc.top.T_val - exp_w * 2.0 * d_y * phi_c;
                }
            } else {
                a_c += imp * d_y;
                bnd_N[c_dof] = -imp * d_y;
                b_rhs += exp_w * d_y * (phi[mesh.cell_idx(i, j + 1)] - phi_c);
            }

            // Sud
            if (j > 1) {
                a_c += imp * d_y;
                rows.push_back(c_dof); cols.push_back(cell_dof(i, j - 1)); vals.push_back(-imp * d_y);
                b_rhs += exp_w * d_y * (phi[mesh.cell_idx(i, j - 1)] - phi_c);
            } else if (mesh.is_boundary_bottom) {
                if (bc.bottom.T_type == BCType::DIRICHLET) {
                    a_c += imp * 2.0 * d_y;
                    b_rhs += 2.0 * d_y * bc.bottom.T_val - exp_w * 2.0 * d_y * phi_c;
                }
            } else {
                a_c += imp * d_y;
                bnd_S[c_dof] = -imp * d_y;
                b_rhs += exp_w * d_y * (phi[mesh.cell_idx(i, j - 1)] - phi_c);
            }

            rows.push_back(c_dof); cols.push_back(c_dof); vals.push_back(a_c);
            rhs[c_dof] = b_rhs;
        }
    }

    CSRMatrix A;
    A.set_from_triplets(n_cells, n_cells, rows, cols, vals);

    const bool need_sync = (mesh.num_procs > 1) ||
                           !mesh.is_boundary_left || !mesh.is_boundary_right ||
                           !mesh.is_boundary_bottom || !mesh.is_boundary_top;
    std::vector<double> x_halo(need_sync ? phi.size() : 0, 0.0);

    auto matvec = [&](const std::vector<double>& x_vec, std::vector<double>& y_vec) {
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

    // BiCGSTAB avec préconditionnement Jacobi
    std::vector<double> r = rhs, Ax(n_cells, 0.0);
    matvec(sol, Ax);
    for (int i = 0; i < n_cells; ++i) r[i] -= Ax[i];

    std::vector<double> r0_hat = r, p = r;
    std::vector<double> v(n_cells, 0.0), s(n_cells, 0.0), t(n_cells, 0.0);
    std::vector<double> y_prec(n_cells, 0.0), z_prec(n_cells, 0.0);

    double rho_old = 1.0, alpha = 1.0, omega = 1.0;
    const double res_init = MpiComm::global_norm2(mesh, r, n_cells);
    if (res_init > 1.0e-15) {
        const int max_it = 500;
        for (int iter = 0; iter < max_it; ++iter) {
            double rho_new = MpiComm::global_dot_product(mesh, r0_hat, r, n_cells);
            if (std::abs(rho_new) <= 1.0e-300) break;

            if (iter > 0) {
                if (std::abs(rho_old) <= 1.0e-300 || std::abs(omega) <= 1.0e-300) {
                    r0_hat = r;
                    p = r;
                    rho_new = MpiComm::global_dot_product(mesh, r0_hat, r, n_cells);
                    if (std::abs(rho_new) <= 1.0e-300) break;
                } else {
                    double beta_param = (rho_new / rho_old) * (alpha / omega);
                    for (int i = 0; i < n_cells; ++i) p[i] = r[i] + beta_param * (p[i] - omega * v[i]);
                }
            } else {
                p = r;
            }

            for (int i = 0; i < n_cells; ++i) y_prec[i] = p[i] / A.diag[i];
            matvec(y_prec, v);

            double r0v = MpiComm::global_dot_product(mesh, r0_hat, v, n_cells);
            if (std::abs(r0v) <= 1.0e-300) break;
            alpha = rho_new / r0v;

            for (int i = 0; i < n_cells; ++i) s[i] = r[i] - alpha * v[i];
            double s_norm = MpiComm::global_norm2(mesh, s, n_cells);
            if (s_norm / res_init < 1.0e-13) {
                for (int i = 0; i < n_cells; ++i) sol[i] += alpha * y_prec[i];
                break;
            }

            for (int i = 0; i < n_cells; ++i) z_prec[i] = s[i] / A.diag[i];
            matvec(z_prec, t);

            double tt = MpiComm::global_dot_product(mesh, t, t, n_cells);
            double ts = MpiComm::global_dot_product(mesh, t, s, n_cells);
            omega = (tt > 1.0e-300) ? (ts / tt) : 0.0;

            for (int i = 0; i < n_cells; ++i) {
                sol[i] += alpha * y_prec[i] + omega * z_prec[i];
                r[i] = s[i] - omega * t[i];
            }
            rho_old = rho_new;
            double r_norm = MpiComm::global_norm2(mesh, r, n_cells);
            if (r_norm / res_init < 1.0e-13) break;
        }
    }

    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            phi[mesh.cell_idx(i, j)] = sol[cell_dof(i, j)];
        }
    }
    MpiComm::sync_cell_scalar(mesh, phi);
    apply_scalar_bc(mesh, bc, phi);
}

void ScalarVsmSolver::solve_eulerian_ade(const Mesh2D& mesh, const DomainBC& bc,
                                         const FlowFields& fields, double gamma, double dt,
                                         const std::string& scheme, std::vector<double>& phi) {
    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    const double dx = mesh.dx;
    const double dy = mesh.dy;

    MpiComm::sync_cell_scalar(mesh, phi);
    apply_scalar_bc(mesh, bc, phi);

    if (scheme == "EULERIAN_TVD") {
        // Advection explicite TVD Superbee avec RK2 Heun et sous-itération CFL <= 0.4
        double loc_cfl = 0.0;
        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx + 1; ++i) {
                loc_cfl = std::max(loc_cfl, std::abs(fields.u[mesh.u_idx(i, j)]) * dt / dx);
            }
        }
        for (int j = 1; j <= ny + 1; ++j) {
            for (int i = 1; i <= nx; ++i) {
                loc_cfl = std::max(loc_cfl, std::abs(fields.v[mesh.v_idx(i, j)]) * dt / dy);
            }
        }
        double glob_cfl = MpiComm::global_max(mesh, loc_cfl);
        int n_sub = std::max(1, static_cast<int>(std::ceil(glob_cfl / 0.4)));
        double dt_sub = dt / static_cast<double>(n_sub);

        auto compute_rhs_adv = [&](std::vector<double>& state, std::vector<double>& div_flux) {
            MpiComm::sync_cell_scalar(mesh, state);
            apply_scalar_bc(mesh, bc, state);
            div_flux.assign(state.size(), 0.0);

            auto get_cell = [&](int ii, int jj) {
                int ci = std::clamp(ii, 0, nx + 1);
                int cj = std::clamp(jj, 0, ny + 1);
                return state[mesh.cell_idx(ci, cj)];
            };

            std::vector<double> phi_L_pos, phi_L_neg, phi_R_pos, phi_R_neg;
            std::vector<double> phi_B_pos, phi_B_neg, phi_T_pos, phi_T_neg;
            exchange_tvd_mpi_face_values(mesh, state, fields, nullptr,
                                         phi_L_pos, phi_L_neg, phi_R_pos, phi_R_neg,
                                         phi_B_pos, phi_B_neg, phi_T_pos, phi_T_neg);

            // Flux selon X sur faces i=1..nx+1
            for (int j = 1; j <= ny; ++j) {
                for (int i = 1; i <= nx + 1; ++i) {
                    double u_f = fields.u[mesh.u_idx(i, j)];
                    double phi_f = 0.0;
                    if (i == 1 && mesh.is_boundary_left) {
                        phi_f = (bc.left.T_type == BCType::DIRICHLET) ? bc.left.T_val : state[mesh.cell_idx(1, j)];
                    } else if (i == nx + 1 && mesh.is_boundary_right) {
                        phi_f = (bc.right.T_type == BCType::DIRICHLET) ? bc.right.T_val : state[mesh.cell_idx(nx, j)];
                    } else if (mesh.dims[0] > 1 && i == 1 && !mesh.is_boundary_left) {
                        phi_f = (u_f >= 0.0) ? phi_L_pos[j] : phi_L_neg[j];
                    } else if (mesh.dims[0] > 1 && i == nx + 1 && !mesh.is_boundary_right) {
                        phi_f = (u_f >= 0.0) ? phi_R_pos[j] : phi_R_neg[j];
                    } else {
                        double p_u = state[mesh.cell_idx(i - 1, j)];
                        double p_d = state[mesh.cell_idx(i, j)];
                        double p_uu = (u_f >= 0.0) ? get_cell(i - 2, j) : get_cell(i + 1, j);
                        phi_f = tvd_face_value(p_uu, p_u, p_d, u_f);
                    }
                    double flux = u_f * phi_f / dx;
                    if (i <= nx) div_flux[mesh.cell_idx(i, j)] -= flux;
                    if (i >= 2)  div_flux[mesh.cell_idx(i - 1, j)] += flux;
                }
            }

            // Flux selon Y sur faces j=1..ny+1
            for (int j = 1; j <= ny + 1; ++j) {
                for (int i = 1; i <= nx; ++i) {
                    double v_f = fields.v[mesh.v_idx(i, j)];
                    double phi_f = 0.0;
                    if (j == 1 && mesh.is_boundary_bottom) {
                        phi_f = (bc.bottom.T_type == BCType::DIRICHLET) ? bc.bottom.T_val : state[mesh.cell_idx(i, 1)];
                    } else if (j == ny + 1 && mesh.is_boundary_top) {
                        phi_f = (bc.top.T_type == BCType::DIRICHLET) ? bc.top.T_val : state[mesh.cell_idx(i, ny)];
                    } else if (mesh.dims[1] > 1 && j == 1 && !mesh.is_boundary_bottom) {
                        phi_f = (v_f >= 0.0) ? phi_B_pos[i] : phi_B_neg[i];
                    } else if (mesh.dims[1] > 1 && j == ny + 1 && !mesh.is_boundary_top) {
                        phi_f = (v_f >= 0.0) ? phi_T_pos[i] : phi_T_neg[i];
                    } else {
                        double p_u = state[mesh.cell_idx(i, j - 1)];
                        double p_d = state[mesh.cell_idx(i, j)];
                        double p_uu = (v_f >= 0.0) ? get_cell(i, j - 2) : get_cell(i, j + 1);
                        phi_f = tvd_face_value(p_uu, p_u, p_d, v_f);
                    }
                    double flux = v_f * phi_f / dy;
                    if (j <= ny) div_flux[mesh.cell_idx(i, j)] -= flux;
                    if (j >= 2)  div_flux[mesh.cell_idx(i, j - 1)] += flux;
                }
            }
        };

        std::vector<double> k1, k2, phi_tmp(phi.size(), 0.0);
        for (int sub = 0; sub < n_sub; ++sub) {
            compute_rhs_adv(phi, k1);
            for (int j = 1; j <= ny; ++j) {
                for (int i = 1; i <= nx; ++i) {
                    int idx = mesh.cell_idx(i, j);
                    phi_tmp[idx] = phi[idx] - dt_sub * k1[idx];
                }
            }
            compute_rhs_adv(phi_tmp, k2);
            for (int j = 1; j <= ny; ++j) {
                for (int i = 1; i <= nx; ++i) {
                    int idx = mesh.cell_idx(i, j);
                    phi[idx] = phi[idx] - 0.5 * dt_sub * (k1[idx] + k2[idx]);
                }
            }
        }
        solve_diffusion(mesh, bc, gamma, dt, 0.5, phi);
        return;
    }

    // EULERIAN_UPWIND implicite + diffusion implicite
    const int n_cells = nx * ny;
    const double dvol = dx * dy;
    auto cell_dof = [&](int i, int j) { return (j - 1) * nx + (i - 1); };

    std::vector<int> rows, cols;
    std::vector<double> vals;
    std::vector<double> rhs(n_cells, 0.0), sol(n_cells, 0.0);
    std::vector<double> bnd_W(n_cells, 0.0), bnd_E(n_cells, 0.0), bnd_S(n_cells, 0.0), bnd_N(n_cells, 0.0);

    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            int c_dof = cell_dof(i, j);
            sol[c_dof] = phi[mesh.cell_idx(i, j)];
            double a_c = dvol / dt;
            rhs[c_dof] = a_c * phi[mesh.cell_idx(i, j)];

            double u_e = fields.u[mesh.u_idx(i + 1, j)];
            double u_w = fields.u[mesh.u_idx(i, j)];
            double v_n = fields.v[mesh.v_idx(i, j + 1)];
            double v_s = fields.v[mesh.v_idx(i, j)];

            double d_x = gamma * dy / dx;
            double d_y = gamma * dx / dy;
            double f_e = u_e * dy;
            double f_w = u_w * dy;
            double f_n = v_n * dx;
            double f_s = v_s * dx;

            // Est : flux = f_e * phi_e - d_x * (phi_E - phi_C)
            if (i < nx) {
                double ce_c = std::max(f_e, 0.0) + d_x;
                double ce_E = std::min(f_e, 0.0) - d_x;
                a_c += ce_c;
                rows.push_back(c_dof); cols.push_back(cell_dof(i + 1, j)); vals.push_back(ce_E);
            } else if (mesh.is_boundary_right) {
                if (bc.right.T_type == BCType::DIRICHLET) {
                    a_c += 2.0 * d_x;
                    rhs[c_dof] += (2.0 * d_x - f_e) * bc.right.T_val;
                } else {
                    a_c += f_e;
                }
            } else {
                a_c += std::max(f_e, 0.0) + d_x;
                bnd_E[c_dof] = std::min(f_e, 0.0) - d_x;
            }

            // Ouest : flux entrant = f_w * phi_w - d_x * (phi_C - phi_W) -> -flux
            if (i > 1) {
                double cw_c = std::max(-f_w, 0.0) + d_x;
                double cw_W = -std::max(f_w, 0.0) - d_x;
                a_c += cw_c;
                rows.push_back(c_dof); cols.push_back(cell_dof(i - 1, j)); vals.push_back(cw_W);
            } else if (mesh.is_boundary_left) {
                if (bc.left.T_type == BCType::DIRICHLET) {
                    a_c += 2.0 * d_x;
                    rhs[c_dof] += (2.0 * d_x + f_w) * bc.left.T_val;
                } else {
                    a_c -= f_w;
                }
            } else {
                a_c += std::max(-f_w, 0.0) + d_x;
                bnd_W[c_dof] = -std::max(f_w, 0.0) - d_x;
            }

            // Nord
            if (j < ny) {
                double cn_c = std::max(f_n, 0.0) + d_y;
                double cn_N = std::min(f_n, 0.0) - d_y;
                a_c += cn_c;
                rows.push_back(c_dof); cols.push_back(cell_dof(i, j + 1)); vals.push_back(cn_N);
            } else if (mesh.is_boundary_top) {
                if (bc.top.T_type == BCType::DIRICHLET) {
                    a_c += 2.0 * d_y;
                    rhs[c_dof] += (2.0 * d_y - f_n) * bc.top.T_val;
                } else {
                    a_c += f_n;
                }
            } else {
                a_c += std::max(f_n, 0.0) + d_y;
                bnd_N[c_dof] = std::min(f_n, 0.0) - d_y;
            }

            // Sud
            if (j > 1) {
                double cs_c = std::max(-f_s, 0.0) + d_y;
                double cs_S = -std::max(f_s, 0.0) - d_y;
                a_c += cs_c;
                rows.push_back(c_dof); cols.push_back(cell_dof(i, j - 1)); vals.push_back(cs_S);
            } else if (mesh.is_boundary_bottom) {
                if (bc.bottom.T_type == BCType::DIRICHLET) {
                    a_c += 2.0 * d_y;
                    rhs[c_dof] += (2.0 * d_y + f_s) * bc.bottom.T_val;
                } else {
                    a_c -= f_s;
                }
            } else {
                a_c += std::max(-f_s, 0.0) + d_y;
                bnd_S[c_dof] = -std::max(f_s, 0.0) - d_y;
            }

            rows.push_back(c_dof); cols.push_back(c_dof); vals.push_back(a_c);
        }
    }

    CSRMatrix A;
    A.set_from_triplets(n_cells, n_cells, rows, cols, vals);

    const bool need_sync = (mesh.num_procs > 1) ||
                           !mesh.is_boundary_left || !mesh.is_boundary_right ||
                           !mesh.is_boundary_bottom || !mesh.is_boundary_top;
    std::vector<double> x_halo(need_sync ? phi.size() : 0, 0.0);

    auto matvec = [&](const std::vector<double>& x_vec, std::vector<double>& y_vec) {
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
            if (!mesh.is_boundary_left)  y_vec[cell_dof(1, j)]  += bnd_W[cell_dof(1, j)]  * x_halo[mesh.cell_idx(0, j)];
            if (!mesh.is_boundary_right) y_vec[cell_dof(nx, j)] += bnd_E[cell_dof(nx, j)] * x_halo[mesh.cell_idx(nx + 1, j)];
        }
        for (int i = 1; i <= nx; ++i) {
            if (!mesh.is_boundary_bottom) y_vec[cell_dof(i, 1)]  += bnd_S[cell_dof(i, 1)]  * x_halo[mesh.cell_idx(i, 0)];
            if (!mesh.is_boundary_top)    y_vec[cell_dof(i, ny)] += bnd_N[cell_dof(i, ny)] * x_halo[mesh.cell_idx(i, ny + 1)];
        }
    };

    std::vector<double> r = rhs, Ax(n_cells, 0.0);
    matvec(sol, Ax);
    for (int i = 0; i < n_cells; ++i) r[i] -= Ax[i];

    std::vector<double> r0_hat = r, p = r;
    std::vector<double> v(n_cells, 0.0), s(n_cells, 0.0), t(n_cells, 0.0);
    std::vector<double> y_prec(n_cells, 0.0), z_prec(n_cells, 0.0);
    double rho_old = 1.0, alpha = 1.0, omega = 1.0;
    const double res_init = MpiComm::global_norm2(mesh, r, n_cells);
    if (res_init > 1.0e-15) {
        for (int iter = 0; iter < 500; ++iter) {
            double rho_new = MpiComm::global_dot_product(mesh, r0_hat, r, n_cells);
            if (std::abs(rho_new) <= 1.0e-300) break;
            if (iter > 0) {
                if (std::abs(rho_old) <= 1.0e-300 || std::abs(omega) <= 1.0e-300) {
                    r0_hat = r;
                    p = r;
                    rho_new = MpiComm::global_dot_product(mesh, r0_hat, r, n_cells);
                    if (std::abs(rho_new) <= 1.0e-300) break;
                } else {
                    double beta_param = (rho_new / rho_old) * (alpha / omega);
                    for (int i = 0; i < n_cells; ++i) p[i] = r[i] + beta_param * (p[i] - omega * v[i]);
                }
            } else {
                p = r;
            }
            for (int i = 0; i < n_cells; ++i) y_prec[i] = p[i] / A.diag[i];
            matvec(y_prec, v);
            double r0v = MpiComm::global_dot_product(mesh, r0_hat, v, n_cells);
            if (std::abs(r0v) <= 1.0e-300) break;
            alpha = rho_new / r0v;
            for (int i = 0; i < n_cells; ++i) s[i] = r[i] - alpha * v[i];
            if (MpiComm::global_norm2(mesh, s, n_cells) / res_init < 1.0e-13) {
                for (int i = 0; i < n_cells; ++i) sol[i] += alpha * y_prec[i];
                break;
            }
            for (int i = 0; i < n_cells; ++i) z_prec[i] = s[i] / A.diag[i];
            matvec(z_prec, t);
            double tt = MpiComm::global_dot_product(mesh, t, t, n_cells);
            double ts = MpiComm::global_dot_product(mesh, t, s, n_cells);
            omega = (tt > 1.0e-300) ? (ts / tt) : 0.0;
            for (int i = 0; i < n_cells; ++i) {
                sol[i] += alpha * y_prec[i] + omega * z_prec[i];
                r[i] = s[i] - omega * t[i];
            }
            rho_old = rho_new;
            if (MpiComm::global_norm2(mesh, r, n_cells) / res_init < 1.0e-13) break;
        }
    }

    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            phi[mesh.cell_idx(i, j)] = sol[cell_dof(i, j)];
        }
    }
    MpiComm::sync_cell_scalar(mesh, phi);
    apply_scalar_bc(mesh, bc, phi);
}

void ScalarVsmSolver::update_particles_flip(const Mesh2D& mesh, const DomainBC& bc,
                                            const std::vector<double>& phi_star,
                                            const std::vector<double>& phi_np1) {
    (void)bc;
    if (last_num_acc.size() == phi_star.size() && last_den_acc.size() == phi_star.size() &&
        last_vol_p2g.size() == phi_star.size()) {
        double loc_min = 0.0;
        for (int j = 1; j <= mesh.ny_local; ++j) {
            for (int i = 1; i <= mesh.nx_local; ++i) {
                const int idx = mesh.cell_idx(i, j);
                loc_min = std::min(loc_min, phi_star[idx]);
            }
        }
        const bool non_neg = (-MpiComm::global_max(mesh, -loc_min) >= -1.0e-14);
        const int* amask = (last_active_mask.size() == phi_star.size()) ? last_active_mask.data() : nullptr;
        apply_conservative_overlap_flip(mesh, particles, amask, false, true, non_neg,
                                        last_num_acc, last_den_acc, last_vol_p2g, phi_star, phi_np1);
        return;
    }

    const size_t n = phi_np1.size();
    std::vector<double> delta_phi(n, 0.0);
    for (size_t k = 0; k < n; ++k) {
        delta_phi[k] = phi_np1[k] - phi_star[k];
    }

    for (auto& p : particles) {
        if (!p.active) continue;
        p.phi += VelocityInterpolator::scalar_cell_bilinear(mesh, delta_phi, p.x, p.y);
    }
}

long long ScalarVsmSolver::prune_and_reseed(const Mesh2D& mesh, const VsmConfig& vsm_cfg,
                                            const std::vector<double>& phi_grid) {
    if (vsm_cfg.reseeding_mode == "NONE" || vsm_cfg.reseeding_mode == "none") {
        last_reseeding_ops = 0;
        return 0;
    }

    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    const int P = std::max(1, vsm_cfg.ppdpc);
    const double dx = mesh.dx;
    const double dy = mesh.dy;

    long long ops = 0;

    // Indexation cell-list pour complexité O(M)
    std::vector<std::vector<size_t>> cell_lists(static_cast<size_t>(nx * ny));
    for (size_t idx = 0; idx < particles.size(); ++idx) {
        if (!particles[idx].active) continue;
        int ci = std::clamp(particles[idx].cell_i, 1, nx);
        int cj = std::clamp(particles[idx].cell_j, 1, ny);
        cell_lists[static_cast<size_t>((cj - 1) * nx + (ci - 1))].push_back(idx);
    }

    if (vsm_cfg.reseeding_mode == "CELL_R1_R2") {
        const int target = P * P;
        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                auto& list = cell_lists[static_cast<size_t>((j - 1) * nx + (i - 1))];
                // (R1) Suppression si Mc > P^2 (Trouette 2020 Eq. 12)
                while (static_cast<int>(list.size()) > target) {
                    size_t best_pos = 0;
                    double best_dist = std::numeric_limits<double>::max();
                    for (size_t a = 0; a < list.size(); ++a) {
                        const auto& pa = particles[list[a]];
                        double dsum = 0.0;
                        for (size_t b = 0; b < list.size(); ++b) {
                            if (a == b) continue;
                            const auto& pb = particles[list[b]];
                            double ddx = pa.x - pb.x, ddy = pa.y - pb.y;
                            dsum += ddx * ddx + ddy * ddy;
                        }
                        if (dsum < best_dist) {
                            best_dist = dsum;
                            best_pos = a;
                        }
                    }
                    // Fusion conservative de la paire la plus proche (somme(w_p) et somme(phi_p*w_p) exactement conservées)
                    size_t best_b = (best_pos == 0) ? 1 : 0;
                    double min_d2 = std::numeric_limits<double>::max();
                    const auto& pa0 = particles[list[best_pos]];
                    for (size_t b = 0; b < list.size(); ++b) {
                        if (b == best_pos) continue;
                        const auto& pb0 = particles[list[b]];
                        double ddx = pa0.x - pb0.x, ddy = pa0.y - pb0.y;
                        double d2 = ddx * ddx + ddy * ddy;
                        if (d2 < min_d2) { min_d2 = d2; best_b = b; }
                    }
                    auto& pa = particles[list[best_pos]];
                    auto& pb = particles[list[best_b]];
                    const double wa = pa.wx * pa.wy, wb = pb.wx * pb.wy, w_sum = wa + wb;
                    if (w_sum > 1.0e-30) {
                        pa.x = std::clamp((wa * pa.x + wb * pb.x) / w_sum, mesh.xv(i), mesh.xv(i + 1));
                        pa.y = std::clamp((wa * pa.y + wb * pb.y) / w_sum, mesh.yv(j), mesh.yv(j + 1));
                        pa.phi = (wa * pa.phi + wb * pb.phi) / w_sum;
                        const double side = std::sqrt(w_sum);
                        pa.wx = side;
                        pa.wy = side;
                    }
                    pb.active = false;
                    list.erase(list.begin() + static_cast<std::ptrdiff_t>(best_b));
                    ops++;
                }
                // (R2) Division conservative si Mc < P^2 et particules donneuses disponibles
                int missing = target - static_cast<int>(list.size());
                if (missing > 0 && list.size() >= 2) {
                    for (int k = 0; k < missing; ++k) {
                        size_t d_pos = 0;
                        double max_w = -1.0;
                        for (size_t a = 0; a < list.size(); ++a) {
                            double wa = particles[list[a]].wx * particles[list[a]].wy;
                            if (wa > max_w) { max_w = wa; d_pos = a; }
                        }
                        if (max_w <= 1.0e-30) break;
                        auto& pd = particles[list[d_pos]];
                        pd.wx *= std::sqrt(0.5);
                        pd.wy *= std::sqrt(0.5);
                        int kx = k % P;
                        int ky = (k / P) % P;
                        double xp = mesh.xv(i) + (static_cast<double>(kx) + 0.5) * (dx / static_cast<double>(P));
                        double yp = mesh.yv(j) + (static_cast<double>(ky) + 0.5) * (dy / static_cast<double>(P));
                        VsmParticle np_mk{xp, yp, pd.phi, pd.wx, pd.wy, i, j, true};
                        particles.push_back(np_mk);
                        list.push_back(particles.size() - 1);
                        ops++;
                    }
                }
            }
        }
    } else {
        // Mode SUBQUADRANT_2X2 : élagage conservatif & ré-ensemencement conservatif par division de donneur
        const int max_q = std::max(1, vsm_cfg.max_per_quadrant);

        for (int j = 1; j <= ny; ++j) {
            const double yc = mesh.yc(j);
            for (int i = 1; i <= nx; ++i) {
                const double xc = mesh.xc(i);
                const auto& list = cell_lists[static_cast<size_t>((j - 1) * nx + (i - 1))];

                std::vector<size_t> q_idx[4];
                for (size_t idx : list) {
                    const auto& p = particles[idx];
                    int q = ((p.x >= xc) ? 1 : 0) + ((p.y >= yc) ? 2 : 0);
                    q_idx[q].push_back(idx);
                }

                for (int q = 0; q < 4; ++q) {
                    if (static_cast<int>(q_idx[q].size()) > max_q) {
                        std::vector<size_t>& ql = q_idx[q];
                        while (static_cast<int>(ql.size()) > max_q && ql.size() >= 2) {
                            size_t best_a = 0, best_b = 1;
                            double best_d2 = std::numeric_limits<double>::max();
                            for (size_t a = 0; a < ql.size(); ++a) {
                                const auto& pa = particles[ql[a]];
                                for (size_t b = a + 1; b < ql.size(); ++b) {
                                    const auto& pb = particles[ql[b]];
                                    double ddx = pa.x - pb.x;
                                    double ddy = pa.y - pb.y;
                                    double d2 = ddx * ddx + ddy * ddy;
                                    if (d2 < best_d2) {
                                        best_d2 = d2;
                                        best_a = a;
                                        best_b = b;
                                    }
                                }
                            }
                            auto& pa = particles[ql[best_a]];
                            auto& pb = particles[ql[best_b]];
                            const double wa = pa.wx * pa.wy;
                            const double wb = pb.wx * pb.wy;
                            const double w_sum = wa + wb;
                            if (w_sum > 1.0e-30) {
                                pa.x = std::clamp((wa * pa.x + wb * pb.x) / w_sum, mesh.xv(i), mesh.xv(i + 1));
                                pa.y = std::clamp((wa * pa.y + wb * pb.y) / w_sum, mesh.yv(j), mesh.yv(j + 1));
                                pa.phi = (wa * pa.phi + wb * pb.phi) / w_sum;
                                double side = std::sqrt(w_sum);
                                pa.wx = side;
                                pa.wy = side;
                            }
                            pb.active = false;
                            ql.erase(ql.begin() + static_cast<std::ptrdiff_t>(best_b));
                            ops++;
                        }
                    } else if (q_idx[q].empty() && list.size() >= 2) {
                        size_t d_q = 0, d_pos = 0;
                        double max_w = -1.0;
                        for (int qq = 0; qq < 4; ++qq) {
                            if (q_idx[qq].size() < 2) continue;
                            for (size_t a = 0; a < q_idx[qq].size(); ++a) {
                                double wp_d = particles[q_idx[qq][a]].wx * particles[q_idx[qq][a]].wy;
                                if (wp_d > max_w) { max_w = wp_d; d_q = static_cast<size_t>(qq); d_pos = a; }
                            }
                        }
                        if (max_w > 1.0e-30) {
                            auto& pd = particles[q_idx[d_q][d_pos]];
                            pd.wx *= std::sqrt(0.5);
                            pd.wy *= std::sqrt(0.5);
                            const double sx = (q & 1) ? +0.25 : -0.25;
                            const double sy = (q & 2) ? +0.25 : -0.25;
                            VsmParticle added{xc + sx * dx, yc + sy * dy, pd.phi, pd.wx, pd.wy, i, j, true};
                            particles.push_back(added);
                            q_idx[q].push_back(particles.size() - 1);
                            ops++;
                        }
                    }
                }
            }
        }
    }

    particles.erase(std::remove_if(particles.begin(), particles.end(),
                                   [](const VsmParticle& p) { return !p.active; }),
                    particles.end());

    last_reseeding_ops = ops;
    return ops;
}

void ScalarVsmSolver::step(const Mesh2D& mesh, const VsmConfig& vsm_cfg, const DomainBC& bc,
                           const FlowFields& fields_n, const FlowFields& fields_np1,
                           double gamma, double dt, std::vector<double>& phi) {
    const double theta = (vsm_cfg.diffusion_time == "IMPLICIT_EULER") ? 1.0 : 0.5;
    std::vector<double> phi_star(phi.size(), 0.0);

    if (vsm_cfg.time_splitting == "STRANG") {
        // Strang splitting d'ordre 2 : A(dt/2) -> D(dt) -> A(dt/2)
        prune_and_reseed(mesh, vsm_cfg, phi);
        advect_rk2(mesh, vsm_cfg, bc, fields_n, fields_np1, 0.5 * dt);
        migrate_mpi(mesh, bc);
        project_to_grid(mesh, bc, phi, phi_star);

        phi = phi_star;
        solve_diffusion(mesh, bc, gamma, dt, theta, phi);
        update_particles_flip(mesh, bc, phi_star, phi);

        advect_rk2(mesh, vsm_cfg, bc, fields_n, fields_np1, 0.5 * dt);
        migrate_mpi(mesh, bc);
        project_to_grid(mesh, bc, phi, phi);
    } else {
        // Sequential Operator Splitting (SOS) : Reseed -> A(dt) -> P2G -> D(dt) -> FLIP
        prune_and_reseed(mesh, vsm_cfg, phi);
        advect_rk2(mesh, vsm_cfg, bc, fields_n, fields_np1, dt);
        migrate_mpi(mesh, bc);
        project_to_grid(mesh, bc, phi, phi_star);

        phi = phi_star;
        solve_diffusion(mesh, bc, gamma, dt, theta, phi);
        update_particles_flip(mesh, bc, phi_star, phi);
    }
}

void ScalarVsmSolver::write_vtk(const Mesh2D& mesh, const std::string& output_dir,
                                const std::string& case_name, int step) const {
    if (mesh.rank == 0) {
        std::filesystem::create_directories(output_dir);
    }
    MPI_Barrier(mesh.comm);

    std::ostringstream ss_step;
    ss_step << std::setfill('0') << std::setw(6) << step;

    std::ostringstream fn;
    fn << output_dir << "/" << case_name << "_vsm_p" << mesh.rank << "_" << ss_step.str() << ".vtk";
    std::ofstream ofs(fn.str());
    if (!ofs.is_open()) return;

    ofs << "# vtk DataFile Version 3.0\n"
        << "COVOF2D VSM Scalar Particles\n"
        << "ASCII\n"
        << "DATASET POLYDATA\n"
        << "POINTS " << particles.size() << " double\n";
    ofs << std::scientific << std::setprecision(10);
    for (const auto& p : particles) {
        ofs << p.x << " " << p.y << " 0.0\n";
    }
    ofs << "POINT_DATA " << particles.size() << "\n"
        << "SCALARS Phi double 1\n"
        << "LOOKUP_TABLE default\n";
    for (const auto& p : particles) {
        ofs << p.phi << "\n";
    }
}

// =============================================================================
// Extensions Palier P2 : Couplage Navier-Stokes + VOF + Brinkman + Sources
// =============================================================================

double ScalarVsmSolver::eval_boundary_scalar(const BoundaryCondition& bcs, double coord) {
    if (bcs.phi_type != BCType::DIRICHLET) return 0.0;
    if (bcs.phi_profile == "JET_INLET") {
        double hw = (bcs.phi_width > 0.0) ? 0.5 * bcs.phi_width : 0.05;
        return (std::abs(coord - bcs.phi_center) <= hw) ? bcs.phi_val : 0.0;
    } else if (bcs.phi_profile == "GAUSSIAN") {
        double sig = std::max(1.0e-6, (bcs.phi_width > 0.0) ? 0.5 * bcs.phi_width : 0.05);
        double d = (coord - bcs.phi_center) / sig;
        return bcs.phi_val * std::exp(-0.5 * d * d);
    }
    return bcs.phi_val;
}

double ScalarVsmSolver::eval_volumetric_sources(const ScalarTransportConfig& s_cfg, double x, double y, double t) {
    double total = 0.0;
    for (const auto& sc : s_cfg.sources) {
        if (t < sc.t_start - 1.0e-12 || t > sc.t_end + 1.0e-12) continue;
        if (sc.type == "BOX") {
            if (x >= sc.x0 && x <= sc.x1 && y >= sc.y0 && y <= sc.y1) total += sc.rate;
        } else if (sc.type == "DISK") {
            double dx = x - sc.xc, dy = y - sc.yc;
            if (dx * dx + dy * dy <= sc.radius * sc.radius) total += sc.rate;
        } else if (sc.type == "GAUSSIAN") {
            double dx = x - sc.xc, dy = y - sc.yc;
            double s2 = std::max(1.0e-12, sc.radius * sc.radius);
            total += sc.rate * std::exp(-0.5 * (dx * dx + dy * dy) / s2);
        }
    }
    return total;
}

void ScalarVsmSolver::apply_scalar_bc_cfg(const Mesh2D& mesh, const DomainBC& bc, std::vector<double>& phi) {
    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;

    if (bc.left.phi_type == BCType::PERIODIC && mesh.dims[0] == 1) {
        for (int j = 1; j <= ny; ++j) {
            phi[mesh.cell_idx(0, j)]      = phi[mesh.cell_idx(nx, j)];
            phi[mesh.cell_idx(nx + 1, j)] = phi[mesh.cell_idx(1, j)];
        }
    }
    if (bc.bottom.phi_type == BCType::PERIODIC && mesh.dims[1] == 1) {
        for (int i = 1; i <= nx; ++i) {
            phi[mesh.cell_idx(i, 0)]      = phi[mesh.cell_idx(i, ny)];
            phi[mesh.cell_idx(i, ny + 1)] = phi[mesh.cell_idx(i, 1)];
        }
    }

    if (mesh.is_boundary_left) {
        for (int j = 1; j <= ny; ++j) {
            phi[mesh.cell_idx(0, j)] = (bc.left.phi_type == BCType::DIRICHLET)
                                           ? (2.0 * eval_boundary_scalar(bc.left, mesh.yc(j)) - phi[mesh.cell_idx(1, j)])
                                           : phi[mesh.cell_idx(1, j)];
        }
    }
    if (mesh.is_boundary_right) {
        for (int j = 1; j <= ny; ++j) {
            phi[mesh.cell_idx(nx + 1, j)] = (bc.right.phi_type == BCType::DIRICHLET)
                                                ? (2.0 * eval_boundary_scalar(bc.right, mesh.yc(j)) - phi[mesh.cell_idx(nx, j)])
                                                : phi[mesh.cell_idx(nx, j)];
        }
    }
    if (mesh.is_boundary_bottom) {
        for (int i = 1; i <= nx; ++i) {
            phi[mesh.cell_idx(i, 0)] = (bc.bottom.phi_type == BCType::DIRICHLET)
                                           ? (2.0 * eval_boundary_scalar(bc.bottom, mesh.xc(i)) - phi[mesh.cell_idx(i, 1)])
                                           : phi[mesh.cell_idx(i, 1)];
        }
    }
    if (mesh.is_boundary_top) {
        for (int i = 1; i <= nx; ++i) {
            phi[mesh.cell_idx(i, ny + 1)] = (bc.top.phi_type == BCType::DIRICHLET)
                                                ? (2.0 * eval_boundary_scalar(bc.top, mesh.xc(i)) - phi[mesh.cell_idx(i, ny)])
                                                : phi[mesh.cell_idx(i, ny)];
        }
    }

    if (mesh.is_boundary_left && mesh.is_boundary_bottom) {
        phi[mesh.cell_idx(0, 0)] = 0.5 * (phi[mesh.cell_idx(1, 0)] + phi[mesh.cell_idx(0, 1)]);
    }
    if (mesh.is_boundary_right && mesh.is_boundary_bottom) {
        phi[mesh.cell_idx(nx + 1, 0)] = 0.5 * (phi[mesh.cell_idx(nx, 0)] + phi[mesh.cell_idx(nx + 1, 1)]);
    }
    if (mesh.is_boundary_left && mesh.is_boundary_top) {
        phi[mesh.cell_idx(0, ny + 1)] = 0.5 * (phi[mesh.cell_idx(1, ny + 1)] + phi[mesh.cell_idx(0, ny)]);
    }
    if (mesh.is_boundary_right && mesh.is_boundary_top) {
        phi[mesh.cell_idx(nx + 1, ny + 1)] = 0.5 * (phi[mesh.cell_idx(nx, ny + 1)] + phi[mesh.cell_idx(nx + 1, ny)]);
    }
}

void ScalarVsmSolver::compute_active_mask(const Mesh2D& mesh, const FlowFields& fields,
                                          const ScalarTransportConfig& s_cfg, bool enable_two_phase,
                                          std::vector<int>& active_mask,
                                          const BiofilmConfig* bio_cfg) {
    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    active_mask.assign(mesh.nx_ghost * mesh.ny_ghost, 1);

    const bool exclude_biofilm = (bio_cfg && bio_cfg->enabled && !bio_cfg->allow_scalar_inside &&
                                  fields.B.size() == static_cast<size_t>(mesh.nx_ghost * mesh.ny_ghost));

    std::vector<double> mask_d(mesh.nx_ghost * mesh.ny_ghost, 1.0);
    for (int j = 0; j <= ny + 1; ++j) {
        for (int i = 0; i <= nx + 1; ++i) {
            const int idx = mesh.cell_idx(i, j);
            bool ok = true;
            if (s_cfg.mask_obstacles && fields.solid_mask.size() == static_cast<size_t>(mesh.nx_ghost * mesh.ny_ghost)) {
                if (fields.solid_mask[idx] != 0) ok = false;
            }
            if (ok && exclude_biofilm && fields.B[idx] > 1.0e-6) {
                ok = false;
            }
            if (ok && enable_two_phase && s_cfg.phase_confined) {
                if (fields.C[idx] < s_cfg.water_threshold) ok = false;
            }
            mask_d[idx] = ok ? 1.0 : 0.0;
        }
    }
    MpiComm::sync_cell_scalar(mesh, mask_d);
    for (size_t k = 0; k < mask_d.size(); ++k) {
        active_mask[k] = (mask_d[k] > 0.5) ? 1 : 0;
    }
}

void ScalarVsmSolver::solve_diffusion_coupled(const Mesh2D& mesh, const DomainBC& bc,
                                              const ScalarTransportConfig& s_cfg,
                                              const std::vector<int>& active_mask,
                                              double t_mid, double dt, double theta,
                                              std::vector<double>& phi,
                                              const std::vector<double>* gamma_field,
                                              const BiofilmConfig* bio_cfg,
                                              const std::vector<double>* B_field) {
    MpiComm::sync_cell_scalar(mesh, phi);
    apply_scalar_bc_cfg(mesh, bc, phi);
    MpiComm::sync_cell_scalar(mesh, phi);
    apply_scalar_bc_cfg(mesh, bc, phi);
    if (dt <= 0.0) return;

    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    const int n_cells = nx * ny;
    const double dx = mesh.dx;
    const double dy = mesh.dy;
    const double dvol = dx * dy;
    const double gamma = std::max(0.0, s_cfg.diffusivity);
    const double d_x_const = gamma * dy / dx;
    const double d_y_const = gamma * dx / dy;
    const bool var_g = (gamma_field != nullptr && gamma_field->size() == phi.size());
    auto face_gamma = [&](int c1, int c2) -> double {
        if (!var_g) return gamma;
        const double g1 = (*gamma_field)[c1], g2 = (*gamma_field)[c2];
        const double den = g1 + g2;
        return (den > 1.0e-30) ? (2.0 * g1 * g2 / den) : 0.0;
    };
    const double imp = std::clamp(theta, 0.0, 1.0);
    const double exp_w = 1.0 - imp;
    const bool bio_react = (bio_cfg && bio_cfg->enabled && bio_cfg->reaction_enabled &&
                            B_field && B_field->size() == phi.size());

    auto cell_dof = [&](int i, int j) { return (j - 1) * nx + (i - 1); };

    std::vector<int> rows, cols;
    std::vector<double> vals;
    rows.reserve(static_cast<size_t>(5 * n_cells));
    cols.reserve(static_cast<size_t>(5 * n_cells));
    vals.reserve(static_cast<size_t>(5 * n_cells));

    std::vector<double> rhs(n_cells, 0.0), sol(n_cells, 0.0);
    std::vector<double> bnd_W(n_cells, 0.0), bnd_E(n_cells, 0.0), bnd_S(n_cells, 0.0), bnd_N(n_cells, 0.0);

    for (int j = 1; j <= ny; ++j) {
        const double yc = mesh.yc(j);
        for (int i = 1; i <= nx; ++i) {
            const double xc = mesh.xc(i);
            const int c_dof = cell_dof(i, j);
            const int c_idx = mesh.cell_idx(i, j);

            if (active_mask[c_idx] == 0) {
                rows.push_back(c_dof); cols.push_back(c_dof); vals.push_back(dvol / dt);
                rhs[c_dof] = 0.0;
                sol[c_dof] = 0.0;
                continue;
            }

            const double phi_c = phi[c_idx];
            sol[c_dof] = phi_c;
            double a_c = dvol / dt;
            if (bio_react) {
                a_c += dvol * monod_consumption_coeff(phi_c, (*B_field)[c_idx], *bio_cfg);
            }
            double b_rhs = (dvol / dt) * phi_c + dvol * eval_volumetric_sources(s_cfg, xc, yc, t_mid);
            const double d_x_e = var_g ? (face_gamma(c_idx, mesh.cell_idx(i + 1, j)) * dy / dx) : d_x_const;
            const double d_x_w = var_g ? (face_gamma(c_idx, mesh.cell_idx(i - 1, j)) * dy / dx) : d_x_const;
            const double d_y_n = var_g ? (face_gamma(c_idx, mesh.cell_idx(i, j + 1)) * dx / dy) : d_y_const;
            const double d_y_s = var_g ? (face_gamma(c_idx, mesh.cell_idx(i, j - 1)) * dx / dy) : d_y_const;

            // Est
            if (i < nx) {
                if (active_mask[mesh.cell_idx(i + 1, j)] != 0) {
                    a_c += imp * d_x_e;
                    rows.push_back(c_dof); cols.push_back(cell_dof(i + 1, j)); vals.push_back(-imp * d_x_e);
                    b_rhs += exp_w * d_x_e * (phi[mesh.cell_idx(i + 1, j)] - phi_c);
                }
            } else if (mesh.is_boundary_right) {
                if (bc.right.phi_type == BCType::DIRICHLET) {
                    const double d_xb = var_g ? ((*gamma_field)[c_idx] * dy / dx) : d_x_const;
                    double p_b = eval_boundary_scalar(bc.right, yc);
                    a_c += imp * 2.0 * d_xb;
                    b_rhs += 2.0 * d_xb * p_b - exp_w * 2.0 * d_xb * phi_c;
                }
            } else if (active_mask[mesh.cell_idx(i + 1, j)] != 0) {
                a_c += imp * d_x_e;
                bnd_E[c_dof] = -imp * d_x_e;
                b_rhs += exp_w * d_x_e * (phi[mesh.cell_idx(i + 1, j)] - phi_c);
            }

            // Ouest
            if (i > 1) {
                if (active_mask[mesh.cell_idx(i - 1, j)] != 0) {
                    a_c += imp * d_x_w;
                    rows.push_back(c_dof); cols.push_back(cell_dof(i - 1, j)); vals.push_back(-imp * d_x_w);
                    b_rhs += exp_w * d_x_w * (phi[mesh.cell_idx(i - 1, j)] - phi_c);
                }
            } else if (mesh.is_boundary_left) {
                if (bc.left.phi_type == BCType::DIRICHLET) {
                    const double d_xb = var_g ? ((*gamma_field)[c_idx] * dy / dx) : d_x_const;
                    double p_b = eval_boundary_scalar(bc.left, yc);
                    a_c += imp * 2.0 * d_xb;
                    b_rhs += 2.0 * d_xb * p_b - exp_w * 2.0 * d_xb * phi_c;
                }
            } else if (active_mask[mesh.cell_idx(i - 1, j)] != 0) {
                a_c += imp * d_x_w;
                bnd_W[c_dof] = -imp * d_x_w;
                b_rhs += exp_w * d_x_w * (phi[mesh.cell_idx(i - 1, j)] - phi_c);
            }

            // Nord
            if (j < ny) {
                if (active_mask[mesh.cell_idx(i, j + 1)] != 0) {
                    a_c += imp * d_y_n;
                    rows.push_back(c_dof); cols.push_back(cell_dof(i, j + 1)); vals.push_back(-imp * d_y_n);
                    b_rhs += exp_w * d_y_n * (phi[mesh.cell_idx(i, j + 1)] - phi_c);
                }
            } else if (mesh.is_boundary_top) {
                if (bc.top.phi_type == BCType::DIRICHLET) {
                    const double d_yb = var_g ? ((*gamma_field)[c_idx] * dx / dy) : d_y_const;
                    double p_b = eval_boundary_scalar(bc.top, xc);
                    a_c += imp * 2.0 * d_yb;
                    b_rhs += 2.0 * d_yb * p_b - exp_w * 2.0 * d_yb * phi_c;
                }
            } else if (active_mask[mesh.cell_idx(i, j + 1)] != 0) {
                a_c += imp * d_y_n;
                bnd_N[c_dof] = -imp * d_y_n;
                b_rhs += exp_w * d_y_n * (phi[mesh.cell_idx(i, j + 1)] - phi_c);
            }

            // Sud
            if (j > 1) {
                if (active_mask[mesh.cell_idx(i, j - 1)] != 0) {
                    a_c += imp * d_y_s;
                    rows.push_back(c_dof); cols.push_back(cell_dof(i, j - 1)); vals.push_back(-imp * d_y_s);
                    b_rhs += exp_w * d_y_s * (phi[mesh.cell_idx(i, j - 1)] - phi_c);
                }
            } else if (mesh.is_boundary_bottom) {
                if (bc.bottom.phi_type == BCType::DIRICHLET) {
                    const double d_yb = var_g ? ((*gamma_field)[c_idx] * dx / dy) : d_y_const;
                    double p_b = eval_boundary_scalar(bc.bottom, xc);
                    a_c += imp * 2.0 * d_yb;
                    b_rhs += 2.0 * d_yb * p_b - exp_w * 2.0 * d_yb * phi_c;
                }
            } else if (active_mask[mesh.cell_idx(i, j - 1)] != 0) {
                a_c += imp * d_y_s;
                bnd_S[c_dof] = -imp * d_y_s;
                b_rhs += exp_w * d_y_s * (phi[mesh.cell_idx(i, j - 1)] - phi_c);
            }

            rows.push_back(c_dof); cols.push_back(c_dof); vals.push_back(a_c);
            rhs[c_dof] = b_rhs;
        }
    }

    CSRMatrix A;
    A.set_from_triplets(n_cells, n_cells, rows, cols, vals);

    const bool need_sync = (mesh.num_procs > 1) ||
                           !mesh.is_boundary_left || !mesh.is_boundary_right ||
                           !mesh.is_boundary_bottom || !mesh.is_boundary_top;
    std::vector<double> x_halo(need_sync ? phi.size() : 0, 0.0);

    auto matvec = [&](const std::vector<double>& x_vec, std::vector<double>& y_vec) {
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
            if (!mesh.is_boundary_left)  y_vec[cell_dof(1, j)]  += bnd_W[cell_dof(1, j)]  * x_halo[mesh.cell_idx(0, j)];
            if (!mesh.is_boundary_right) y_vec[cell_dof(nx, j)] += bnd_E[cell_dof(nx, j)] * x_halo[mesh.cell_idx(nx + 1, j)];
        }
        for (int i = 1; i <= nx; ++i) {
            if (!mesh.is_boundary_bottom) y_vec[cell_dof(i, 1)]  += bnd_S[cell_dof(i, 1)]  * x_halo[mesh.cell_idx(i, 0)];
            if (!mesh.is_boundary_top)    y_vec[cell_dof(i, ny)] += bnd_N[cell_dof(i, ny)] * x_halo[mesh.cell_idx(i, ny + 1)];
        }
    };

    std::vector<double> r = rhs, Ax(n_cells, 0.0);
    matvec(sol, Ax);
    for (int i = 0; i < n_cells; ++i) r[i] -= Ax[i];

    std::vector<double> r0_hat = r, p = r;
    std::vector<double> v(n_cells, 0.0), s(n_cells, 0.0), t(n_cells, 0.0);
    std::vector<double> y_prec(n_cells, 0.0), z_prec(n_cells, 0.0);
    double rho_old = 1.0, alpha = 1.0, omega = 1.0;
    const double res_init = MpiComm::global_norm2(mesh, r, n_cells);
    if (res_init > 1.0e-15) {
        for (int iter = 0; iter < 500; ++iter) {
            double rho_new = MpiComm::global_dot_product(mesh, r0_hat, r, n_cells);
            if (std::abs(rho_new) <= 1.0e-300) break;
            if (iter > 0) {
                if (std::abs(rho_old) <= 1.0e-300 || std::abs(omega) <= 1.0e-300) {
                    r0_hat = r;
                    p = r;
                    rho_new = MpiComm::global_dot_product(mesh, r0_hat, r, n_cells);
                    if (std::abs(rho_new) <= 1.0e-300) break;
                } else {
                    double beta_param = (rho_new / rho_old) * (alpha / omega);
                    for (int i = 0; i < n_cells; ++i) p[i] = r[i] + beta_param * (p[i] - omega * v[i]);
                }
            } else {
                p = r;
            }
            for (int i = 0; i < n_cells; ++i) y_prec[i] = p[i] / A.diag[i];
            matvec(y_prec, v);
            double r0v = MpiComm::global_dot_product(mesh, r0_hat, v, n_cells);
            if (std::abs(r0v) <= 1.0e-300) break;
            alpha = rho_new / r0v;
            for (int i = 0; i < n_cells; ++i) s[i] = r[i] - alpha * v[i];
            if (MpiComm::global_norm2(mesh, s, n_cells) / res_init < 1.0e-13) {
                for (int i = 0; i < n_cells; ++i) sol[i] += alpha * y_prec[i];
                break;
            }
            for (int i = 0; i < n_cells; ++i) z_prec[i] = s[i] / A.diag[i];
            matvec(z_prec, t);
            double tt = MpiComm::global_dot_product(mesh, t, t, n_cells);
            double ts = MpiComm::global_dot_product(mesh, t, s, n_cells);
            omega = (tt > 1.0e-300) ? (ts / tt) : 0.0;
            for (int i = 0; i < n_cells; ++i) {
                sol[i] += alpha * y_prec[i] + omega * z_prec[i];
                r[i] = s[i] - omega * t[i];
            }
            rho_old = rho_new;
            if (MpiComm::global_norm2(mesh, r, n_cells) / res_init < 1.0e-13) break;
        }
    }

    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            const int idx = mesh.cell_idx(i, j);
            phi[idx] = (active_mask[idx] != 0) ? sol[cell_dof(i, j)] : 0.0;
        }
    }
    MpiComm::sync_cell_scalar(mesh, phi);
    apply_scalar_bc_cfg(mesh, bc, phi);
}

void ScalarVsmSolver::solve_eulerian_ade_coupled(const Mesh2D& mesh, const DomainBC& bc,
                                                 const ScalarTransportConfig& s_cfg,
                                                 const FlowFields& fields,
                                                 const std::vector<int>& active_mask,
                                                 double t_mid, double dt,
                                                 const std::string& scheme,
                                                 std::vector<double>& phi,
                                                 const std::vector<double>* gamma_field,
                                                 const BiofilmConfig* bio_cfg,
                                                 const std::vector<double>* B_field) {
    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    const double dx = mesh.dx;
    const double dy = mesh.dy;

    MpiComm::sync_cell_scalar(mesh, phi);
    apply_scalar_bc_cfg(mesh, bc, phi);

    if (scheme == "EULERIAN_TVD") {
        double loc_cfl = 0.0;
        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx + 1; ++i) {
                loc_cfl = std::max(loc_cfl, std::abs(fields.u[mesh.u_idx(i, j)]) * dt / dx);
            }
        }
        for (int j = 1; j <= ny + 1; ++j) {
            for (int i = 1; i <= nx; ++i) {
                loc_cfl = std::max(loc_cfl, std::abs(fields.v[mesh.v_idx(i, j)]) * dt / dy);
            }
        }
        double glob_cfl = MpiComm::global_max(mesh, loc_cfl);
        int n_sub = std::max(1, static_cast<int>(std::ceil(glob_cfl / 0.4)));
        double dt_sub = dt / static_cast<double>(n_sub);

        auto compute_rhs_adv = [&](std::vector<double>& state, std::vector<double>& div_flux) {
            MpiComm::sync_cell_scalar(mesh, state);
            apply_scalar_bc_cfg(mesh, bc, state);
            div_flux.assign(state.size(), 0.0);

            auto get_cell = [&](int ii, int jj) {
                int ci = std::clamp(ii, 0, nx + 1);
                int cj = std::clamp(jj, 0, ny + 1);
                return state[mesh.cell_idx(ci, cj)];
            };

            std::vector<double> phi_L_pos, phi_L_neg, phi_R_pos, phi_R_neg;
            std::vector<double> phi_B_pos, phi_B_neg, phi_T_pos, phi_T_neg;
            exchange_tvd_mpi_face_values(mesh, state, fields, active_mask.data(),
                                         phi_L_pos, phi_L_neg, phi_R_pos, phi_R_neg,
                                         phi_B_pos, phi_B_neg, phi_T_pos, phi_T_neg);

            // Flux selon X (coupé si face adjacente à cellule inactive solide/air)
            for (int j = 1; j <= ny; ++j) {
                for (int i = 1; i <= nx + 1; ++i) {
                    double u_f = fields.u[mesh.u_idx(i, j)];
                    double phi_f = 0.0;
                    if (i == 1 && mesh.is_boundary_left) {
                        if (active_mask[mesh.cell_idx(1, j)] == 0) continue;
                        phi_f = (bc.left.phi_type == BCType::DIRICHLET)
                                    ? eval_boundary_scalar(bc.left, mesh.yc(j))
                                    : state[mesh.cell_idx(1, j)];
                    } else if (i == nx + 1 && mesh.is_boundary_right) {
                        if (active_mask[mesh.cell_idx(nx, j)] == 0) continue;
                        phi_f = (bc.right.phi_type == BCType::DIRICHLET)
                                    ? eval_boundary_scalar(bc.right, mesh.yc(j))
                                    : state[mesh.cell_idx(nx, j)];
                    } else {
                        if (active_mask[mesh.cell_idx(i - 1, j)] == 0 || active_mask[mesh.cell_idx(i, j)] == 0) continue;
                        if (mesh.dims[0] > 1 && i == 1 && !mesh.is_boundary_left) {
                            phi_f = (u_f >= 0.0) ? phi_L_pos[j] : phi_L_neg[j];
                        } else if (mesh.dims[0] > 1 && i == nx + 1 && !mesh.is_boundary_right) {
                            phi_f = (u_f >= 0.0) ? phi_R_pos[j] : phi_R_neg[j];
                        } else {
                            double p_u = state[mesh.cell_idx(i - 1, j)];
                            double p_d = state[mesh.cell_idx(i, j)];
                            double p_uu = (u_f >= 0.0) ? get_cell(i - 2, j) : get_cell(i + 1, j);
                            phi_f = tvd_face_value(p_uu, p_u, p_d, u_f);
                        }
                    }
                    double flux = u_f * phi_f / dx;
                    if (i <= nx) div_flux[mesh.cell_idx(i, j)] -= flux;
                    if (i >= 2)  div_flux[mesh.cell_idx(i - 1, j)] += flux;
                }
            }

            // Flux selon Y
            for (int j = 1; j <= ny + 1; ++j) {
                for (int i = 1; i <= nx; ++i) {
                    double v_f = fields.v[mesh.v_idx(i, j)];
                    double phi_f = 0.0;
                    if (j == 1 && mesh.is_boundary_bottom) {
                        if (active_mask[mesh.cell_idx(i, 1)] == 0) continue;
                        phi_f = (bc.bottom.phi_type == BCType::DIRICHLET)
                                    ? eval_boundary_scalar(bc.bottom, mesh.xc(i))
                                    : state[mesh.cell_idx(i, 1)];
                    } else if (j == ny + 1 && mesh.is_boundary_top) {
                        if (active_mask[mesh.cell_idx(i, ny)] == 0) continue;
                        phi_f = (bc.top.phi_type == BCType::DIRICHLET)
                                    ? eval_boundary_scalar(bc.top, mesh.xc(i))
                                    : state[mesh.cell_idx(i, ny)];
                    } else {
                        if (active_mask[mesh.cell_idx(i, j - 1)] == 0 || active_mask[mesh.cell_idx(i, j)] == 0) continue;
                        if (mesh.dims[1] > 1 && j == 1 && !mesh.is_boundary_bottom) {
                            phi_f = (v_f >= 0.0) ? phi_B_pos[i] : phi_B_neg[i];
                        } else if (mesh.dims[1] > 1 && j == ny + 1 && !mesh.is_boundary_top) {
                            phi_f = (v_f >= 0.0) ? phi_T_pos[i] : phi_T_neg[i];
                        } else {
                            double p_u = state[mesh.cell_idx(i, j - 1)];
                            double p_d = state[mesh.cell_idx(i, j)];
                            double p_uu = (v_f >= 0.0) ? get_cell(i, j - 2) : get_cell(i, j + 1);
                            phi_f = tvd_face_value(p_uu, p_u, p_d, v_f);
                        }
                    }
                    double flux = v_f * phi_f / dy;
                    if (j <= ny) div_flux[mesh.cell_idx(i, j)] -= flux;
                    if (j >= 2)  div_flux[mesh.cell_idx(i, j - 1)] += flux;
                }
            }
        };

        std::vector<double> k1, k2, phi_tmp(phi.size(), 0.0);
        for (int sub = 0; sub < n_sub; ++sub) {
            compute_rhs_adv(phi, k1);
            for (int j = 1; j <= ny; ++j) {
                for (int i = 1; i <= nx; ++i) {
                    int idx = mesh.cell_idx(i, j);
                    phi_tmp[idx] = (active_mask[idx] != 0) ? (phi[idx] - dt_sub * k1[idx]) : 0.0;
                }
            }
            compute_rhs_adv(phi_tmp, k2);
            for (int j = 1; j <= ny; ++j) {
                for (int i = 1; i <= nx; ++i) {
                    int idx = mesh.cell_idx(i, j);
                    phi[idx] = (active_mask[idx] != 0) ? (phi[idx] - 0.5 * dt_sub * (k1[idx] + k2[idx])) : 0.0;
                }
            }
        }
        solve_diffusion_coupled(mesh, bc, s_cfg, active_mask, t_mid, dt, 0.5, phi, gamma_field, bio_cfg, B_field);
        return;
    }

    // EULERIAN_UPWIND implicite masqué + diffusion implicite + sources
    const int n_cells = nx * ny;
    const double dvol = dx * dy;
    const double gamma = std::max(0.0, s_cfg.diffusivity);
    const double d_x_const = gamma * dy / dx;
    const double d_y_const = gamma * dx / dy;
    const bool bio_react = (bio_cfg && bio_cfg->enabled && bio_cfg->reaction_enabled &&
                            B_field && B_field->size() == phi.size());
    const bool var_g = (gamma_field != nullptr && gamma_field->size() == phi.size());
    auto face_gamma = [&](int c1, int c2) -> double {
        if (!var_g) return gamma;
        const double g1 = (*gamma_field)[c1], g2 = (*gamma_field)[c2];
        const double den = g1 + g2;
        return (den > 1.0e-30) ? (2.0 * g1 * g2 / den) : 0.0;
    };
    auto cell_dof = [&](int i, int j) { return (j - 1) * nx + (i - 1); };

    std::vector<int> rows, cols;
    std::vector<double> vals;
    std::vector<double> rhs(n_cells, 0.0), sol(n_cells, 0.0);
    std::vector<double> bnd_W(n_cells, 0.0), bnd_E(n_cells, 0.0), bnd_S(n_cells, 0.0), bnd_N(n_cells, 0.0);

    for (int j = 1; j <= ny; ++j) {
        const double yc = mesh.yc(j);
        for (int i = 1; i <= nx; ++i) {
            const double xc = mesh.xc(i);
            const int c_dof = cell_dof(i, j);
            const int c_idx = mesh.cell_idx(i, j);
            if (active_mask[c_idx] == 0) {
                rows.push_back(c_dof); cols.push_back(c_dof); vals.push_back(dvol / dt);
                rhs[c_dof] = 0.0;
                sol[c_dof] = 0.0;
                continue;
            }
            sol[c_dof] = phi[c_idx];
            double a_c = dvol / dt;
            rhs[c_dof] = a_c * phi[c_idx] + dvol * eval_volumetric_sources(s_cfg, xc, yc, t_mid);
            if (bio_react) {
                a_c += dvol * monod_consumption_coeff(phi[c_idx], (*B_field)[c_idx], *bio_cfg);
            }

            double f_e = fields.u[mesh.u_idx(i + 1, j)] * dy;
            double f_w = fields.u[mesh.u_idx(i, j)] * dy;
            double f_n = fields.v[mesh.v_idx(i, j + 1)] * dx;
            double f_s = fields.v[mesh.v_idx(i, j)] * dx;
            double d_x_e = var_g ? (face_gamma(c_idx, mesh.cell_idx(i + 1, j)) * dy / dx) : d_x_const;
            double d_x_w = var_g ? (face_gamma(c_idx, mesh.cell_idx(i - 1, j)) * dy / dx) : d_x_const;
            double d_y_n = var_g ? (face_gamma(c_idx, mesh.cell_idx(i, j + 1)) * dx / dy) : d_y_const;
            double d_y_s = var_g ? (face_gamma(c_idx, mesh.cell_idx(i, j - 1)) * dx / dy) : d_y_const;

            // Est
            if (i < nx) {
                if (active_mask[mesh.cell_idx(i + 1, j)] != 0) {
                    a_c += std::max(f_e, 0.0) + d_x_e;
                    rows.push_back(c_dof); cols.push_back(cell_dof(i + 1, j)); vals.push_back(std::min(f_e, 0.0) - d_x_e);
                }
            } else if (mesh.is_boundary_right) {
                if (bc.right.phi_type == BCType::DIRICHLET) {
                    double d_xb = var_g ? ((*gamma_field)[c_idx] * dy / dx) : d_x_const;
                    a_c += 2.0 * d_xb;
                    rhs[c_dof] += (2.0 * d_xb - f_e) * eval_boundary_scalar(bc.right, yc);
                } else {
                    a_c += f_e;
                }
            } else if (active_mask[mesh.cell_idx(i + 1, j)] != 0) {
                a_c += std::max(f_e, 0.0) + d_x_e;
                bnd_E[c_dof] = std::min(f_e, 0.0) - d_x_e;
            }

            // Ouest
            if (i > 1) {
                if (active_mask[mesh.cell_idx(i - 1, j)] != 0) {
                    a_c += std::max(-f_w, 0.0) + d_x_w;
                    rows.push_back(c_dof); cols.push_back(cell_dof(i - 1, j)); vals.push_back(-std::max(f_w, 0.0) - d_x_w);
                }
            } else if (mesh.is_boundary_left) {
                if (bc.left.phi_type == BCType::DIRICHLET) {
                    double d_xb = var_g ? ((*gamma_field)[c_idx] * dy / dx) : d_x_const;
                    a_c += 2.0 * d_xb;
                    rhs[c_dof] += (2.0 * d_xb + f_w) * eval_boundary_scalar(bc.left, yc);
                } else {
                    a_c -= f_w;
                }
            } else if (active_mask[mesh.cell_idx(i - 1, j)] != 0) {
                a_c += std::max(-f_w, 0.0) + d_x_w;
                bnd_W[c_dof] = -std::max(f_w, 0.0) - d_x_w;
            }

            // Nord
            if (j < ny) {
                if (active_mask[mesh.cell_idx(i, j + 1)] != 0) {
                    a_c += std::max(f_n, 0.0) + d_y_n;
                    rows.push_back(c_dof); cols.push_back(cell_dof(i, j + 1)); vals.push_back(std::min(f_n, 0.0) - d_y_n);
                }
            } else if (mesh.is_boundary_top) {
                if (bc.top.phi_type == BCType::DIRICHLET) {
                    double d_yb = var_g ? ((*gamma_field)[c_idx] * dx / dy) : d_y_const;
                    a_c += 2.0 * d_yb;
                    rhs[c_dof] += (2.0 * d_yb - f_n) * eval_boundary_scalar(bc.top, xc);
                } else {
                    a_c += f_n;
                }
            } else if (active_mask[mesh.cell_idx(i, j + 1)] != 0) {
                a_c += std::max(f_n, 0.0) + d_y_n;
                bnd_N[c_dof] = std::min(f_n, 0.0) - d_y_n;
            }

            // Sud
            if (j > 1) {
                if (active_mask[mesh.cell_idx(i, j - 1)] != 0) {
                    a_c += std::max(-f_s, 0.0) + d_y_s;
                    rows.push_back(c_dof); cols.push_back(cell_dof(i, j - 1)); vals.push_back(-std::max(f_s, 0.0) - d_y_s);
                }
            } else if (mesh.is_boundary_bottom) {
                if (bc.bottom.phi_type == BCType::DIRICHLET) {
                    double d_yb = var_g ? ((*gamma_field)[c_idx] * dx / dy) : d_y_const;
                    a_c += 2.0 * d_yb;
                    rhs[c_dof] += (2.0 * d_yb + f_s) * eval_boundary_scalar(bc.bottom, xc);
                } else {
                    a_c -= f_s;
                }
            } else if (active_mask[mesh.cell_idx(i, j - 1)] != 0) {
                a_c += std::max(-f_s, 0.0) + d_y_s;
                bnd_S[c_dof] = -std::max(f_s, 0.0) - d_y_s;
            }

            rows.push_back(c_dof); cols.push_back(c_dof); vals.push_back(a_c);
        }
    }

    CSRMatrix A;
    A.set_from_triplets(n_cells, n_cells, rows, cols, vals);

    const bool need_sync = (mesh.num_procs > 1) ||
                           !mesh.is_boundary_left || !mesh.is_boundary_right ||
                           !mesh.is_boundary_bottom || !mesh.is_boundary_top;
    std::vector<double> x_halo(need_sync ? phi.size() : 0, 0.0);

    auto matvec = [&](const std::vector<double>& x_vec, std::vector<double>& y_vec) {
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
            if (!mesh.is_boundary_left)  y_vec[cell_dof(1, j)]  += bnd_W[cell_dof(1, j)]  * x_halo[mesh.cell_idx(0, j)];
            if (!mesh.is_boundary_right) y_vec[cell_dof(nx, j)] += bnd_E[cell_dof(nx, j)] * x_halo[mesh.cell_idx(nx + 1, j)];
        }
        for (int i = 1; i <= nx; ++i) {
            if (!mesh.is_boundary_bottom) y_vec[cell_dof(i, 1)]  += bnd_S[cell_dof(i, 1)]  * x_halo[mesh.cell_idx(i, 0)];
            if (!mesh.is_boundary_top)    y_vec[cell_dof(i, ny)] += bnd_N[cell_dof(i, ny)] * x_halo[mesh.cell_idx(i, ny + 1)];
        }
    };

    std::vector<double> r = rhs, Ax(n_cells, 0.0);
    matvec(sol, Ax);
    for (int i = 0; i < n_cells; ++i) r[i] -= Ax[i];

    std::vector<double> r0_hat = r, p = r;
    std::vector<double> v(n_cells, 0.0), s(n_cells, 0.0), t(n_cells, 0.0);
    std::vector<double> y_prec(n_cells, 0.0), z_prec(n_cells, 0.0);
    double rho_old = 1.0, alpha = 1.0, omega = 1.0;
    const double res_init = MpiComm::global_norm2(mesh, r, n_cells);
    if (res_init > 1.0e-15) {
        for (int iter = 0; iter < 500; ++iter) {
            double rho_new = MpiComm::global_dot_product(mesh, r0_hat, r, n_cells);
            if (std::abs(rho_new) <= 1.0e-300) break;
            if (iter > 0) {
                if (std::abs(rho_old) <= 1.0e-300 || std::abs(omega) <= 1.0e-300) {
                    r0_hat = r;
                    p = r;
                    rho_new = MpiComm::global_dot_product(mesh, r0_hat, r, n_cells);
                    if (std::abs(rho_new) <= 1.0e-300) break;
                } else {
                    double beta_param = (rho_new / rho_old) * (alpha / omega);
                    for (int i = 0; i < n_cells; ++i) p[i] = r[i] + beta_param * (p[i] - omega * v[i]);
                }
            } else {
                p = r;
            }
            for (int i = 0; i < n_cells; ++i) y_prec[i] = p[i] / A.diag[i];
            matvec(y_prec, v);
            double r0v = MpiComm::global_dot_product(mesh, r0_hat, v, n_cells);
            if (std::abs(r0v) <= 1.0e-300) break;
            alpha = rho_new / r0v;
            for (int i = 0; i < n_cells; ++i) s[i] = r[i] - alpha * v[i];
            if (MpiComm::global_norm2(mesh, s, n_cells) / res_init < 1.0e-13) {
                for (int i = 0; i < n_cells; ++i) sol[i] += alpha * y_prec[i];
                break;
            }
            for (int i = 0; i < n_cells; ++i) z_prec[i] = s[i] / A.diag[i];
            matvec(z_prec, t);
            double tt = MpiComm::global_dot_product(mesh, t, t, n_cells);
            double ts = MpiComm::global_dot_product(mesh, t, s, n_cells);
            omega = (tt > 1.0e-300) ? (ts / tt) : 0.0;
            for (int i = 0; i < n_cells; ++i) {
                sol[i] += alpha * y_prec[i] + omega * z_prec[i];
                r[i] = s[i] - omega * t[i];
            }
            rho_old = rho_new;
            if (MpiComm::global_norm2(mesh, r, n_cells) / res_init < 1.0e-13) break;
        }
    }

    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            const int idx = mesh.cell_idx(i, j);
            phi[idx] = (active_mask[idx] != 0) ? sol[cell_dof(i, j)] : 0.0;
        }
    }
    MpiComm::sync_cell_scalar(mesh, phi);
    apply_scalar_bc_cfg(mesh, bc, phi);
}

void ScalarVsmSolver::step_coupled(const Mesh2D& mesh, const VsmConfig& vsm_cfg,
                                   const ScalarTransportConfig& s_cfg, const DomainBC& bc,
                                   bool enable_two_phase, const FlowFields& fields_n,
                                   const FlowFields& fields_np1, double t_n, double dt,
                                   std::vector<double>& phi,
                                   const TurbulenceConfig* turb_cfg,
                                   CombinedP2GDiagnostics* combined_diag,
                                   const BiofilmConfig* bio_cfg,
                                   bool allow_bio_reaction) {
    std::vector<int> active_mask;
    compute_active_mask(mesh, fields_np1, s_cfg, enable_two_phase, active_mask, bio_cfg);
    const BiofilmConfig* react_bio_cfg = allow_bio_reaction ? bio_cfg : nullptr;

    std::vector<double> gamma_eff;
    const std::vector<double>* gamma_ptr = nullptr;
    const bool turb_on = (turb_cfg && turb_cfg->enabled && !fields_np1.mu_t.empty());
    const bool bio_on = (bio_cfg && bio_cfg->enabled && !fields_np1.B.empty() && !fields_np1.eps_f.empty());
    if (turb_on || bio_on) {
        const double sc_t = turb_cfg ? turb_cfg->Sc_t_phi : 0.7;
        build_effective_diffusivity(mesh, s_cfg.diffusivity, sc_t, fields_np1, turb_cfg, bio_cfg, gamma_eff);
        gamma_ptr = &gamma_eff;
    }

    if (s_cfg.scheme == "EULERIAN_TVD" || s_cfg.scheme == "EULERIAN_UPWIND") {
        solve_eulerian_ade_coupled(mesh, bc, s_cfg, fields_np1, active_mask,
                                   t_n + 0.5 * dt, dt, s_cfg.scheme, phi, gamma_ptr, react_bio_cfg, &fields_np1.B);
        return;
    }

    VsmConfig cfg_use = vsm_cfg;
    cfg_use.enabled = true;
    cfg_use.advection_scheme = (s_cfg.scheme == "VSM_BILINEAR") ? "BILINEAR_RK2" : "CVI_RK2";

    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    const int P = std::max(1, cfg_use.ppdpc);
    const double dx = mesh.dx;
    const double dy = mesh.dy;
    const double wx_def = std::min(0.5 * dx, dx / static_cast<double>(P));
    const double wy_def = std::min(0.5 * dy, dy / static_cast<double>(P));
    const double eps_wall = 1.0e-4;
    const int max_q = std::max(1, cfg_use.max_per_quadrant);

    if (confine_air_particles_to_liquid(mesh, active_mask, fields_np1, enable_two_phase, s_cfg, particles)) {
        migrate_mpi(mesh, bc);
    }

    // 1. Élagage / ré-ensemencement structuré sur cellules actives + injection aux entrées Dirichlet
    std::vector<std::vector<size_t>> cell_lists(static_cast<size_t>(nx * ny));
    for (size_t idx = 0; idx < particles.size(); ++idx) {
        if (!particles[idx].active) continue;
        int ci = std::clamp(particles[idx].cell_i, 1, nx);
        int cj = std::clamp(particles[idx].cell_j, 1, ny);
        cell_lists[static_cast<size_t>((cj - 1) * nx + (ci - 1))].push_back(idx);
    }

    long long ops = 0;
    for (int j = 1; j <= ny; ++j) {
        const double yc = mesh.yc(j);
        for (int i = 1; i <= nx; ++i) {
            const int c_idx = mesh.cell_idx(i, j);
            const auto& list = cell_lists[static_cast<size_t>((j - 1) * nx + (i - 1))];
            if (active_mask[c_idx] == 0) {
                bool in_solid = s_cfg.mask_obstacles && !fields_np1.solid_mask.empty() && (fields_np1.solid_mask[c_idx] != 0);
                if (in_solid) {
                    for (size_t idx : list) particles[idx].active = false;
                }
                continue;
            }

            const bool is_top_clear_cell = (s_cfg.clear_settling_top && j == ny && mesh.is_boundary_top &&
                                            bc.top.phi_type != BCType::DIRICHLET);
            const double xc = mesh.xc(i);
            std::vector<size_t> q_idx[4];
            for (size_t idx : list) {
                const auto& p = particles[idx];
                int q = ((p.x >= xc) ? 1 : 0) + ((p.y >= yc) ? 2 : 0);
                q_idx[q].push_back(idx);
            }

            const double y_lo_merge = (s_cfg.combined_sediment_mode && s_cfg.combined_bed_out && j == 1 && mesh.is_boundary_bottom)
                                          ? (mesh.yv(1) - 0.5 * wy_def)
                                          : mesh.yv(j);

            for (int q = 0; q < 4; ++q) {
                if (static_cast<int>(q_idx[q].size()) > max_q) {
                    std::vector<size_t>& ql = q_idx[q];
                    while (static_cast<int>(ql.size()) > max_q && ql.size() >= 2) {
                        size_t best_a = 0, best_b = 1;
                        double best_d2 = std::numeric_limits<double>::max();
                        for (size_t a = 0; a < ql.size(); ++a) {
                            for (size_t b = a + 1; b < ql.size(); ++b) {
                                double ddx = particles[ql[a]].x - particles[ql[b]].x;
                                double ddy = particles[ql[a]].y - particles[ql[b]].y;
                                double d2 = ddx * ddx + ddy * ddy;
                                if (d2 < best_d2) { best_d2 = d2; best_a = a; best_b = b; }
                            }
                        }
                        auto& pa = particles[ql[best_a]];
                        auto& pb = particles[ql[best_b]];
                        double wa = pa.wx * pa.wy, wb = pb.wx * pb.wy, w_sum = wa + wb;
                        if (w_sum > 1.0e-30) {
                            const double m_sum = wa * pa.phi + wb * pb.phi;
                            if (std::abs(pa.wx - pb.wx) <= 1.0e-12 * dx && w_sum <= pa.wx * dy * (1.0 + 1.0e-12)) {
                                pa.wy = std::min(dy, w_sum / std::max(1.0e-30, pa.wx));
                            } else if (std::abs(pa.wy - pb.wy) <= 1.0e-12 * dy && w_sum <= pa.wy * dx * (1.0 + 1.0e-12)) {
                                pa.wx = std::min(dx, w_sum / std::max(1.0e-30, pa.wy));
                            } else {
                                double scale_xy = std::sqrt(w_sum / std::max(1.0e-30, dx * dy));
                                pa.wx = std::min(dx, dx * scale_xy);
                                pa.wy = std::min(dy, dy * scale_xy);
                                if (pa.wx * pa.wy < w_sum - 1.0e-30) {
                                    if (pa.wx >= dx * (1.0 - 1.0e-12)) pa.wy = std::min(dy, w_sum / std::max(1.0e-30, pa.wx));
                                    else if (pa.wy >= dy * (1.0 - 1.0e-12)) pa.wx = std::min(dx, w_sum / std::max(1.0e-30, pa.wy));
                                }
                            }
                            pa.phi = m_sum / std::max(1.0e-30, pa.wx * pa.wy);
                            pa.x = std::clamp((wa * pa.x + wb * pb.x) / w_sum,
                                              mesh.xv(i) + 0.5 * pa.wx, mesh.xv(i + 1) - 0.5 * pa.wx);
                            if (s_cfg.combined_sediment_mode && !s_cfg.combined_bed_out) {
                                pa.y = std::clamp((wa * pa.y + wb * pb.y) / w_sum,
                                                  mesh.yv(j) + 0.5 * pa.wy, mesh.yv(j + 1) - 0.5 * pa.wy);
                            } else {
                                pa.y = std::clamp((wa * pa.y + wb * pb.y) / w_sum,
                                                  std::max(y_lo_merge, mesh.yv(j)) + ((s_cfg.combined_bed_out && j == 1 && mesh.is_boundary_bottom) ? 0.5 * pa.wy : 0.0),
                                                  mesh.yv(j + 1) - 0.5 * pa.wy);
                            }
                        }
                        pb.active = false;
                        ql.erase(ql.begin() + static_cast<std::ptrdiff_t>(best_b));
                        ops++;
                    }
                } else if (q_idx[q].empty()) {
                    if (s_cfg.combined_sediment_mode && is_top_clear_cell && (q == 2 || q == 3)) {
                        continue;
                    }
                    const double sx = (q & 1) ? +0.25 : -0.25;
                    const double sy = (q & 2) ? +0.25 : -0.25;
                    const double x_new = xc + sx * dx;
                    const double y_new = yc + sy * dy;

                    if (list.size() >= 2) {
                        // Division conservative d'un donneur interne (aucune masse fantôme créée)
                        size_t d_q = 0, d_pos = 0;
                        double max_w = -1.0;
                        for (int qq = 0; qq < 4; ++qq) {
                            if (s_cfg.combined_sediment_mode && !s_cfg.combined_bed_out && j == 1 && mesh.is_boundary_bottom &&
                                (q == 2 || q == 3) && (qq == 0 || qq == 1)) continue;
                            if (q_idx[qq].size() < 2) continue;
                            for (size_t a = 0; a < q_idx[qq].size(); ++a) {
                                double wp_d = particles[q_idx[qq][a]].wx * particles[q_idx[qq][a]].wy;
                                if (wp_d > max_w) { max_w = wp_d; d_q = static_cast<size_t>(qq); d_pos = a; }
                            }
                        }
                        if (max_w > 1.0e-30) {
                            auto& pd = particles[q_idx[d_q][d_pos]];
                            pd.wx *= std::sqrt(0.5);
                            pd.wy *= std::sqrt(0.5);
                            particles.push_back(VsmParticle{x_new, y_new, pd.phi, pd.wx, pd.wy, i, j, true});
                            q_idx[q].push_back(particles.size() - 1);
                            ops++;
                        }
                    }
                }
            }
        }
    }
    particles.erase(std::remove_if(particles.begin(), particles.end(),
                                   [](const VsmParticle& p) { return !p.active; }),
                    particles.end());
    last_reseeding_ops = ops;

    // 2. Advection lagrangienne RK2 centrée (u^n -> u^{n+1})
    advect_rk2(mesh, cfg_use, bc, fields_n, fields_np1, dt, s_cfg.combined_sediment_mode && s_cfg.combined_bed_out);
    if (s_cfg.combined_sediment_mode && s_cfg.combined_bed_out) {
        const bool track_bottom_out = mesh.is_boundary_bottom;
        const int total_cells = mesh.nx_ghost * mesh.ny_ghost;
        std::vector<double> adv_row(static_cast<size_t>(total_cells), 0.0);
        if (track_bottom_out) {
            for (auto& p : particles) {
                if (!p.active) continue;
                const double ymin_p = p.y - 0.5 * p.wy;
                const double ymax_p = p.y + 0.5 * p.wy;
                if (ymin_p < 0.0) {
                    const double d_below = std::min(p.wy, -ymin_p);
                    if (d_below > 0.0 && combined_diag != nullptr) {
                        const double xmin_p = p.x - 0.5 * p.wx, xmax_p = p.x + 0.5 * p.wx;
                        const int i_est = static_cast<int>(std::floor((p.x - mesh.xu(1)) / dx)) + 1;
                        for (int di = -1; di <= 1; ++di) {
                            const int ci = i_est + di;
                            if (ci < 0 || ci > nx + 1) continue;
                            const double ox = std::max(0.0, std::min(xmax_p, mesh.xv(ci + 1)) - std::max(xmin_p, mesh.xv(ci)));
                            if (ox > 0.0) {
                                adv_row[mesh.cell_idx(ci, 1)] += p.phi * d_below * (ox / dx);
                            }
                        }
                    }
                    // Découpe géométrique exacte sur le lit y=0 : aucune queue fantôme conservée sous y<0
                    if (ymax_p <= 1.0e-14 * dy) {
                        p.active = false;
                    } else {
                        p.wy = ymax_p;
                        p.y = 0.5 * ymax_p;
                    }
                }
            }
        }
        if (combined_diag != nullptr) {
            // Échange collectif sur tous les rangs MPI (y compris !is_boundary_bottom) pour éviter tout interblocage
            MpiComm::accumulate_cell_halo(mesh, adv_row);
            if (track_bottom_out) {
                combined_diag->adv_out_bottom.assign(static_cast<size_t>(mesh.nx_ghost), 0.0);
                for (int i = 0; i <= nx + 1; ++i) {
                    combined_diag->adv_out_bottom[static_cast<size_t>(i)] = adv_row[mesh.cell_idx(i, 1)];
                }
            }
        }
    }

    // 2.5 Injection lagrangienne exacte des bandes fluides entrantes sur frontières Dirichlet (u_n > 0)
    for (int j = 1; j <= ny; ++j) {
        const double yc = mesh.yc(j);
        for (int i = 1; i <= nx; ++i) {
            const int c_idx = mesh.cell_idx(i, j);
            if (active_mask[c_idx] == 0) continue;

            if (i == 1 && mesh.is_boundary_left && bc.left.phi_type == BCType::DIRICHLET) {
                const double u_in = 0.5 * (fields_n.u[mesh.u_idx(1, j)] + fields_np1.u[mesh.u_idx(1, j)]);
                if (u_in > 1.0e-14) {
                    const double h_in = std::min(dx, u_in * dt);
                    const int n_rows = std::max(1, static_cast<int>(std::ceil(h_in / wx_def)));
                    const double w_row = h_in / static_cast<double>(n_rows);
                    const double phi_b = eval_boundary_scalar(bc.left, yc);
                    for (int r = 0; r < n_rows; ++r) {
                        const double x_new = mesh.xv(1) + (static_cast<double>(r) + 0.5) * w_row;
                        for (int s = 0; s < P; ++s) {
                            const double y_new = mesh.yv(j) + (static_cast<double>(s) + 0.5) * wy_def;
                            particles.push_back(VsmParticle{x_new, y_new, phi_b, w_row, wy_def, 1, j, true});
                        }
                    }
                }
            }
            if (i == nx && mesh.is_boundary_right && bc.right.phi_type == BCType::DIRICHLET) {
                const double u_in = -0.5 * (fields_n.u[mesh.u_idx(nx + 1, j)] + fields_np1.u[mesh.u_idx(nx + 1, j)]);
                if (u_in > 1.0e-14) {
                    const double h_in = std::min(dx, u_in * dt);
                    const int n_rows = std::max(1, static_cast<int>(std::ceil(h_in / wx_def)));
                    const double w_row = h_in / static_cast<double>(n_rows);
                    const double phi_b = eval_boundary_scalar(bc.right, yc);
                    for (int r = 0; r < n_rows; ++r) {
                        const double x_new = mesh.xv(nx + 1) - (static_cast<double>(r) + 0.5) * w_row;
                        for (int s = 0; s < P; ++s) {
                            const double y_new = mesh.yv(j) + (static_cast<double>(s) + 0.5) * wy_def;
                            particles.push_back(VsmParticle{x_new, y_new, phi_b, w_row, wy_def, nx, j, true});
                        }
                    }
                }
            }
            if (j == 1 && mesh.is_boundary_bottom && bc.bottom.phi_type == BCType::DIRICHLET) {
                const double v_in = 0.5 * (fields_n.v[mesh.v_idx(i, 1)] + fields_np1.v[mesh.v_idx(i, 1)]);
                if (v_in > 1.0e-14) {
                    const double h_in = std::min(dy, v_in * dt);
                    const int n_rows = std::max(1, static_cast<int>(std::ceil(h_in / wy_def)));
                    const double h_row = h_in / static_cast<double>(n_rows);
                    const double phi_b = eval_boundary_scalar(bc.bottom, mesh.xc(i));
                    for (int r = 0; r < n_rows; ++r) {
                        const double y_new = mesh.yv(1) + (static_cast<double>(r) + 0.5) * h_row;
                        for (int s = 0; s < P; ++s) {
                            const double x_new = mesh.xv(i) + (static_cast<double>(s) + 0.5) * wx_def;
                            particles.push_back(VsmParticle{x_new, y_new, phi_b, wx_def, h_row, i, 1, true});
                        }
                    }
                }
            }
            if (j == ny && mesh.is_boundary_top &&
                (bc.top.phi_type == BCType::DIRICHLET || (s_cfg.combined_sediment_mode && s_cfg.clear_settling_top))) {
                const double v_in = -0.5 * (fields_n.v[mesh.v_idx(i, ny + 1)] + fields_np1.v[mesh.v_idx(i, ny + 1)]);
                if (v_in > 1.0e-14) {
                    const double h_in = std::min(dy, v_in * dt);
                    const int n_rows = std::max(1, static_cast<int>(std::ceil(h_in / wy_def)));
                    const double h_row = h_in / static_cast<double>(n_rows);
                    const double phi_b = (bc.top.phi_type == BCType::DIRICHLET) ? eval_boundary_scalar(bc.top, mesh.xc(i)) : 0.0;
                    for (int r = 0; r < n_rows; ++r) {
                        const double y_new = mesh.yv(ny + 1) - (static_cast<double>(r) + 0.5) * h_row;
                        for (int s = 0; s < P; ++s) {
                            const double x_new = mesh.xv(i) + (static_cast<double>(s) + 0.5) * wx_def;
                            particles.push_back(VsmParticle{x_new, y_new, phi_b, wx_def, h_row, i, ny, true});
                        }
                    }
                }
            }
        }
    }

    // 3. Purge éventuelle des particules sortant aux frontières ouvertes NEUMANN avant migration/clamp
    if (s_cfg.drop_outflow_particles) {
        for (auto& p : particles) {
            if (!p.active) continue;
            if (mesh.is_boundary_right && bc.right.type == BCType::NEUMANN && bc.right.phi_type == BCType::NEUMANN && p.x >= mesh.lx) {
                p.active = false;
            } else if (mesh.is_boundary_left && bc.left.type == BCType::NEUMANN && bc.left.phi_type == BCType::NEUMANN && p.x <= 0.0) {
                p.active = false;
            } else if (mesh.is_boundary_top && (bc.top.type == BCType::NEUMANN || bc.top.type == BCType::FREE_SLIP) &&
                       bc.top.phi_type == BCType::NEUMANN && p.y >= mesh.ly) {
                p.active = false;
            }
        }
    }

    migrate_mpi(mesh, bc);

    // 4. Réflexion locale fluide-solide sur obstacles Brinkman + confinement phase eau
    int local_cross_mpi = 0;
    for (auto& p : particles) {
        if (!p.active) continue;
        const int c_idx = mesh.cell_idx(p.cell_i, p.cell_j);
        if (s_cfg.mask_obstacles && !fields_np1.solid_mask.empty() && fields_np1.solid_mask[c_idx] != 0) {
            int best_i = p.cell_i, best_j = p.cell_j;
            double best_dist = std::numeric_limits<double>::max();
            bool found_fluid = false;
            for (int dj = -1; dj <= 1; ++dj) {
                for (int di = -1; di <= 1; ++di) {
                    if (di == 0 && dj == 0) continue;
                    int ni = p.cell_i + di, nj = p.cell_j + dj;
                    if (ni < 0 || ni > nx + 1 || nj < 0 || nj > ny + 1) continue;
                    if (ni == 0 && mesh.is_boundary_left) continue;
                    if (ni == nx + 1 && mesh.is_boundary_right) continue;
                    if (nj == 0 && mesh.is_boundary_bottom) continue;
                    if (nj == ny + 1 && mesh.is_boundary_top) continue;
                    if (fields_np1.solid_mask[mesh.cell_idx(ni, nj)] == 0) {
                        double cx = std::clamp(p.x, mesh.xv(ni) + eps_wall * dx, mesh.xv(ni + 1) - eps_wall * dx);
                        double cy = std::clamp(p.y, mesh.yv(nj) + eps_wall * dy, mesh.yv(nj + 1) - eps_wall * dy);
                        double d2 = (cx - p.x) * (cx - p.x) + (cy - p.y) * (cy - p.y);
                        if (d2 < best_dist) {
                            best_dist = d2;
                            best_i = ni;
                            best_j = nj;
                            found_fluid = true;
                        }
                    }
                }
            }
            if (found_fluid) {
                p.x = std::clamp(p.x, mesh.xv(best_i) + eps_wall * dx, mesh.xv(best_i + 1) - eps_wall * dx);
                p.y = std::clamp(p.y, mesh.yv(best_j) + eps_wall * dy, mesh.yv(best_j + 1) - eps_wall * dy);
                if (best_i >= 1 && best_i <= nx && best_j >= 1 && best_j <= ny) {
                    p.cell_i = best_i;
                    p.cell_j = best_j;
                } else {
                    local_cross_mpi = 1;
                }
            } else {
                p.active = false;
            }
        }
    }
    if (mesh.num_procs > 1) {
        int global_cross = 0;
        MPI_Allreduce(&local_cross_mpi, &global_cross, 1, MPI_INT, MPI_MAX, mesh.comm);
        if (global_cross > 0) migrate_mpi(mesh, bc);
    }
    if (confine_air_particles_to_liquid(mesh, active_mask, fields_np1, enable_two_phase, s_cfg, particles)) {
        migrate_mpi(mesh, bc);
    }
    particles.erase(std::remove_if(particles.begin(), particles.end(),
                                   [](const VsmParticle& p) { return !p.active; }),
                    particles.end());

    // 5. P2G conservative masquée sur cellules actives
    const int total = mesh.nx_ghost * mesh.ny_ghost;
    const double cell_area_ref = dx * dy;
    last_active_mask = active_mask;
    accumulate_p2g_overlaps(mesh, particles, active_mask.data(), false, true, last_num_acc, last_den_acc);

    std::vector<int> cons_mask(static_cast<size_t>(total), 0);
    last_vol_p2g.assign(static_cast<size_t>(total), cell_area_ref);
    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            const int idx = mesh.cell_idx(i, j);
            if (active_mask[idx] == 0) continue;
            const bool is_top_clear_cell = s_cfg.clear_settling_top &&
                (j == ny && mesh.is_boundary_top && bc.top.phi_type != BCType::DIRICHLET);
            const bool is_open_dir =
                (i == 1 && mesh.is_boundary_left && bc.left.phi_type == BCType::DIRICHLET && fields_np1.u[mesh.u_idx(1, j)] > 0.0) ||
                (i == nx && mesh.is_boundary_right && bc.right.phi_type == BCType::DIRICHLET && fields_np1.u[mesh.u_idx(nx + 1, j)] < 0.0) ||
                (j == 1 && mesh.is_boundary_bottom && bc.bottom.phi_type == BCType::DIRICHLET && fields_np1.v[mesh.v_idx(i, 1)] > 0.0) ||
                (j == ny && mesh.is_boundary_top && bc.top.phi_type == BCType::DIRICHLET && fields_np1.v[mesh.v_idx(i, ny + 1)] < 0.0);
            if (is_open_dir) {
                cons_mask[idx] = 0;
                last_vol_p2g[idx] = std::max(cell_area_ref, last_den_acc[idx]);
            } else if (is_top_clear_cell && !s_cfg.combined_sediment_mode) {
                cons_mask[idx] = 0;
                last_vol_p2g[idx] = cell_area_ref;
            } else {
                cons_mask[idx] = 1;
                last_vol_p2g[idx] = cell_area_ref;
            }
        }
    }

    std::vector<double> phi_star;
    finalize_conservative_p2g(mesh, last_num_acc, last_den_acc, phi,
                              active_mask, cons_mask, last_vol_p2g,
                              s_cfg.combined_sediment_mode, -1.0, phi_star);

    apply_scalar_bc_cfg(mesh, bc, phi_star);
    MpiComm::sync_cell_scalar(mesh, phi_star);
    apply_scalar_bc_cfg(mesh, bc, phi_star);

    // 6. Diffusion masquée + sources volumiques Q_phi + FLIP conservatif
    phi = phi_star;
    if (s_cfg.combined_sediment_mode) {
        if (combined_diag != nullptr) {
            combined_diag->num_acc = last_num_acc;
            combined_diag->den_acc = last_den_acc;
        }
        return;
    }
    const double theta = (cfg_use.diffusion_time == "IMPLICIT_EULER") ? 1.0 : 0.5;
    solve_diffusion_coupled(mesh, bc, s_cfg, active_mask, t_n + 0.5 * dt, dt, theta, phi, gamma_ptr, react_bio_cfg, &fields_np1.B);
    apply_conservative_overlap_flip(mesh, particles, active_mask.data(), false, true, true,
                                    last_num_acc, last_den_acc, last_vol_p2g, phi_star, phi);
}

// =============================================================================
// Extensions Palier P3 : Vitesse de chute w_s, Flux au lit & Sédiments
// =============================================================================

double ScalarVsmSolver::compute_settling_velocity(const SedimentConfig& sed_cfg, double s_val) {
    if (sed_cfg.w_s0 <= 0.0) return 0.0;
    if (sed_cfg.settling_model == "RICHARDSON_ZAKI") {
        double s_scale = std::max(1.0e-12, sed_cfg.S_max);
        double frac = std::max(0.0, 1.0 - std::max(0.0, s_val) / s_scale);
        return sed_cfg.w_s0 * std::pow(frac, sed_cfg.rz_exponent);
    }
    return sed_cfg.w_s0;
}

DomainBC ScalarVsmSolver::make_sediment_bc(const DomainBC& bc) {
    DomainBC out = bc;
    auto copy_s = [](BoundaryCondition& b) {
        b.phi_type    = b.S_type;
        b.phi_val     = b.S_val;
        b.phi_profile = b.S_profile;
        b.phi_center  = b.S_center;
        b.phi_width   = b.S_width;
    };
    copy_s(out.left);
    copy_s(out.right);
    copy_s(out.bottom);
    copy_s(out.top);
    return out;
}

ScalarTransportConfig ScalarVsmSolver::to_scalar_transport_config(const SedimentConfig& sed_cfg) {
    ScalarTransportConfig s_cfg;
    s_cfg.enabled                = sed_cfg.enabled;
    s_cfg.field_name             = sed_cfg.field_name;
    s_cfg.scheme                 = sed_cfg.scheme;
    s_cfg.diffusivity            = sed_cfg.diffusivity;
    s_cfg.phase_confined         = sed_cfg.phase_confined;
    s_cfg.water_threshold        = sed_cfg.water_threshold;
    s_cfg.mask_obstacles         = sed_cfg.mask_obstacles;
    s_cfg.drop_outflow_particles = sed_cfg.drop_outflow_particles;
    s_cfg.write_diagnostics      = sed_cfg.write_diagnostics;
    s_cfg.sources                = sed_cfg.sources;
    s_cfg.station_x              = sed_cfg.station_x;
    return s_cfg;
}

void ScalarVsmSolver::solve_vertical_settling_and_bed(const Mesh2D& mesh, const DomainBC& bc_s,
                                                      const SedimentConfig& sed_cfg,
                                                      FlowFields& fields,
                                                      const std::vector<int>& active_mask,
                                                      double gy, double dt,
                                                      std::vector<double>& S,
                                                      const TurbulenceConfig* turb_cfg) {
    if (dt <= 0.0) return;
    if (sed_cfg.w_s0 <= 0.0 && (!sed_cfg.bed_flux_enabled || sed_cfg.M_e <= 0.0)) return;

    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    const double dy = mesh.dy;
    const double sign_g = (gy <= 0.0) ? -1.0 : 1.0;

    // Sous-cyclage CFL vertical explicite sur la vitesse de chute maximale w_s0
    const double cfl_v = (sed_cfg.w_s0 * dt) / dy;
    const int n_sub = std::max(1, static_cast<int>(std::ceil(cfl_v / 0.35)));
    const double dt_sub = dt / static_cast<double>(n_sub);

    std::vector<double> dS_col(ny + 2, 0.0);
    std::vector<double> mpi_flux_bot(nx + 2, 0.0), mpi_flux_top(nx + 2, 0.0);
    for (int sub = 0; sub < n_sub; ++sub) {
        MpiComm::sync_cell_scalar(mesh, S);
        apply_scalar_bc_cfg(mesh, bc_s, S);

        // Calcul bit-identique du flux vertical sur les frontières MPI Sud/Nord
        if (mesh.dims[1] > 1) {
            std::fill(mpi_flux_bot.begin(), mpi_flux_bot.end(), 0.0);
            std::fill(mpi_flux_top.begin(), mpi_flux_top.end(), 0.0);
            if (sign_g < 0.0) {
                if (!mesh.is_boundary_bottom) {
                    for (int i = 1; i <= nx; ++i) {
                        if (active_mask[mesh.cell_idx(i, 0)] == 0 || active_mask[mesh.cell_idx(i, 1)] == 0) continue;
                        double s_dn = S[mesh.cell_idx(i, 0)];
                        double s_up = S[mesh.cell_idx(i, 1)];
                        double v_sed = sign_g * compute_settling_velocity(sed_cfg, std::max(0.0, s_up));
                        double s_uu = (active_mask[mesh.cell_idx(i, 2)] != 0) ? S[mesh.cell_idx(i, 2)] : s_up;
                        double s_face = std::max(0.0, tvd_face_value(s_uu, s_dn, s_up, v_sed));
                        mpi_flux_bot[i] = v_sed * s_face;
                    }
                }
                MPI_Sendrecv(mpi_flux_bot.data(), nx + 2, MPI_DOUBLE, mesh.rank_bottom, 741,
                             mpi_flux_top.data(), nx + 2, MPI_DOUBLE, mesh.rank_top,    741,
                             mesh.comm, MPI_STATUS_IGNORE);
            } else {
                if (!mesh.is_boundary_top) {
                    for (int i = 1; i <= nx; ++i) {
                        if (active_mask[mesh.cell_idx(i, ny)] == 0 || active_mask[mesh.cell_idx(i, ny + 1)] == 0) continue;
                        double s_dn = S[mesh.cell_idx(i, ny)];
                        double s_up = S[mesh.cell_idx(i, ny + 1)];
                        double v_sed = sign_g * compute_settling_velocity(sed_cfg, std::max(0.0, s_dn));
                        double s_uu = (active_mask[mesh.cell_idx(i, ny - 1)] != 0) ? S[mesh.cell_idx(i, ny - 1)] : s_dn;
                        double s_face = std::max(0.0, tvd_face_value(s_uu, s_dn, s_up, v_sed));
                        mpi_flux_top[i] = v_sed * s_face;
                    }
                }
                MPI_Sendrecv(mpi_flux_top.data(), nx + 2, MPI_DOUBLE, mesh.rank_top,    742,
                             mpi_flux_bot.data(), nx + 2, MPI_DOUBLE, mesh.rank_bottom, 742,
                             mesh.comm, MPI_STATUS_IGNORE);
            }
        }

        for (int i = 1; i <= nx; ++i) {
            std::fill(dS_col.begin(), dS_col.end(), 0.0);

            // 1. Flux verticaux conservatifs TVD entre cellules actives adjacentes
            // Pour g_z < 0, v_sed = -w_s <= 0 (chute vers j décroissants).
            for (int j = 2; j <= ny; ++j) {
                const int idx_dn = mesh.cell_idx(i, j - 1);
                const int idx_up = mesh.cell_idx(i, j);
                if (active_mask[idx_dn] == 0 || active_mask[idx_up] == 0) continue;

                const double s_dn = S[idx_dn];
                const double s_up = S[idx_up];
                const double s_donor = (sign_g < 0.0) ? s_up : s_dn;
                const double v_sed = sign_g * compute_settling_velocity(sed_cfg, std::max(0.0, s_donor));

                double s_face = s_donor;
                if (sign_g < 0.0) {
                    double s_uu = (j + 1 <= ny || !mesh.is_boundary_top) ? S[mesh.cell_idx(i, j + 1)] : s_up;
                    if (j + 1 <= ny && active_mask[mesh.cell_idx(i, j + 1)] == 0) s_uu = s_up;
                    s_face = tvd_face_value(s_uu, s_dn, s_up, v_sed);
                } else {
                    double s_uu = (j - 2 >= 1 || !mesh.is_boundary_bottom) ? S[mesh.cell_idx(i, j - 2)] : s_dn;
                    if (j - 2 >= 1 && active_mask[mesh.cell_idx(i, j - 2)] == 0) s_uu = s_dn;
                    s_face = tvd_face_value(s_uu, s_dn, s_up, v_sed);
                }
                s_face = std::max(0.0, s_face);

                const double flux_face = v_sed * s_face; // positif vers +y, négatif vers -y
                dS_col[j - 1] -= (dt_sub / dy) * flux_face;
                dS_col[j]     += (dt_sub / dy) * flux_face;
            }

            // Raccordement flux vertical aux frontières MPI Sud/Nord pour conservation inter-rangs
            if (!mesh.is_boundary_bottom && active_mask[mesh.cell_idx(i, 0)] != 0 && active_mask[mesh.cell_idx(i, 1)] != 0) {
                dS_col[1] += (dt_sub / dy) * mpi_flux_bot[i];
            }
            if (!mesh.is_boundary_top && active_mask[mesh.cell_idx(i, ny)] != 0 && active_mask[mesh.cell_idx(i, ny + 1)] != 0) {
                dS_col[ny] -= (dt_sub / dy) * mpi_flux_top[i];
            }

            // 2. Flux au lit z = 0 et faces supérieures horizontales d'obstacles Brinkman
            if (sed_cfg.bed_flux_enabled) {
                for (int j = 1; j <= ny; ++j) {
                    const int idx = mesh.cell_idx(i, j);
                    if (active_mask[idx] == 0) continue;

                    const bool is_bottom_bed = (j == 1 && mesh.is_boundary_bottom);
                    const bool is_obs_top = (sed_cfg.deposit_on_obstacles && !is_bottom_bed &&
                                             !fields.solid_mask.empty() && fields.solid_mask[mesh.cell_idx(i, j - 1)] != 0);
                    if (!is_bottom_bed && !is_obs_top) continue;

                    const double s_b = std::max(0.0, S[idx]);
                    const double tau_b = compute_bed_shear_stress(mesh, fields, bc_s, turb_cfg, i, j, is_obs_top);

                    const double pd = (sed_cfg.tau_cd <= 0.0) ? 1.0 : std::max(0.0, 1.0 - tau_b / sed_cfg.tau_cd);
                    const double ws_b = compute_settling_velocity(sed_cfg, s_b);
                    double D_b = ws_b * s_b * pd;
                    const double avail_s = std::max(0.0, S[idx] + dS_col[j]);
                    D_b = std::min(D_b, avail_s * dy / dt_sub);

                    double M_cur = is_bottom_bed ? fields.bed_mass[i] : fields.obstacle_bed_mass[idx];
                    double E_b = 0.0;
                    if (sed_cfg.tau_ce > 0.0 && sed_cfg.M_e > 0.0 && tau_b > sed_cfg.tau_ce) {
                        E_b = sed_cfg.M_e * (tau_b / sed_cfg.tau_ce - 1.0);
                        if (!sed_cfg.erodible_infinite_bed) {
                            E_b = std::min(E_b, std::max(0.0, M_cur) / dt_sub);
                        }
                    }

                    dS_col[j] += (dt_sub / dy) * (E_b - D_b);
                    if (is_bottom_bed) {
                        fields.bed_mass[i] = std::max(0.0, fields.bed_mass[i] + dt_sub * (D_b - E_b));
                    } else if (!fields.obstacle_bed_mass.empty()) {
                        fields.obstacle_bed_mass[idx] = std::max(0.0, fields.obstacle_bed_mass[idx] + dt_sub * (D_b - E_b));
                    }
                }
            }

            for (int j = 1; j <= ny; ++j) {
                const int idx = mesh.cell_idx(i, j);
                if (active_mask[idx] != 0) {
                    S[idx] = std::max(0.0, S[idx] + dS_col[j]);
                } else {
                    S[idx] = 0.0;
                }
            }
        }
    }
    MpiComm::sync_cell_scalar(mesh, S);
    apply_scalar_bc_cfg(mesh, bc_s, S);
}

void ScalarVsmSolver::step_sediment(const Mesh2D& mesh, const VsmConfig& vsm_cfg,
                                    const SedimentConfig& sed_cfg, const DomainBC& bc,
                                    bool enable_two_phase, double gy,
                                    const FlowFields& fields_n, FlowFields& fields_np1,
                                    double t_n, double dt, std::vector<double>& S,
                                    const TurbulenceConfig* turb_cfg,
                                    const BiofilmConfig* bio_cfg) {
    const ScalarTransportConfig s_view = to_scalar_transport_config(sed_cfg);
    const DomainBC bc_s = make_sediment_bc(bc);

    std::vector<int> active_mask;
    compute_active_mask(mesh, fields_np1, s_view, enable_two_phase, active_mask, bio_cfg);

    std::vector<double> gamma_eff_S;
    const std::vector<double>* gamma_ptr = nullptr;
    const bool turb_on = (turb_cfg && turb_cfg->enabled && !fields_np1.mu_t.empty());
    const bool bio_on = (bio_cfg && bio_cfg->enabled && !fields_np1.B.empty() && !fields_np1.eps_f.empty());
    if (turb_on || bio_on) {
        const double sc_t = turb_cfg ? turb_cfg->Sc_t_S : 0.7;
        build_effective_diffusivity(mesh, s_view.diffusivity, sc_t, fields_np1, turb_cfg, bio_cfg, gamma_eff_S);
        gamma_ptr = &gamma_eff_S;
    }

    const double theta = (vsm_cfg.diffusion_time == "IMPLICIT_EULER") ? 1.0 : 0.5;
    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;

    if (sed_cfg.scheme == "EULERIAN_TVD" || sed_cfg.scheme == "EULERIAN_UPWIND") {
        redistribute_drying_air_cells(mesh, active_mask, fields_np1, enable_two_phase,
                                      sed_cfg.phase_confined, sed_cfg.mask_obstacles, S);
        ScalarTransportConfig s_adv = s_view;
        s_adv.diffusivity = 0.0;
        s_adv.sources.clear();
        solve_eulerian_ade_coupled(mesh, bc_s, s_adv, fields_np1, active_mask,
                                   t_n + 0.5 * dt, dt, sed_cfg.scheme, S);
        solve_vertical_settling_and_bed(mesh, bc_s, sed_cfg, fields_np1, active_mask, gy, 0.5 * dt, S, turb_cfg);
        solve_diffusion_coupled(mesh, bc_s, s_view, active_mask, t_n + 0.5 * dt, dt, theta, S, gamma_ptr);
        solve_vertical_settling_and_bed(mesh, bc_s, sed_cfg, fields_np1, active_mask, gy, 0.5 * dt, S, turb_cfg);
        redistribute_drying_air_cells(mesh, active_mask, fields_np1, enable_two_phase,
                                      sed_cfg.phase_confined, sed_cfg.mask_obstacles, S);
        MpiComm::sync_cell_scalar(mesh, S);
        apply_scalar_bc_cfg(mesh, bc_s, S);
        return;
    }

    // Schéma hybride VSM-CVI (ou VSM-BILINEAR) avec splitting de Strang vertical pour w_s + flux au lit
    const bool use_combined_cvi = (sed_cfg.settling_splitting == "COMBINED_CVI" &&
                                   sed_cfg.settling_model == "CONSTANT" &&
                                   sed_cfg.w_s0 > 0.0);

    // 1. Advection 2D lagrangienne (vitesse fluide pure, ou effective si COMBINED_CVI sans sédimentation résiduelle)
    ScalarTransportConfig s_adv_vsm = s_view;
    s_adv_vsm.diffusivity = 0.0;
    s_adv_vsm.sources.clear();
    s_adv_vsm.clear_settling_top = (use_combined_cvi && gy <= 0.0);
    s_adv_vsm.combined_sediment_mode = (use_combined_cvi && gy <= 0.0);
    s_adv_vsm.combined_bed_out = (use_combined_cvi && gy <= 0.0);

    CombinedP2GDiagnostics comb_diag;
    if (use_combined_cvi) {
        const double sign_g = (gy <= 0.0) ? -1.0 : 1.0;
        const double v_sed = sign_g * sed_cfg.w_s0;
        FlowFields fn_eff = fields_n;
        FlowFields fnp1_eff = fields_np1;
        const int i_min = mesh.is_boundary_left ? 0 : 1;
        const int i_max = mesh.is_boundary_right ? (nx + 1) : nx;
        const int v_ny = ny + (mesh.is_boundary_top ? 1 : 0);
        for (int j = 1; j <= v_ny; ++j) {
            for (int i = i_min; i <= i_max; ++i) {
                int idx_dn = mesh.cell_idx(i, std::max(0, j - 1));
                int idx_up = mesh.cell_idx(i, std::min(ny + 1, j));
                const bool dn_act = (active_mask[idx_dn] != 0);
                const bool up_act = (active_mask[idx_up] != 0);
                const bool up_solid = (sed_cfg.mask_obstacles && !fields_np1.solid_mask.empty() && fields_np1.solid_mask[idx_up] != 0);
                const bool up_air = (gy <= 0.0 && dn_act && !up_act && !up_solid);
                if ((dn_act && up_act) || up_air) {
                    int vidx = mesh.v_idx(i, j);
                    fn_eff.v[vidx]   += v_sed;
                    fnp1_eff.v[vidx] += v_sed;
                }
            }
        }
        MpiComm::sync_v(mesh, fn_eff.v);
        MpiComm::sync_v(mesh, fnp1_eff.v);
        step_coupled(mesh, vsm_cfg, s_adv_vsm, bc_s, enable_two_phase, fn_eff, fnp1_eff, t_n, dt, S, nullptr, &comb_diag, bio_cfg, false);
    } else {
        step_coupled(mesh, vsm_cfg, s_adv_vsm, bc_s, enable_two_phase, fields_n, fields_np1, t_n, dt, S, nullptr, nullptr, bio_cfg, false);
    }

    // Sauvegarde du champ post-P2G S* pour incrément FLIP final
    std::vector<double> S_star = S;

    // 2. Strang splitting : (w_s + lit) dt/2 -> Diffusion + Sources dt -> (w_s + lit) dt/2
    std::vector<double> half_bed_after;
    if (!use_combined_cvi) {
        solve_vertical_settling_and_bed(mesh, bc_s, sed_cfg, fields_np1, active_mask, gy, 0.5 * dt, S, turb_cfg);
    } else if (gy <= 0.0 && sed_cfg.w_s0 > 0.0) {
        // Flux au lit exact (basé sur adv_out_bottom issu des particules) appliqué symétriquement 1/2 avant et 1/2 après diffusion
        const double dy = mesh.dy;
        half_bed_after.assign(static_cast<size_t>(mesh.nx_ghost * mesh.ny_ghost), 0.0);
        for (int i = 1; i <= nx; ++i) {
            for (int j = 1; j <= ny; ++j) {
                int idx = mesh.cell_idx(i, j);
                if (active_mask[idx] == 0) continue;

                bool is_bottom_bed = (j == 1 && mesh.is_boundary_bottom);
                bool is_obs_top = (sed_cfg.deposit_on_obstacles && !is_bottom_bed &&
                                   !fields_np1.solid_mask.empty() && fields_np1.solid_mask[mesh.cell_idx(i, j - 1)] != 0);
                if (!is_bottom_bed && !is_obs_top) continue;

                if (is_bottom_bed) {
                    const double f_adv_b = (static_cast<size_t>(i) < comb_diag.adv_out_bottom.size())
                                               ? comb_diag.adv_out_bottom[static_cast<size_t>(i)]
                                               : 0.0;
                    if (!sed_cfg.bed_flux_enabled) {
                        const double h_dS = 0.5 * (f_adv_b / dy);
                        S[idx] = std::max(0.0, S[idx] + h_dS);
                        half_bed_after[idx] = h_dS;
                        continue;
                    }
                    const double tau_b = compute_bed_shear_stress(mesh, fields_np1, bc_s, turb_cfg, i, j, false);
                    const double pd = (sed_cfg.tau_cd <= 0.0) ? 1.0 : std::max(0.0, 1.0 - tau_b / sed_cfg.tau_cd);
                    const double dep_mass = (f_adv_b > 0.0) ? (pd * f_adv_b) : 0.0;
                    const double rem_mass = f_adv_b - dep_mass;

                    double E_b = 0.0;
                    if (sed_cfg.tau_ce > 0.0 && sed_cfg.M_e > 0.0 && tau_b > sed_cfg.tau_ce) {
                        E_b = sed_cfg.M_e * (tau_b / sed_cfg.tau_ce - 1.0);
                        if (!sed_cfg.erodible_infinite_bed) {
                            E_b = std::min(E_b, std::max(0.0, fields_np1.bed_mass[i]) / dt);
                        }
                    }
                    const double h_dS = 0.5 * ((rem_mass + dt * E_b) / dy);
                    S[idx] = std::max(0.0, S[idx] + h_dS);
                    half_bed_after[idx] = h_dS;
                    fields_np1.bed_mass[i] = std::max(0.0, fields_np1.bed_mass[i] + dep_mass - dt * E_b);
                } else {
                    if (!sed_cfg.bed_flux_enabled) continue;
                    const double s_b = std::max(0.0, S[idx]);
                    const double tau_b = compute_bed_shear_stress(mesh, fields_np1, bc_s, turb_cfg, i, j, true);
                    const double pd = (sed_cfg.tau_cd <= 0.0) ? 1.0 : std::max(0.0, 1.0 - tau_b / sed_cfg.tau_cd);
                    double D_b = std::min(sed_cfg.w_s0 * s_b * pd, s_b * dy / dt);

                    const double M_cur = fields_np1.obstacle_bed_mass[idx];
                    double E_b = 0.0;
                    if (sed_cfg.tau_ce > 0.0 && sed_cfg.M_e > 0.0 && tau_b > sed_cfg.tau_ce) {
                        E_b = sed_cfg.M_e * (tau_b / sed_cfg.tau_ce - 1.0);
                        if (!sed_cfg.erodible_infinite_bed) {
                            E_b = std::min(E_b, std::max(0.0, M_cur) / dt);
                        }
                    }
                    const double h_dS = 0.5 * ((dt / dy) * (E_b - D_b));
                    S[idx] = std::max(0.0, S[idx] + h_dS);
                    half_bed_after[idx] = h_dS;
                    if (!fields_np1.obstacle_bed_mass.empty()) {
                        fields_np1.obstacle_bed_mass[idx] = std::max(0.0, fields_np1.obstacle_bed_mass[idx] + dt * (D_b - E_b));
                    }
                }
            }
        }
        MpiComm::sync_cell_scalar(mesh, S);
        apply_scalar_bc_cfg(mesh, bc_s, S);
    }

    solve_diffusion_coupled(mesh, bc_s, s_view, active_mask, t_n + 0.5 * dt, dt, theta, S, gamma_ptr);
    if (!use_combined_cvi) {
        solve_vertical_settling_and_bed(mesh, bc_s, sed_cfg, fields_np1, active_mask, gy, 0.5 * dt, S, turb_cfg);
    } else if (!half_bed_after.empty()) {
        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                int idx = mesh.cell_idx(i, j);
                if (active_mask[idx] != 0 && half_bed_after[idx] != 0.0) {
                    S[idx] = std::max(0.0, S[idx] + half_bed_after[idx]);
                }
            }
        }
    } else if (gy > 0.0 && sed_cfg.w_s0 > 0.0) {
        const double dy = mesh.dy;
        for (int i = 1; i <= nx; ++i) {
            for (int j = 1; j <= ny; ++j) {
                int idx = mesh.cell_idx(i, j);
                if (active_mask[idx] == 0) continue;
                bool is_bottom_bed = (j == 1 && mesh.is_boundary_bottom);
                bool is_obs_top = (sed_cfg.deposit_on_obstacles && !is_bottom_bed &&
                                   !fields_np1.solid_mask.empty() && fields_np1.solid_mask[mesh.cell_idx(i, j - 1)] != 0);
                if (!is_bottom_bed && !is_obs_top) continue;
                if (!sed_cfg.bed_flux_enabled) continue;
                const double s_b = std::max(0.0, S[idx]);
                const double tau_b = compute_bed_shear_stress(mesh, fields_np1, bc_s, turb_cfg, i, j, is_obs_top);
                const double pd = (sed_cfg.tau_cd <= 0.0) ? 1.0 : std::max(0.0, 1.0 - tau_b / sed_cfg.tau_cd);
                double D_b = std::min(sed_cfg.w_s0 * s_b * pd, s_b * dy / dt);
                const double M_cur = is_bottom_bed ? fields_np1.bed_mass[i] : fields_np1.obstacle_bed_mass[idx];
                double E_b = 0.0;
                if (sed_cfg.tau_ce > 0.0 && sed_cfg.M_e > 0.0 && tau_b > sed_cfg.tau_ce) {
                    E_b = sed_cfg.M_e * (tau_b / sed_cfg.tau_ce - 1.0);
                    if (!sed_cfg.erodible_infinite_bed) E_b = std::min(E_b, std::max(0.0, M_cur) / dt);
                }
                S[idx] = std::max(0.0, S[idx] + (dt / dy) * (E_b - D_b));
                if (is_bottom_bed) fields_np1.bed_mass[i] = std::max(0.0, fields_np1.bed_mass[i] + dt * (D_b - E_b));
                else if (!fields_np1.obstacle_bed_mass.empty()) fields_np1.obstacle_bed_mass[idx] = std::max(0.0, fields_np1.obstacle_bed_mass[idx] + dt * (D_b - E_b));
            }
        }
    }

    redistribute_drying_air_cells(mesh, active_mask, fields_np1, enable_two_phase,
                                  sed_cfg.phase_confined, sed_cfg.mask_obstacles, S);
    apply_scalar_bc_cfg(mesh, bc_s, S);
    MpiComm::sync_cell_scalar(mesh, S);
    apply_scalar_bc_cfg(mesh, bc_s, S);

    // 3. Mise à jour FLIP conservative et positive par recouvrement exact (COMBINED_CVI et STRANG_VERTICAL)
    if (last_num_acc.size() == S.size() && last_den_acc.size() == S.size() && last_vol_p2g.size() == S.size()) {
        apply_conservative_overlap_flip(mesh, particles, active_mask.data(), false, true,
                                        true, last_num_acc, last_den_acc, last_vol_p2g, S_star, S);
    }
}

void ScalarVsmSolver::apply_eulerian_delta_to_particles(const Mesh2D& mesh, const VsmConfig& vsm_cfg,
                                                      const SedimentConfig& sed_cfg, bool enable_two_phase,
                                                      const FlowFields& fields,
                                                      const std::vector<double>& s_pre,
                                                      const std::vector<double>& s_post,
                                                      const BiofilmConfig* bio_cfg) {
    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    if (s_pre.size() != s_post.size() || s_pre.empty()) return;

    double loc_diff = 0.0;
    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            const int idx = mesh.cell_idx(i, j);
            loc_diff = std::max(loc_diff, std::abs(s_post[idx] - s_pre[idx]));
        }
    }
    if (MpiComm::global_max(mesh, loc_diff) <= 1.0e-15) return;

    const ScalarTransportConfig s_cfg = to_scalar_transport_config(sed_cfg);
    std::vector<int> active_mask;
    compute_active_mask(mesh, fields, s_cfg, enable_two_phase, active_mask, bio_cfg);

    std::vector<double> num_acc, den_acc;
    accumulate_p2g_overlaps(mesh, particles, active_mask.data(), false, true, num_acc, den_acc);
    const double dvol = mesh.dx * mesh.dy;
    std::vector<double> vol_p2g(s_post.size(), dvol);
    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            const int idx = mesh.cell_idx(i, j);
            if (den_acc[idx] > 1.0e-30) vol_p2g[idx] = den_acc[idx];
        }
    }

    apply_conservative_overlap_flip(mesh, particles, active_mask.data(), false, true, true,
                                    num_acc, den_acc, vol_p2g, s_pre, s_post);

    const int P = std::max(1, vsm_cfg.ppdpc);
    const double wx = mesh.dx / static_cast<double>(P);
    const double wy = mesh.dy / static_cast<double>(P);
    for (int j = 1; j <= ny; ++j) {
        const double ymin = mesh.yv(j);
        for (int i = 1; i <= nx; ++i) {
            const int idx = mesh.cell_idx(i, j);
            if (active_mask[idx] == 0) continue;
            if (den_acc[idx] <= 1.0e-30 && s_post[idx] > 1.0e-15) {
                const double xmin = mesh.xv(i);
                for (int py = 0; py < P; ++py) {
                    const double yp = ymin + (static_cast<double>(py) + 0.5) * wy;
                    for (int px = 0; px < P; ++px) {
                        const double xp = xmin + (static_cast<double>(px) + 0.5) * wx;
                        particles.push_back(VsmParticle{xp, yp, s_post[idx], wx, wy, i, j, true});
                    }
                }
            }
        }
    }
}

void exchange_tvd_mpi_face_values(const Mesh2D& mesh, const std::vector<double>& state,
                                  const FlowFields& fields, const int* active_mask,
                                  std::vector<double>& phi_L_pos, std::vector<double>& phi_L_neg,
                                  std::vector<double>& phi_R_pos, std::vector<double>& phi_R_neg,
                                  std::vector<double>& phi_B_pos, std::vector<double>& phi_B_neg,
                                  std::vector<double>& phi_T_pos, std::vector<double>& phi_T_neg) {
    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    auto is_act = [&](int i, int j) {
        return (active_mask == nullptr) || (active_mask[mesh.cell_idx(i, j)] != 0);
    };

    if (mesh.dims[0] > 1) {
        phi_L_pos.assign(static_cast<size_t>(ny + 2), 0.0);
        phi_L_neg.assign(static_cast<size_t>(ny + 2), 0.0);
        phi_R_pos.assign(static_cast<size_t>(ny + 2), 0.0);
        phi_R_neg.assign(static_cast<size_t>(ny + 2), 0.0);

        if (!mesh.is_boundary_right) {
            const int i_uu = std::max(0, nx - 1);
            for (int j = 1; j <= ny; ++j) {
                if (!is_act(nx, j) || !is_act(nx + 1, j)) continue;
                const double u_f = fields.u[mesh.u_idx(nx + 1, j)];
                if (u_f >= 0.0) {
                    phi_R_pos[j] = tvd_face_value(state[mesh.cell_idx(i_uu, j)],
                                                  state[mesh.cell_idx(nx, j)],
                                                  state[mesh.cell_idx(nx + 1, j)], u_f);
                }
            }
        }
        if (!mesh.is_boundary_left) {
            const int i_uu = std::min(nx + 1, 2);
            for (int j = 1; j <= ny; ++j) {
                if (!is_act(0, j) || !is_act(1, j)) continue;
                const double u_f = fields.u[mesh.u_idx(1, j)];
                if (u_f < 0.0) {
                    phi_L_neg[j] = tvd_face_value(state[mesh.cell_idx(i_uu, j)],
                                                  state[mesh.cell_idx(0, j)],
                                                  state[mesh.cell_idx(1, j)], u_f);
                }
            }
        }
        MPI_Sendrecv(phi_R_pos.data(), ny + 2, MPI_DOUBLE, mesh.rank_right, 751,
                     phi_L_pos.data(), ny + 2, MPI_DOUBLE, mesh.rank_left,  751,
                     mesh.comm, MPI_STATUS_IGNORE);
        MPI_Sendrecv(phi_L_neg.data(), ny + 2, MPI_DOUBLE, mesh.rank_left,  752,
                     phi_R_neg.data(), ny + 2, MPI_DOUBLE, mesh.rank_right, 752,
                     mesh.comm, MPI_STATUS_IGNORE);
    }

    if (mesh.dims[1] > 1) {
        phi_B_pos.assign(static_cast<size_t>(nx + 2), 0.0);
        phi_B_neg.assign(static_cast<size_t>(nx + 2), 0.0);
        phi_T_pos.assign(static_cast<size_t>(nx + 2), 0.0);
        phi_T_neg.assign(static_cast<size_t>(nx + 2), 0.0);

        if (!mesh.is_boundary_top) {
            const int j_uu = std::max(0, ny - 1);
            for (int i = 1; i <= nx; ++i) {
                if (!is_act(i, ny) || !is_act(i, ny + 1)) continue;
                const double v_f = fields.v[mesh.v_idx(i, ny + 1)];
                if (v_f >= 0.0) {
                    phi_T_pos[i] = tvd_face_value(state[mesh.cell_idx(i, j_uu)],
                                                  state[mesh.cell_idx(i, ny)],
                                                  state[mesh.cell_idx(i, ny + 1)], v_f);
                }
            }
        }
        if (!mesh.is_boundary_bottom) {
            const int j_uu = std::min(ny + 1, 2);
            for (int i = 1; i <= nx; ++i) {
                if (!is_act(i, 0) || !is_act(i, 1)) continue;
                const double v_f = fields.v[mesh.v_idx(i, 1)];
                if (v_f < 0.0) {
                    phi_B_neg[i] = tvd_face_value(state[mesh.cell_idx(i, j_uu)],
                                                  state[mesh.cell_idx(i, 0)],
                                                  state[mesh.cell_idx(i, 1)], v_f);
                }
            }
        }
        MPI_Sendrecv(phi_T_pos.data(), nx + 2, MPI_DOUBLE, mesh.rank_top,    753,
                     phi_B_pos.data(), nx + 2, MPI_DOUBLE, mesh.rank_bottom, 753,
                     mesh.comm, MPI_STATUS_IGNORE);
        MPI_Sendrecv(phi_B_neg.data(), nx + 2, MPI_DOUBLE, mesh.rank_bottom, 754,
                     phi_T_neg.data(), nx + 2, MPI_DOUBLE, mesh.rank_top,    754,
                     mesh.comm, MPI_STATUS_IGNORE);
    }
}

} // namespace covof
