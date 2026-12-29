#include "covof/InterfaceTracker.hpp"
#include "covof/MpiComm.hpp"
#include "covof/EOS.hpp"
#include <cmath>
#include <algorithm>

namespace covof {
void InterfaceTracker::set_initial_condition(const Mesh2D& mesh, const InitialConditionConfig& ic, FlowFields& fields) {
    // 1. Initialisation des vitesses (par défaut 0 ou imposé)
    std::fill(fields.u.begin(), fields.u.end(), ic.u);
    std::fill(fields.v.begin(), fields.v.end(), ic.v);

    // Déclaration de variable typée
    double eps = 1.5 * std::max(mesh.dx, mesh.dy);

    auto is_inside_body = [&](double px, double py) -> bool {
        if (ic.axis_a > 0.0 && ic.axis_b > 0.0) {
            double rx = (px - ic.center_x) / ic.axis_a;
            double ry = (py - ic.center_y) / ic.axis_b;
            return (rx * rx + ry * ry) <= 1.0;
        }
        return std::hypot(px - ic.center_x, py - ic.center_y) <= ic.radius;
    };

    // Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
    for (int j = 0; j <= mesh.ny_local + 1; ++j) {
        // Déclaration de variable typée
        double y = mesh.yc(j);
        // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
        for (int i = 0; i <= mesh.nx_local + 1; ++i) {
            // Déclaration de variable typée
            double x = mesh.xc(i);
            // Déclaration de variable typée
            int idx = mesh.cell_idx(i, j);

            // Évaluation de la condition de contrôle
            if (ic.type == InitialConditionType::SINGLE_PHASE) {
                // Calcul de la résolution géométrique de cellule
                fields.C[idx] = 1.0;
            // Calcul et assignation numérique
            } else if (ic.type == InitialConditionType::DROPLET) {
                if (vof_cfg.use_markers || (ic.axis_a > 0.0 && ic.axis_b > 0.0)) {
                    double x_min = mesh.xv(i);
                    double y_min = mesh.yv(j);
                    int count_in = 0;
                    const int N_SUB = 16;
                    for (int sj = 0; sj < N_SUB; ++sj) {
                        double ys = y_min + (sj + 0.5) * (mesh.dy / N_SUB);
                        for (int si = 0; si < N_SUB; ++si) {
                            double xs = x_min + (si + 0.5) * (mesh.dx / N_SUB);
                            if (is_inside_body(xs, ys)) {
                                count_in++;
                            }
                        }
                    }
                    fields.C[idx] = static_cast<double>(count_in) / (N_SUB * N_SUB);
                } else {
                    // Déclaration de variable typée
                    double dist = std::sqrt((x - ic.center_x) * (x - ic.center_x) +
                                            (y - ic.center_y) * (y - ic.center_y)) - ic.radius;
                    // Évaluation de la condition de contrôle
                    if (dist < -eps) {
                        // Calcul de la résolution géométrique de cellule
                        fields.C[idx] = 1.0;
                    } else if (dist > eps) {
                        // Calcul de la résolution géométrique de cellule
                        fields.C[idx] = 0.0;
                    } else {
                        // Calcul de la résolution géométrique de cellule
                        fields.C[idx] = 0.5 - dist / (2.0 * eps) - (1.0 / (2.0 * M_PI)) * std::sin(M_PI * dist / eps);
                    }
                }
            // Calcul et assignation numérique
            } else if (ic.type == InitialConditionType::BUBBLE || ic.type == InitialConditionType::CYLINDER) {
                if (vof_cfg.use_markers || ic.type == InitialConditionType::CYLINDER ||
                    vof_cfg.reconstruction_method == "PLIC" || (ic.axis_a > 0.0 && ic.axis_b > 0.0)) {
                    double x_min = mesh.xv(i);
                    double y_min = mesh.yv(j);
                    int count_out = 0;
                    const int N_SUB = 16;
                    for (int sj = 0; sj < N_SUB; ++sj) {
                        double ys = y_min + (sj + 0.5) * (mesh.dy / N_SUB);
                        for (int si = 0; si < N_SUB; ++si) {
                            double xs = x_min + (si + 0.5) * (mesh.dx / N_SUB);
                            if (!is_inside_body(xs, ys)) {
                                count_out++;
                            }
                        }
                    }
                    fields.C[idx] = static_cast<double>(count_out) / (N_SUB * N_SUB);
                } else {
                    double dist = std::sqrt((x - ic.center_x) * (x - ic.center_x) +
                                            (y - ic.center_y) * (y - ic.center_y)) - ic.radius;
                    // Évaluation de la condition de contrôle diffuse standard
                    if (dist < -eps) {
                        fields.C[idx] = 0.0; // Intérieur bulle : fluide 2
                    } else if (dist > eps) {
                        fields.C[idx] = 1.0; // Extérieur : fluide 1 (eau)
                    } else {
                        fields.C[idx] = 0.5 + dist / (2.0 * eps) + (1.0 / (2.0 * M_PI)) * std::sin(M_PI * dist / eps);
                    }
                }
            // Calcul et assignation numérique
            } else if (ic.type == InitialConditionType::DAM_BREAK) {
                if (vof_cfg.use_markers) {
                    double x_min = mesh.xv(i);
                    double y_min = mesh.yv(j);
                    int count_in = 0;
                    const int N_SUB = 16;
                    for (int sj = 0; sj < N_SUB; ++sj) {
                        double ys = y_min + (sj + 0.5) * (mesh.dy / N_SUB);
                        for (int si = 0; si < N_SUB; ++si) {
                            double xs = x_min + (si + 0.5) * (mesh.dx / N_SUB);
                            if (xs >= ic.box_x0 && xs <= ic.box_x1 && ys >= ic.box_y0 && ys <= ic.box_y1) {
                                count_in++;
                            }
                        }
                    }
                    fields.C[idx] = static_cast<double>(count_in) / (N_SUB * N_SUB);
                } else {
                    if (x >= ic.box_x0 && x <= ic.box_x1 && y >= ic.box_y0 && y <= ic.box_y1) {
                        fields.C[idx] = 1.0;
                    } else {
                        fields.C[idx] = 0.0;
                    }
                }
            // Calcul et assignation numérique
            } else if (ic.type == InitialConditionType::SHEAR_LAYER) {
                if (vof_cfg.use_markers) {
                    double x_min = mesh.xv(i);
                    double y_min = mesh.yv(j);
                    int count_in = 0;
                    const int N_SUB = 16;
                    for (int sj = 0; sj < N_SUB; ++sj) {
                        double ys = y_min + (sj + 0.5) * (mesh.dy / N_SUB);
                        for (int si = 0; si < N_SUB; ++si) {
                            double xs = x_min + (si + 0.5) * (mesh.dx / N_SUB);
                            double int_y = ic.center_y + ic.pert_amp * std::sin(2.0 * M_PI * ic.pert_k * xs / mesh.lx);
                            if (ys <= int_y) {
                                count_in++;
                            }
                        }
                    }
                    fields.C[idx] = static_cast<double>(count_in) / (N_SUB * N_SUB);
                } else {
                    // Déclaration de variable typée
                    double int_y = ic.center_y + ic.pert_amp * std::sin(2.0 * M_PI * ic.pert_k * x / mesh.lx);
                    // Calcul de la résolution géométrique de cellule
                    fields.C[idx] = (y <= int_y) ? 1.0 : 0.0;
                }
            // Calcul et assignation numérique pour nappe liquide (Cas 3.2 Fluids 2021)
            } else if (ic.type == InitialConditionType::LIQUID_SHEET) {
                // Déclaration de la position centrale et demi-épaisseur de nappe
                double y_c = (ic.center_y > 0.0) ? ic.center_y : 0.5 * mesh.ly;
                // Calcul de la demi-épaisseur de la nappe liquide
                double half_thick = 0.5 * ic.thickness;
                // Calcul de la distance géométrique par rapport à la surface de la nappe
                double dist = std::abs(y - y_c) - half_thick;
                // Évaluation de l'indicatrice : C = 0 dans le liquide (fluide 2), C = 1 dans le gaz (fluide 1)
                if (dist < -eps) {
                    // Calcul de la résolution géométrique de cellule
                    fields.C[idx] = 0.0;
                // Branche alternative conditionnelle
                } else if (dist > eps) {
                    // Calcul de la résolution géométrique de cellule
                    fields.C[idx] = 1.0;
                // Branche par défaut pour transition continue
                } else {
                    // Calcul de la résolution géométrique de cellule
                    fields.C[idx] = 0.5 + dist / (2.0 * eps) + (1.0 / (2.0 * M_PI)) * std::sin(M_PI * dist / eps);
                }
            // Calcul et assignation numérique pour jet liquide visqueux (Cas 3.3 Fluids 2021)
            } else if (ic.type == InitialConditionType::VISCOUS_JET) {
                // Déclaration du centre et de la demi-largeur de l'injecteur
                double x_c = (ic.center_x > 0.0) ? ic.center_x : 0.5 * mesh.lx;
                // Calcul de la demi-largeur de l'injecteur
                double half_w = (ic.jet_width > 0.0) ? 0.5 * ic.jet_width : 0.04;
                // Déclaration de la hauteur initiale de l'amorce de jet sous la paroi supérieure
                double stub_height = 2.0 * mesh.dy;
                if (vof_cfg.use_markers) {
                    double x_min = mesh.xv(i);
                    double y_min = mesh.yv(j);
                    int count_out = 0;
                    const int N_SUB = 16;
                    for (int sj = 0; sj < N_SUB; ++sj) {
                        double ys = y_min + (sj + 0.5) * (mesh.dy / N_SUB);
                        for (int si = 0; si < N_SUB; ++si) {
                            double xs = x_min + (si + 0.5) * (mesh.dx / N_SUB);
                            if (!(ys >= mesh.ly - stub_height && std::abs(xs - x_c) <= half_w)) {
                                count_out++;
                            }
                        }
                    }
                    fields.C[idx] = static_cast<double>(count_out) / (N_SUB * N_SUB);
                } else {
                    // Évaluation de l'indicatrice : C = 0 dans l'amorce liquide, C = 1 dans la cavité de gaz
                    if (y >= mesh.ly - stub_height && std::abs(x - x_c) <= half_w) {
                        // Calcul de la résolution géométrique de cellule
                        fields.C[idx] = 0.0;
                    } else {
                        // Calcul de la résolution géométrique de cellule
                        fields.C[idx] = 1.0;
                    }
                }
            // Calcul et assignation numérique
            } else if (ic.type == InitialConditionType::VORTEX_SHEAR) {
                if (vof_cfg.use_markers) {
                    double x_min = mesh.xv(i);
                    double y_min = mesh.yv(j);
                    double d_mid = std::hypot(x - ic.center_x, y - ic.center_y);
                    double diag  = 0.5 * std::hypot(mesh.dx, mesh.dy);
                    if (d_mid <= ic.radius - diag) {
                        fields.C[idx] = 1.0;
                    } else if (d_mid >= ic.radius + diag) {
                        fields.C[idx] = 0.0;
                    } else {
                        int count_in = 0;
                        const int N_SUB = 16;
                        for (int sj = 0; sj < N_SUB; ++sj) {
                            double ys = y_min + (sj + 0.5) * (mesh.dy / N_SUB);
                            for (int si = 0; si < N_SUB; ++si) {
                                double xs = x_min + (si + 0.5) * (mesh.dx / N_SUB);
                                if (std::hypot(xs - ic.center_x, ys - ic.center_y) <= ic.radius) {
                                    count_in++;
                                }
                            }
                        }
                        fields.C[idx] = static_cast<double>(count_in) / (N_SUB * N_SUB);
                    }
                } else {
                    // Déclaration de variable typée
                    double dist = std::sqrt((x - ic.center_x) * (x - ic.center_x) +
                                            (y - ic.center_y) * (y - ic.center_y)) - ic.radius;
                    // Évaluation de la condition de contrôle
                    if (dist < -eps) {
                        // Calcul de la résolution géométrique de cellule
                        fields.C[idx] = 1.0;
                    } else if (dist > eps) {
                        // Calcul de la résolution géométrique de cellule
                        fields.C[idx] = 0.0;
                    } else {
                        // Calcul de la résolution géométrique de cellule
                        fields.C[idx] = 0.5 - dist / (2.0 * eps) - (1.0 / (2.0 * M_PI)) * std::sin(M_PI * dist / eps);
                    }
                }
            // Calcul et assignation numérique
            } else if (ic.type == InitialConditionType::RAYLEIGH_TAYLOR) {
                if (vof_cfg.use_markers) {
                    double x_min = mesh.xv(i);
                    double y_min = mesh.yv(j);
                    int count_in = 0;
                    const int N_SUB = 16;
                    for (int sj = 0; sj < N_SUB; ++sj) {
                        double ys = y_min + (sj + 0.5) * (mesh.dy / N_SUB);
                        for (int si = 0; si < N_SUB; ++si) {
                            double xs = x_min + (si + 0.5) * (mesh.dx / N_SUB);
                            double int_y = ic.center_y + ic.pert_amp * std::cos(2.0 * M_PI * ic.pert_k * xs / mesh.lx);
                            if (ys >= int_y) {
                                count_in++;
                            }
                        }
                    }
                    fields.C[idx] = static_cast<double>(count_in) / (N_SUB * N_SUB);
                } else {
                    // Déclaration de variable typée
                    double int_y = ic.center_y + ic.pert_amp * std::cos(2.0 * M_PI * ic.pert_k * x / mesh.lx);
                    // Calcul de la résolution géométrique de cellule
                    fields.C[idx] = (y >= int_y) ? 1.0 : 0.0;
                }
            }
        }
    }

    MpiComm::sync_cell_scalar(mesh, fields.C);
    if (enable_svof_smoothing) {
        smooth_svof_helmholtz(mesh, fields);
    }
    if (enable_diffusion_smoothing) {
        smooth_diffusion(mesh, fields);
    }
    update_physical_properties(mesh, fields, false);
    if (vof_cfg.use_markers) {
        markers.init_from_vof(mesh, vof_cfg, ic, bc, fields);
    }
    compute_curvature_and_CSF(mesh, fields);
}

void InterfaceTracker::smooth_svof_helmholtz(const Mesh2D& mesh, FlowFields& fields) {
    int nx = mesh.nx_local;
    int ny = mesh.ny_local;
    double dx = mesh.dx;
    double dy = mesh.dy;

    if (fields.C_s.size() != fields.C.size()) {
        fields.C_s.assign(fields.C.size(), 0.0);
    }

    double k = (svof_filter_width > 0.0) ? svof_filter_width : 1.0;
    double D = k * dx * dy;
    double wx = D / (dx * dx);
    double wy = D / (dy * dy);

    // Initialisation avec C
    fields.C_s = fields.C;

    // Résolution itérative Gauss-Seidel symétrique du système strictement diagonal dominant
    // (I - D Delta) C_s = C avec flux nul dC_s/dn = 0 sur les frontières (Éq. 4-5 Fluids 2021)
    for (int iter = 0; iter < 25; ++iter) {
        for (int j = 1; j <= ny; ++j) {
            if (mesh.is_boundary_left)  fields.C_s[mesh.cell_idx(0, j)]      = fields.C_s[mesh.cell_idx(1, j)];
            if (mesh.is_boundary_right) fields.C_s[mesh.cell_idx(nx + 1, j)] = fields.C_s[mesh.cell_idx(nx, j)];
        }
        for (int i = 1; i <= nx; ++i) {
            if (mesh.is_boundary_bottom) fields.C_s[mesh.cell_idx(i, 0)]      = fields.C_s[mesh.cell_idx(i, 1)];
            if (mesh.is_boundary_top)    fields.C_s[mesh.cell_idx(i, ny + 1)] = fields.C_s[mesh.cell_idx(i, ny)];
        }
        MpiComm::sync_cell_scalar(mesh, fields.C_s);

        // Balayage avant
        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                int idx = mesh.cell_idx(i, j);
                double a_E = (i == nx && mesh.is_boundary_right) ? 0.0 : wx;
                double a_W = (i == 1  && mesh.is_boundary_left)  ? 0.0 : wx;
                double a_N = (j == ny && mesh.is_boundary_top)   ? 0.0 : wy;
                double a_S = (j == 1  && mesh.is_boundary_bottom) ? 0.0 : wy;
                double a_P = 1.0 + a_E + a_W + a_N + a_S;

                double sum_nb = a_E * fields.C_s[mesh.cell_idx(i + 1, j)] +
                                a_W * fields.C_s[mesh.cell_idx(i - 1, j)] +
                                a_N * fields.C_s[mesh.cell_idx(i, j + 1)] +
                                a_S * fields.C_s[mesh.cell_idx(i, j - 1)];

                fields.C_s[idx] = (fields.C[idx] + sum_nb) / a_P;
            }
        }

        // Balayage arrière pour accélération spectrale symétrique
        for (int j = ny; j >= 1; --j) {
            for (int i = nx; i >= 1; --i) {
                int idx = mesh.cell_idx(i, j);
                double a_E = (i == nx && mesh.is_boundary_right) ? 0.0 : wx;
                double a_W = (i == 1  && mesh.is_boundary_left)  ? 0.0 : wx;
                double a_N = (j == ny && mesh.is_boundary_top)   ? 0.0 : wy;
                double a_S = (j == 1  && mesh.is_boundary_bottom) ? 0.0 : wy;
                double a_P = 1.0 + a_E + a_W + a_N + a_S;

                double sum_nb = a_E * fields.C_s[mesh.cell_idx(i + 1, j)] +
                                a_W * fields.C_s[mesh.cell_idx(i - 1, j)] +
                                a_N * fields.C_s[mesh.cell_idx(i, j + 1)] +
                                a_S * fields.C_s[mesh.cell_idx(i, j - 1)];

                fields.C_s[idx] = (fields.C[idx] + sum_nb) / a_P;
            }
        }
    }

    // Bornage physique strict dans [0, 1]
    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            int idx = mesh.cell_idx(i, j);
            fields.C_s[idx] = std::clamp(fields.C_s[idx], 0.0, 1.0);
        }
    }

    // Synchronisation finale
    for (int j = 1; j <= ny; ++j) {
        if (mesh.is_boundary_left)  fields.C_s[mesh.cell_idx(0, j)]      = fields.C_s[mesh.cell_idx(1, j)];
        if (mesh.is_boundary_right) fields.C_s[mesh.cell_idx(nx + 1, j)] = fields.C_s[mesh.cell_idx(nx, j)];
    }
    for (int i = 1; i <= nx; ++i) {
        if (mesh.is_boundary_bottom) fields.C_s[mesh.cell_idx(i, 0)]      = fields.C_s[mesh.cell_idx(i, 1)];
        if (mesh.is_boundary_top)    fields.C_s[mesh.cell_idx(i, ny + 1)] = fields.C_s[mesh.cell_idx(i, ny)];
    }
    fields.C_s[mesh.cell_idx(0, 0)]           = fields.C_s[mesh.cell_idx(1, 1)];
    fields.C_s[mesh.cell_idx(nx + 1, 0)]      = fields.C_s[mesh.cell_idx(nx, 1)];
    fields.C_s[mesh.cell_idx(0, ny + 1)]      = fields.C_s[mesh.cell_idx(1, ny)];
    fields.C_s[mesh.cell_idx(nx + 1, ny + 1)] = fields.C_s[mesh.cell_idx(nx, ny)];
    MpiComm::sync_cell_scalar(mesh, fields.C_s);
}

namespace {
inline void compute_cell_vel_grad(const Mesh2D& mesh, const FlowFields& fields,
                                  int i, int j, double dx, double dy,
                                  double& g11, double& g22, double& g12, double& g21,
                                  double& s_ij_sq, double& s_mag) {
    g11 = (fields.u[mesh.u_idx(i + 1, j)] - fields.u[mesh.u_idx(i, j)]) / dx;
    g22 = (fields.v[mesh.v_idx(i, j + 1)] - fields.v[mesh.v_idx(i, j)]) / dy;
    double g12_sum = 0.0, g21_sum = 0.0;
    for (int dj = 0; dj <= 1; ++dj) {
        for (int di = 0; di <= 1; ++di) {
            const int in = i + di;
            const int jn = j + dj;
            g12_sum += (fields.u[mesh.u_idx(in, jn)] - fields.u[mesh.u_idx(in, jn - 1)]) / dy;
            g21_sum += (fields.v[mesh.v_idx(in, jn)] - fields.v[mesh.v_idx(in - 1, jn)]) / dx;
        }
    }
    g12 = 0.25 * g12_sum;
    g21 = 0.25 * g21_sum;
    const double s12 = 0.5 * (g12 + g21);
    s_ij_sq = g11 * g11 + g22 * g22 + 2.0 * s12 * s12;
    s_mag = std::sqrt(2.0 * s_ij_sq);
}

inline void sync_and_extrap_cell_mu(const Mesh2D& mesh, std::vector<double>& mu) {
    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    MpiComm::sync_cell_scalar(mesh, mu);
    if (mesh.is_boundary_left)   for (int j = 0; j <= ny + 1; ++j) mu[mesh.cell_idx(0, j)]      = mu[mesh.cell_idx(1, j)];
    if (mesh.is_boundary_right)  for (int j = 0; j <= ny + 1; ++j) mu[mesh.cell_idx(nx + 1, j)] = mu[mesh.cell_idx(nx, j)];
    if (mesh.is_boundary_bottom) for (int i = 0; i <= nx + 1; ++i) mu[mesh.cell_idx(i, 0)]      = mu[mesh.cell_idx(i, 1)];
    if (mesh.is_boundary_top)    for (int i = 0; i <= nx + 1; ++i) mu[mesh.cell_idx(i, ny + 1)] = mu[mesh.cell_idx(i, ny)];
}

inline void compute_harmonic_mu_nodes(const Mesh2D& mesh, FlowFields& fields) {
    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    for (int j = 1; j <= ny + 1; ++j) {
        for (int i = 1; i <= nx + 1; ++i) {
            const double m_SW = fields.mu[mesh.cell_idx(i - 1, j - 1)];
            const double m_SE = fields.mu[mesh.cell_idx(i, j - 1)];
            const double m_NW = fields.mu[mesh.cell_idx(i - 1, j)];
            const double m_NE = fields.mu[mesh.cell_idx(i, j)];
            const int n_idx = mesh.node_idx(i, j);
            if (m_SW <= 1.0e-30 || m_SE <= 1.0e-30 || m_NW <= 1.0e-30 || m_NE <= 1.0e-30) {
                fields.mu_node[n_idx] = 0.25 * (m_SW + m_SE + m_NW + m_NE);
            } else {
                fields.mu_node[n_idx] = 4.0 / (1.0 / m_SW + 1.0 / m_SE + 1.0 / m_NW + 1.0 / m_NE);
            }
        }
    }
}
inline double eval_nvl_mu(double c_val, double mu1, double mu2, const std::string& nvl_mode, bool is_elongation) {
    const double c_cl = std::clamp(c_val, 0.0, 1.0);
    if (nvl_mode == "NVL1") {
        return (c_cl >= 0.5) ? mu1 : mu2;
    }
    if (nvl_mode == "NVL2") {
        return (1.0 - c_cl) * mu2 + c_cl * mu1;
    }
    if (nvl_mode == "NVL4" && is_elongation) {
        return (1.0 - c_cl) * mu2 + c_cl * mu1;
    }
    const double den = c_cl * mu2 + (1.0 - c_cl) * mu1;
    return (mu1 * mu2) / std::max(1.0e-30, den);
}
} // namespace

void InterfaceTracker::compute_tensorial_viscosities(const Mesh2D& mesh, FlowFields& fields) {
    if (viscous_model != "TENSORIAL") return;
    fields.ensure_tensorial_allocated(mesh);

    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    const double lam_rat = has_lambda_ratio ? lambda_ratio : (compressible ? (-2.0 / 3.0) : 0.0);
    const bool has_mut = (turbulence.enabled && !fields.mu_t.empty());
    const bool use_cs = (enable_two_phase && enable_svof_smoothing && !fields.C_s.empty());

    if (enable_two_phase) {
        std::vector<double>& c_src = use_cs ? fields.C_s : fields.C;
        MpiComm::sync_cell_scalar(mesh, c_src);
        if (mesh.is_boundary_left)   for (int j = 0; j <= ny + 1; ++j) c_src[mesh.cell_idx(0, j)]      = c_src[mesh.cell_idx(1, j)];
        if (mesh.is_boundary_right)  for (int j = 0; j <= ny + 1; ++j) c_src[mesh.cell_idx(nx + 1, j)] = c_src[mesh.cell_idx(nx, j)];
        if (mesh.is_boundary_bottom) for (int i = 0; i <= nx + 1; ++i) c_src[mesh.cell_idx(i, 0)]      = c_src[mesh.cell_idx(i, 1)];
        if (mesh.is_boundary_top)    for (int i = 0; i <= nx + 1; ++i) c_src[mesh.cell_idx(i, ny + 1)] = c_src[mesh.cell_idx(i, ny)];
        if (mesh.is_boundary_left && mesh.is_boundary_bottom)  c_src[mesh.cell_idx(0, 0)]           = c_src[mesh.cell_idx(1, 1)];
        if (mesh.is_boundary_right && mesh.is_boundary_bottom) c_src[mesh.cell_idx(nx + 1, 0)]      = c_src[mesh.cell_idx(nx, 1)];
        if (mesh.is_boundary_left && mesh.is_boundary_top)     c_src[mesh.cell_idx(0, ny + 1)]      = c_src[mesh.cell_idx(1, ny)];
        if (mesh.is_boundary_right && mesh.is_boundary_top)    c_src[mesh.cell_idx(nx + 1, ny + 1)] = c_src[mesh.cell_idx(nx, ny)];

        for (int j = 0; j <= ny + 1; ++j) {
            for (int i = 0; i <= nx + 1; ++i) {
                const int idx = mesh.cell_idx(i, j);
                const double mt = has_mut ? fields.mu_t[idx] : 0.0;
                const double mu_c = eval_nvl_mu(c_src[idx], fluid1.mu, fluid2.mu, tensorial_nvl, true) + mt;
                fields.kappa_v[idx]  = kappa_ratio * mu_c;
                fields.lambda_v[idx] = lam_rat * mu_c;
            }
        }
        for (int j = 1; j <= ny + 1; ++j) {
            for (int i = 1; i <= nx + 1; ++i) {
                const double c_mu = 0.25 * (c_src[mesh.cell_idx(i - 1, j - 1)] +
                                            c_src[mesh.cell_idx(i,     j - 1)] +
                                            c_src[mesh.cell_idx(i - 1, j)] +
                                            c_src[mesh.cell_idx(i,     j)]);
                const int n_idx = mesh.node_idx(i, j);
                const double mt_nd = (has_mut && !fields.mu_t_node.empty()) ? fields.mu_t_node[n_idx] : 0.0;
                const double mu_e = eval_nvl_mu(c_mu, fluid1.mu, fluid2.mu, tensorial_nvl, false) + mt_nd;
                fields.zeta_node[n_idx] = zeta_ratio * mu_e;
                fields.eta_node[n_idx]  = eta_ratio  * mu_e;
            }
        }
    } else {
        for (size_t k = 0; k < fields.mu.size(); ++k) {
            fields.kappa_v[k]  = kappa_ratio * fields.mu[k];
            fields.lambda_v[k] = lam_rat     * fields.mu[k];
        }
        for (size_t k = 0; k < fields.mu_node.size(); ++k) {
            fields.zeta_node[k] = zeta_ratio * fields.mu_node[k];
            fields.eta_node[k]  = eta_ratio  * fields.mu_node[k];
        }
    }
}

void InterfaceTracker::update_physical_properties(const Mesh2D& mesh, FlowFields& fields, bool skip_rho_update) {
    // Déclaration de variable typée
    int nx = mesh.nx_local;
    // Déclaration de variable typée
    int ny = mesh.ny_local;

    const bool has_phys_rheo = (viscosity_model == "HERSCHEL_BULKLEY" || viscosity_model == "CARREAU_YASUDA");
    const bool has_bio_rheo  = (biofilm.enabled && biofilm.rheology_model != "NONE" && !fields.B.empty());
    if (has_phys_rheo || has_bio_rheo) {
        MpiComm::sync_u(mesh, fields.u);
        MpiComm::sync_v(mesh, fields.v);
        MpiComm::apply_boundary_conditions(mesh, bc, fields, false);
        if (has_bio_rheo) MpiComm::sync_cell_scalar(mesh, fields.B);
    }
    const double dx = mesh.dx;
    const double dy = mesh.dy;
    const double b_max_ref = std::max(1.0e-12, biofilm.rho_bio * std::max(0.0, 1.0 - biofilm.eps_min));
    auto eval_fluid_rheo = [&](int i, int j, double base_mu) -> double {
        const int ii = std::clamp(i, 1, nx);
        const int jj = std::clamp(j, 1, ny);
        double g11 = 0.0, g22 = 0.0, g12 = 0.0, g21 = 0.0, s_ij_sq = 0.0, s_mag = 0.0;
        if (has_phys_rheo || has_bio_rheo) {
            compute_cell_vel_grad(mesh, fields, ii, jj, dx, dy, g11, g22, g12, g21, s_ij_sq, s_mag);
        }
        double mu_val = base_mu;
        if (viscosity_model == "HERSCHEL_BULKLEY") {
            mu_val = eval_herschel_bulkley_mu(s_mag, hb_K, hb_n, hb_tau_y, hb_m_reg, hb_gamma_min, hb_mu_max);
        } else if (viscosity_model == "CARREAU_YASUDA") {
            mu_val = eval_carreau_yasuda_mu(s_mag, cy_mu0, cy_mu_inf, cy_lambda, cy_n, cy_a);
        }
        if (has_bio_rheo) {
            const double b_v = fields.B[mesh.cell_idx(ii, jj)];
            if (b_v > 1.0e-15) {
                const double omega_b = std::clamp(b_v / b_max_ref, 0.0, 1.0);
                double mu_eps = mu_val;
                if (biofilm.rheology_model == "HERSCHEL_BULKLEY") {
                    mu_eps = eval_herschel_bulkley_mu(s_mag, biofilm.eps_hb_K, biofilm.eps_hb_n, biofilm.eps_hb_tau_y,
                                                      biofilm.eps_hb_m_reg, biofilm.eps_hb_gamma_min, biofilm.eps_hb_mu_max);
                } else if (biofilm.rheology_model == "CARREAU_YASUDA") {
                    mu_eps = eval_carreau_yasuda_mu(s_mag, biofilm.eps_cy_mu0, biofilm.eps_cy_mu_inf,
                                                    biofilm.eps_cy_lambda, biofilm.eps_cy_n, biofilm.eps_cy_a);
                }
                mu_val = (1.0 - omega_b) * mu_val + omega_b * mu_eps;
            }
        }
        return mu_val;
    };

    // Pour un écoulement monophasique, propriétés uniformes (ou EOS / mélange sédimentaire FULL_DENSITY)
    if (!enable_two_phase) {
        if (!compressible) {
            if (sediment.enabled && sediment.buoyancy_mode == "FULL_DENSITY" && !fields.S.empty()) {
                double b_s = (sediment.beta_s >= 0.0)
                                 ? sediment.beta_s
                                 : ((fluid1.rho > 0.0) ? (sediment.rho_s - fluid1.rho) / fluid1.rho : 0.0);
                for (int j = 0; j <= ny + 1; ++j) {
                    for (int i = 0; i <= nx + 1; ++i) {
                        int idx = mesh.cell_idx(i, j);
                        fields.rho[idx] = fluid1.rho * (1.0 + b_s * std::max(0.0, fields.S[idx]));
                    }
                }
                MpiComm::sync_cell_scalar(mesh, fields.rho);
                if (mesh.is_boundary_left)  for (int j = 0; j <= ny + 1; ++j) fields.rho[mesh.cell_idx(0, j)]      = fields.rho[mesh.cell_idx(1, j)];
                if (mesh.is_boundary_right) for (int j = 0; j <= ny + 1; ++j) fields.rho[mesh.cell_idx(nx + 1, j)] = fields.rho[mesh.cell_idx(nx, j)];
                if (mesh.is_boundary_bottom)for (int i = 0; i <= nx + 1; ++i) fields.rho[mesh.cell_idx(i, 0)]      = fields.rho[mesh.cell_idx(i, 1)];
                if (mesh.is_boundary_top)   for (int i = 0; i <= nx + 1; ++i) fields.rho[mesh.cell_idx(i, ny + 1)] = fields.rho[mesh.cell_idx(i, ny)];
                for (int j = 1; j <= ny; ++j) {
                    for (int i = 1; i <= nx + 1; ++i) {
                        fields.rho_u[mesh.u_idx(i, j)] = 0.5 * (fields.rho[mesh.cell_idx(i - 1, j)] + fields.rho[mesh.cell_idx(i, j)]);
                    }
                }
                for (int j = 1; j <= ny + 1; ++j) {
                    for (int i = 1; i <= nx; ++i) {
                        fields.rho_v[mesh.v_idx(i, j)] = 0.5 * (fields.rho[mesh.cell_idx(i, j - 1)] + fields.rho[mesh.cell_idx(i, j)]);
                    }
                }
            } else {
                std::fill(fields.rho.begin(), fields.rho.end(), fluid1.rho);
                std::fill(fields.rho_u.begin(), fields.rho_u.end(), fluid1.rho);
                std::fill(fields.rho_v.begin(), fields.rho_v.end(), fluid1.rho);
            }
        } else {
            EOS::Type eos1 = EOS::parse_type(fluid1.eos);
            for (int j = 0; j <= ny + 1; ++j) {
                for (int i = 0; i <= nx + 1; ++i) {
                    int idx = mesh.cell_idx(i, j);
                    double p_val = (fields.p.size() > (size_t)idx) ? fields.p[idx] : 1.01325e5;
                    double T_val = (fields.T.size() > (size_t)idx) ? fields.T[idx] : 300.0;
                    if (!skip_rho_update) {
                        fields.rho[idx] = EOS::compute_density(eos1, fluid1, p_val, T_val);
                    }
                    if (fields.chi_T.size() > (size_t)idx) {
                        fields.chi_T[idx] = EOS::compute_chi_T(eos1, fluid1, p_val, T_val, fields.rho[idx]);
                    }
                }
            }
            MpiComm::sync_cell_scalar(mesh, fields.rho);
            if (!fields.chi_T.empty()) MpiComm::sync_cell_scalar(mesh, fields.chi_T);
            if (mesh.is_boundary_left) {
                for (int j = 0; j <= ny + 1; ++j) {
                    fields.rho[mesh.cell_idx(0, j)] = fields.rho[mesh.cell_idx(1, j)];
                    if (!fields.chi_T.empty()) fields.chi_T[mesh.cell_idx(0, j)] = fields.chi_T[mesh.cell_idx(1, j)];
                }
            }
            if (mesh.is_boundary_right) {
                for (int j = 0; j <= ny + 1; ++j) {
                    fields.rho[mesh.cell_idx(nx + 1, j)] = fields.rho[mesh.cell_idx(nx, j)];
                    if (!fields.chi_T.empty()) fields.chi_T[mesh.cell_idx(nx + 1, j)] = fields.chi_T[mesh.cell_idx(nx, j)];
                }
            }
            if (mesh.is_boundary_bottom) {
                for (int i = 0; i <= nx + 1; ++i) {
                    fields.rho[mesh.cell_idx(i, 0)] = fields.rho[mesh.cell_idx(i, 1)];
                    if (!fields.chi_T.empty()) fields.chi_T[mesh.cell_idx(i, 0)] = fields.chi_T[mesh.cell_idx(i, 1)];
                }
            }
            if (mesh.is_boundary_top) {
                for (int i = 0; i <= nx + 1; ++i) {
                    fields.rho[mesh.cell_idx(i, ny + 1)] = fields.rho[mesh.cell_idx(i, ny)];
                    if (!fields.chi_T.empty()) fields.chi_T[mesh.cell_idx(i, ny + 1)] = fields.chi_T[mesh.cell_idx(i, ny)];
                }
            }
            for (int j = 1; j <= ny; ++j) {
                for (int i = 1; i <= nx + 1; ++i) {
                    fields.rho_u[mesh.u_idx(i, j)] = 0.5 * (fields.rho[mesh.cell_idx(i - 1, j)] + fields.rho[mesh.cell_idx(i, j)]);
                }
            }
            for (int j = 1; j <= ny + 1; ++j) {
                for (int i = 1; i <= nx; ++i) {
                    fields.rho_v[mesh.v_idx(i, j)] = 0.5 * (fields.rho[mesh.cell_idx(i, j - 1)] + fields.rho[mesh.cell_idx(i, j)]);
                }
            }
        }
        // Viscosité de base (Exponentielle / Asymptotique / Constante)
        if (viscosity_model == "EXPONENTIAL") {
            // Loi de viscosité exponentielle : mu(z) = mu0 * exp(a * (z/e)^2) avec z = y - e
            for (int j = 0; j <= ny + 1; ++j) {
                double y = mesh.yc(j);
                double z = y - visc_e;
                double z_ratio = z / visc_e;
                double mu_val = visc_mu0 * std::exp(visc_a * z_ratio * z_ratio);
                for (int i = 0; i <= nx + 1; ++i) {
                    fields.mu[mesh.cell_idx(i, j)] = mu_val;
                }
            }
            for (int j = 0; j <= ny + 1; ++j) {
                double y = mesh.yv(j);
                double z = y - visc_e;
                double z_ratio = z / visc_e;
                double mu_node_val = visc_mu0 * std::exp(visc_a * z_ratio * z_ratio);
                for (int i = 0; i <= nx + 1; ++i) {
                    fields.mu_node[mesh.node_idx(i, j)] = mu_node_val;
                }
            }
        } else if (viscosity_model == "ASYMMETRIC_EXPONENTIAL") {
            for (int j = 0; j <= ny + 1; ++j) {
                double y = mesh.yc(j);
                double z = y - visc_e;
                double mu_val = visc_mu0 * std::exp(-visc_a * z / visc_e);
                for (int i = 0; i <= nx + 1; ++i) {
                    fields.mu[mesh.cell_idx(i, j)] = mu_val;
                }
            }
            for (int j = 0; j <= ny + 1; ++j) {
                double y = mesh.yv(j);
                double z = y - visc_e;
                double mu_node_val = visc_mu0 * std::exp(-visc_a * z / visc_e);
                for (int i = 0; i <= nx + 1; ++i) {
                    fields.mu_node[mesh.node_idx(i, j)] = mu_node_val;
                }
            }
        } else if (has_phys_rheo || has_bio_rheo) {
            for (int j = 1; j <= ny; ++j) {
                for (int i = 1; i <= nx; ++i) {
                    fields.mu[mesh.cell_idx(i, j)] = eval_fluid_rheo(i, j, fluid1.mu);
                }
            }
            sync_and_extrap_cell_mu(mesh, fields.mu);
            compute_harmonic_mu_nodes(mesh, fields);
        } else {
            std::fill(fields.mu.begin(), fields.mu.end(), fluid1.mu);
            std::fill(fields.mu_node.begin(), fields.mu_node.end(), fluid1.mu);
        }

        // Facteur multiplicatif rhéologique sédimentaire de Krieger-Dougherty (cumulable)
        if (sediment.enabled && sediment.viscosity_model == "KRIEGER_DOUGHERTY" && !fields.S.empty()) {
            double smax = std::max(1.0e-6, sediment.S_max);
            for (int j = 0; j <= ny + 1; ++j) {
                for (int i = 0; i <= nx + 1; ++i) {
                    int idx = mesh.cell_idx(i, j);
                    double s_loc = std::min(std::max(0.0, fields.S[idx]), 0.95 * smax);
                    double kd_fac = std::pow(std::max(0.05, 1.0 - s_loc / smax), -2.5 * smax);
                    fields.mu[idx] *= kd_fac;
                }
            }
            sync_and_extrap_cell_mu(mesh, fields.mu);
            compute_harmonic_mu_nodes(mesh, fields);
        }
        // Contribution turbulente LES mu_eff = mu_lam + mu_t (Palier P4)
        if (turbulence.enabled && !fields.mu_t.empty()) {
            for (size_t k = 0; k < fields.mu.size(); ++k) {
                fields.mu[k] += fields.mu_t[k];
            }
            compute_harmonic_mu_nodes(mesh, fields);
        }
        compute_tensorial_viscosities(mesh, fields);
        // Retour de fonction
        return;
    }

    // Choix du champ couleur : lissé si SVOF activé, sinon standard C
    const std::vector<double>& c_src = (enable_svof_smoothing && !fields.C_s.empty()) ? fields.C_s : fields.C;

    // Synchronisation MPI et bords physiques de C (sans écraser les halos MPI inter-processus)
    if (mesh.is_boundary_left) {
        for (int j = 1; j <= ny; ++j) {
            if (bc.left.water_height >= 0.0) {
                double y0 = mesh.yv(j);
                fields.C[mesh.cell_idx(0, j)] = std::clamp((bc.left.water_height - y0) / mesh.dy, 0.0, 1.0);
            } else {
                fields.C[mesh.cell_idx(0, j)] = fields.C[mesh.cell_idx(1, j)];
            }
        }
    }
    if (mesh.is_boundary_right) {
        for (int j = 1; j <= ny; ++j) fields.C[mesh.cell_idx(nx + 1, j)] = fields.C[mesh.cell_idx(nx, j)];
    }
    if (mesh.is_boundary_bottom) {
        for (int i = 1; i <= nx; ++i) {
            if (bc.bottom.profile == "JET_INLET") {
                double xc_b = (bc.bottom.jet_center > 0.0) ? bc.bottom.jet_center : 0.5 * mesh.lx;
                double hw_b = (bc.bottom.jet_width > 0.0) ? 0.5 * bc.bottom.jet_width : 0.04;
                fields.C[mesh.cell_idx(i, 0)] = (std::abs(mesh.xc(i) - xc_b) <= hw_b) ? 1.0 : fields.C[mesh.cell_idx(i, 1)];
            } else {
                fields.C[mesh.cell_idx(i, 0)] = fields.C[mesh.cell_idx(i, 1)];
            }
        }
    }
    if (mesh.is_boundary_top) {
        if (bc.top.profile == "JET_INLET") {
            double xc = (bc.top.jet_center > 0.0) ? bc.top.jet_center : 0.5 * mesh.lx;
            double half_w = (bc.top.jet_width > 0.0) ? 0.5 * bc.top.jet_width : 0.04;
            for (int i = 1; i <= nx; ++i) {
                double x_c = mesh.xc(i);
                fields.C[mesh.cell_idx(i, ny + 1)] = (std::abs(x_c - xc) <= half_w) ? 0.0 : 1.0;
            }
        } else {
            for (int i = 1; i <= nx; ++i) fields.C[mesh.cell_idx(i, ny + 1)] = fields.C[mesh.cell_idx(i, ny)];
        }
    }
    MpiComm::sync_cell_scalar(mesh, fields.C);
    if (mesh.is_boundary_left && bc.left.water_height < 0.0) {
        for (int j = 0; j <= ny + 1; ++j) fields.C[mesh.cell_idx(0, j)] = fields.C[mesh.cell_idx(1, j)];
    }
    if (mesh.is_boundary_right) {
        for (int j = 0; j <= ny + 1; ++j) fields.C[mesh.cell_idx(nx + 1, j)] = fields.C[mesh.cell_idx(nx, j)];
    }
    if (mesh.is_boundary_bottom && bc.bottom.profile != "JET_INLET") {
        for (int i = 0; i <= nx + 1; ++i) fields.C[mesh.cell_idx(i, 0)] = fields.C[mesh.cell_idx(i, 1)];
    }
    if (mesh.is_boundary_top && bc.top.profile != "JET_INLET") {
        for (int i = 0; i <= nx + 1; ++i) fields.C[mesh.cell_idx(i, ny + 1)] = fields.C[mesh.cell_idx(i, ny)];
    }

    // 1. Masse volumique et viscosité au centre des cellules
    const bool use_sed_rho = (sediment.enabled && sediment.buoyancy_mode == "FULL_DENSITY" && !fields.S.empty());
    const bool use_sed_mu  = (sediment.enabled && sediment.viscosity_model == "KRIEGER_DOUGHERTY" && !fields.S.empty());
    const double b_s_mix   = (sediment.beta_s >= 0.0)
                                 ? sediment.beta_s
                                 : ((fluid1.rho > 0.0) ? (sediment.rho_s - fluid1.rho) / fluid1.rho : 0.0);
    const double smax_mix  = std::max(1.0e-6, sediment.S_max);
    for (int j = 0; j <= ny + 1; ++j) {
        // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
        for (int i = 0; i <= nx + 1; ++i) {
            // Déclaration de variable typée
            int idx = mesh.cell_idx(i, j);
            // Déclaration de variable typée
            double c = std::clamp(c_src[idx], 0.0, 1.0);
            double rho1_eff = use_sed_rho ? (fluid1.rho * (1.0 + b_s_mix * std::max(0.0, fields.S[idx]))) : fluid1.rho;
            double mu1_eff  = (has_phys_rheo || has_bio_rheo) ? eval_fluid_rheo(i, j, fluid1.mu) : fluid1.mu;
            if (use_sed_mu) {
                double s_loc = std::min(std::max(0.0, fields.S[idx]), 0.95 * smax_mix);
                mu1_eff *= std::pow(std::max(0.05, 1.0 - s_loc / smax_mix), -2.5 * smax_mix);
            }
            if (!compressible) {
                fields.rho[idx] = c * rho1_eff + (1.0 - c) * fluid2.rho;
            } else {
                double p_val = (fields.p.size() > (size_t)idx) ? fields.p[idx] : 1.01325e5;
                double T_val = (fields.T.size() > (size_t)idx) ? fields.T[idx] : 300.0;
                double rho1 = EOS::compute_density(EOS::parse_type(fluid1.eos), fluid1, p_val, T_val);
                double rho2 = EOS::compute_density(EOS::parse_type(fluid2.eos), fluid2, p_val, T_val);
                if (!skip_rho_update) {
                    fields.rho[idx] = c * rho1 + (1.0 - c) * rho2;
                }
                double chi1 = EOS::compute_chi_T(EOS::parse_type(fluid1.eos), fluid1, p_val, T_val, rho1);
                double chi2 = EOS::compute_chi_T(EOS::parse_type(fluid2.eos), fluid2, p_val, T_val, rho2);
                if (fields.chi_T.size() > (size_t)idx) {
                    fields.chi_T[idx] = c * chi1 + (1.0 - c) * chi2;
                }
            }
            fields.mu[idx]  = c * mu1_eff + (1.0 - c) * fluid2.mu;
            if (turbulence.enabled && !fields.mu_t.empty()) {
                fields.mu[idx] += fields.mu_t[idx];
            }
        }
    }

    MpiComm::sync_cell_scalar(mesh, fields.rho);
    MpiComm::sync_cell_scalar(mesh, fields.mu);
    if (compressible && !fields.chi_T.empty()) {
        MpiComm::sync_cell_scalar(mesh, fields.chi_T);
    }
    if (mesh.is_boundary_left) {
        for (int j = 0; j <= ny + 1; ++j) {
            fields.mu[mesh.cell_idx(0, j)]  = fields.mu[mesh.cell_idx(1, j)];
            fields.rho[mesh.cell_idx(0, j)] = fields.rho[mesh.cell_idx(1, j)];
        }
    }
    if (mesh.is_boundary_right) {
        for (int j = 0; j <= ny + 1; ++j) {
            fields.mu[mesh.cell_idx(nx + 1, j)]  = fields.mu[mesh.cell_idx(nx, j)];
            fields.rho[mesh.cell_idx(nx + 1, j)] = fields.rho[mesh.cell_idx(nx, j)];
        }
    }
    if (mesh.is_boundary_bottom) {
        for (int i = 0; i <= nx + 1; ++i) {
            fields.mu[mesh.cell_idx(i, 0)]  = fields.mu[mesh.cell_idx(i, 1)];
            fields.rho[mesh.cell_idx(i, 0)] = fields.rho[mesh.cell_idx(i, 1)];
        }
    }
    if (mesh.is_boundary_top) {
        for (int i = 0; i <= nx + 1; ++i) {
            fields.mu[mesh.cell_idx(i, ny + 1)]  = fields.mu[mesh.cell_idx(i, ny)];
            fields.rho[mesh.cell_idx(i, ny + 1)] = fields.rho[mesh.cell_idx(i, ny)];
        }
    }

    // 2. Masse volumique sur les faces u
    for (int j = 1; j <= ny; ++j) {
        // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
        for (int i = 1; i <= nx + 1; ++i) {
            // Déclaration de variable typée
            int idx_u = mesh.u_idx(i, j);
            // Calcul de la résolution géométrique de cellule
            fields.rho_u[idx_u] = 0.5 * (fields.rho[mesh.cell_idx(i - 1, j)] + fields.rho[mesh.cell_idx(i, j)]);
        }
    }

    // 3. Masse volumique sur les faces v
    for (int j = 1; j <= ny + 1; ++j) {
        // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
        for (int i = 1; i <= nx; ++i) {
            // Déclaration de variable typée
            int idx_v = mesh.v_idx(i, j);
            // Calcul de la résolution géométrique de cellule
            fields.rho_v[idx_v] = 0.5 * (fields.rho[mesh.cell_idx(i, j - 1)] + fields.rho[mesh.cell_idx(i, j)]);
        }
    }

    // 4. Viscosité harmonique aux nœuds (coins)
    for (int j = 1; j <= ny + 1; ++j) {
        // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
        for (int i = 1; i <= nx + 1; ++i) {
            // Déclaration de variable typée
            int n_idx = mesh.node_idx(i, j);
            if (enable_svof_smoothing && !has_phys_rheo && !has_bio_rheo && !use_sed_mu) {
                // Éq. 8-9 Fluids 2021 : interpolation nodale de C_s et viscosité harmonique de cisaillement
                double c_node = 0.25 * (c_src[mesh.cell_idx(i - 1, j - 1)] +
                                        c_src[mesh.cell_idx(i, j - 1)] +
                                        c_src[mesh.cell_idx(i - 1, j)] +
                                        c_src[mesh.cell_idx(i, j)]);
                c_node = std::clamp(c_node, 0.0, 1.0);
                double denom = fluid2.mu * c_node + fluid1.mu * (1.0 - c_node);
                fields.mu_node[n_idx] = (fluid1.mu * fluid2.mu) / std::max(1.0e-30, denom);
                if (turbulence.enabled && !fields.mu_t_node.empty()) {
                    fields.mu_node[n_idx] += fields.mu_t_node[n_idx];
                }
            } else {
                double m_SW = fields.mu[mesh.cell_idx(i - 1, j - 1)];
                double m_SE = fields.mu[mesh.cell_idx(i, j - 1)];
                double m_NW = fields.mu[mesh.cell_idx(i - 1, j)];
                double m_NE = fields.mu[mesh.cell_idx(i, j)];

                if (m_SW <= 1.0e-30 || m_SE <= 1.0e-30 || m_NW <= 1.0e-30 || m_NE <= 1.0e-30) {
                    fields.mu_node[n_idx] = 0.25 * (m_SW + m_SE + m_NW + m_NE);
                } else {
                    fields.mu_node[n_idx] = 4.0 / (1.0 / m_SW + 1.0 / m_SE + 1.0 / m_NW + 1.0 / m_NE);
                }
            }
        }
    }
    compute_tensorial_viscosities(mesh, fields);
}

void InterfaceTracker::update_turbulence_viscosity(const Mesh2D& mesh, FlowFields& fields) {
    if (!turbulence.enabled) return;

    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    const int n_cells = mesh.nx_ghost * mesh.ny_ghost;
    const int n_nodes = (mesh.nx_ghost + 1) * (mesh.ny_ghost + 1);
    if (fields.mu_t.size() != static_cast<size_t>(n_cells)) {
        fields.mu_t.assign(n_cells, 0.0);
    } else {
        std::fill(fields.mu_t.begin(), fields.mu_t.end(), 0.0);
    }
    if (fields.mu_t_node.size() != static_cast<size_t>(n_nodes)) {
        fields.mu_t_node.assign(n_nodes, 0.0);
    } else {
        std::fill(fields.mu_t_node.begin(), fields.mu_t_node.end(), 0.0);
    }

    MpiComm::sync_u(mesh, fields.u);
    MpiComm::sync_v(mesh, fields.v);
    MpiComm::apply_boundary_conditions(mesh, bc, fields, false);
    if (turbulence.buoyancy_damping && sediment.enabled && !fields.S.empty()) {
        MpiComm::sync_cell_scalar(mesh, fields.S);
    }

    const double dx = mesh.dx;
    const double dy = mesh.dy;
    const double delta = std::sqrt(dx * dy);
    const double cs_d2 = (turbulence.C_s * delta) * (turbulence.C_s * delta);
    const double cw_d2 = (turbulence.C_w * delta) * (turbulence.C_w * delta);
    const double cv_val = turbulence.C_v;
    const double h_ch = (turbulence.channel_height > 0.0) ? turbulence.channel_height : mesh.ly;
    const double b_s_mix = (sediment.beta_s >= 0.0)
                               ? sediment.beta_s
                               : ((fluid1.rho > 0.0) ? (sediment.rho_s - fluid1.rho) / fluid1.rho : 0.0);

    for (int j = 1; j <= ny; ++j) {
        const double yc = mesh.yc(j);
        for (int i = 1; i <= nx; ++i) {
            const int idx = mesh.cell_idx(i, j);
            if (!fields.solid_mask.empty() && fields.solid_mask[idx] != 0) {
                fields.mu_t[idx] = 0.0;
                continue;
            }
            if (enable_two_phase && turbulence.two_phase_water_only && fields.C[idx] < 0.5) {
                fields.mu_t[idx] = 0.0;
                continue;
            }

            const double rho_c = std::max(1.0e-12, fields.rho[idx]);

            // Tenseur gradient des vitesses sur grille décalée MAC
            double g11 = 0.0, g22 = 0.0, g12 = 0.0, g21 = 0.0, s_ij_sq = 0.0, s_mag = 0.0;
            compute_cell_vel_grad(mesh, fields, i, j, dx, dy, g11, g22, g12, g21, s_ij_sq, s_mag);

            double nu_t = 0.0;
            if (turbulence.model == "PARABOLIC_ROUSE") {
                const double ustar = std::max(0.0, turbulence.u_star);
                nu_t = 0.41 * ustar * std::max(0.0, yc) * std::max(0.0, 1.0 - yc / std::max(1.0e-12, h_ch));
            } else if (turbulence.model == "WALE") {
                const double g2_11 = g11 * g11 + g12 * g21;
                const double g2_22 = g21 * g12 + g22 * g22;
                const double g2_12 = g12 * (g11 + g22);
                const double g2_21 = g21 * (g11 + g22);
                const double tr_third = (g2_11 + g2_22) / 3.0;
                const double sd11 = g2_11 - tr_third;
                const double sd22 = g2_22 - tr_third;
                const double sd33 = -tr_third;
                const double sd12 = 0.5 * (g2_12 + g2_21);
                const double sd_sq = sd11 * sd11 + sd22 * sd22 + sd33 * sd33 + 2.0 * sd12 * sd12;
                const double denom = std::pow(s_ij_sq, 2.5) + std::pow(sd_sq, 1.25);
                if (denom > 1.0e-30 && sd_sq > 1.0e-30) {
                    nu_t = cw_d2 * std::pow(sd_sq, 1.5) / denom;
                }
            } else if (turbulence.model == "VREMAN") {
                const double b11 = dx * dx * g11 * g11 + dy * dy * g12 * g12;
                const double b22 = dx * dx * g21 * g21 + dy * dy * g22 * g22;
                const double b12 = dx * dx * g11 * g21 + dy * dy * g12 * g22;
                const double b_beta = std::max(0.0, b11 * b22 - b12 * b12);
                const double g_sq = g11 * g11 + g12 * g12 + g21 * g21 + g22 * g22;
                if (g_sq > 1.0e-30) {
                    nu_t = cv_val * std::sqrt(b_beta / g_sq);
                }
            } else {
                // SMAGORINSKY par défaut
                double f_w = 1.0;
                if (turbulence.wall_damping == "VAN_DRIEST") {
                    const double xc = mesh.xc(i);
                    double d_wall = 1.0e10;
                    if (bc.left.type == BCType::DIRICHLET)   d_wall = std::min(d_wall, xc);
                    if (bc.right.type == BCType::DIRICHLET)  d_wall = std::min(d_wall, mesh.lx - xc);
                    if (bc.bottom.type == BCType::DIRICHLET) d_wall = std::min(d_wall, yc);
                    if (bc.top.type == BCType::DIRICHLET)    d_wall = std::min(d_wall, mesh.ly - yc);
                    for (const auto& obs : obstacles) {
                        if (obs.type == "ROUGH_BED_SINUS" && (xc < obs.x0 - 1.0e-9 || xc > obs.x1 + 1.0e-9)) continue;
                        const double dist = point_obstacle_distance(obs, xc, yc);
                        if (dist > 0.0) d_wall = std::min(d_wall, dist);
                    }
                    if (d_wall < 1.0e9) {
                        const double nu_lam = std::max(1.0e-15, fluid1.mu / rho_c);
                        const double u_star_eff = (turbulence.u_star > 0.0) ? turbulence.u_star : std::sqrt(nu_lam * s_mag);
                        const double y_plus = d_wall * u_star_eff / nu_lam;
                        f_w = 1.0 - std::exp(-y_plus / 26.0);
                    }
                }
                nu_t = cs_d2 * (f_w * f_w) * s_mag;
            }

            if (turbulence.buoyancy_damping && sediment.enabled && !fields.S.empty()) {
                const bool has_bot = (j > 1 || !mesh.is_boundary_bottom);
                const bool has_top = (j < ny || !mesh.is_boundary_top);
                double dS_dy = 0.0;
                if (has_bot && has_top) {
                    dS_dy = (fields.S[mesh.cell_idx(i, j + 1)] - fields.S[mesh.cell_idx(i, j - 1)]) / (2.0 * dy);
                } else if (has_top) {
                    dS_dy = (fields.S[mesh.cell_idx(i, j + 1)] - fields.S[idx]) / dy;
                } else if (has_bot) {
                    dS_dy = (fields.S[idx] - fields.S[mesh.cell_idx(i, j - 1)]) / dy;
                }
                const double ri_g = (std::abs(gy_turb) * b_s_mix * (-dS_dy)) / (2.0 * s_ij_sq + 1.0e-12);
                nu_t *= std::pow(1.0 + 10.0 * std::max(0.0, ri_g), -0.25);
            }

            if (biofilm.enabled && !fields.eps_f.empty()) {
                nu_t *= biofilm_les_factor(fields.eps_f[idx], biofilm);
            }

            fields.mu_t[idx] = std::max(0.0, rho_c * nu_t);
        }
    }

    MpiComm::sync_cell_scalar(mesh, fields.mu_t);
    if (mesh.is_boundary_left)   for (int j = 0; j <= ny + 1; ++j) fields.mu_t[mesh.cell_idx(0, j)]      = fields.mu_t[mesh.cell_idx(1, j)];
    if (mesh.is_boundary_right)  for (int j = 0; j <= ny + 1; ++j) fields.mu_t[mesh.cell_idx(nx + 1, j)] = fields.mu_t[mesh.cell_idx(nx, j)];
    if (mesh.is_boundary_bottom) for (int i = 0; i <= nx + 1; ++i) fields.mu_t[mesh.cell_idx(i, 0)]      = fields.mu_t[mesh.cell_idx(i, 1)];
    if (mesh.is_boundary_top)    for (int i = 0; i <= nx + 1; ++i) fields.mu_t[mesh.cell_idx(i, ny + 1)] = fields.mu_t[mesh.cell_idx(i, ny)];

    for (int j = 1; j <= ny + 1; ++j) {
        for (int i = 1; i <= nx + 1; ++i) {
            const double mt_sw = fields.mu_t[mesh.cell_idx(i - 1, j - 1)];
            const double mt_se = fields.mu_t[mesh.cell_idx(i, j - 1)];
            const double mt_nw = fields.mu_t[mesh.cell_idx(i - 1, j)];
            const double mt_ne = fields.mu_t[mesh.cell_idx(i, j)];
            fields.mu_t_node[mesh.node_idx(i, j)] = 0.25 * (mt_sw + mt_se + mt_nw + mt_ne);
        }
    }
}

void InterfaceTracker::init_biofilm_fields(const Mesh2D& mesh, FlowFields& fields) const {
    if (!biofilm.enabled) return;
    const int n_cells = mesh.nx_ghost * mesh.ny_ghost;
    fields.B.assign(n_cells, 0.0);
    fields.eps_f.assign(n_cells, 1.0);
    fields.inv_K.assign(n_cells, 0.0);

    const double eps0 = std::clamp(biofilm.ic_eps0, biofilm.eps_min, 1.0);
    const double b0 = biofilm.rho_bio * (1.0 - eps0);
    const double delta = std::max(1.0e-9, biofilm.ic_smooth_delta);

    for (int j = 1; j <= mesh.ny_local; ++j) {
        const double yc = mesh.yc(j);
        for (int i = 1; i <= mesh.nx_local; ++i) {
            const int idx = mesh.cell_idx(i, j);
            if (!fields.solid_mask.empty() && fields.solid_mask[idx] != 0) continue;
            if (enable_two_phase && fields.C[idx] < 0.5) continue;

            const double xc = mesh.xc(i);
            double b_val = 0.0;
            if (biofilm.ic_type == "BOX") {
                if (xc >= biofilm.ic_x0 - 1.0e-9 && xc <= biofilm.ic_x1 + 1.0e-9 &&
                    yc >= biofilm.ic_y0 - 1.0e-9 && yc <= biofilm.ic_y1 + 1.0e-9) {
                    b_val = b0;
                }
            } else if (biofilm.ic_type == "SMOOTH_BOX") {
                if (xc >= biofilm.ic_x0 - 1.0e-9 && xc <= biofilm.ic_x1 + 1.0e-9 &&
                    yc >= biofilm.ic_y0 - 1.0e-9) {
                    const double blend = 0.5 * (1.0 - std::tanh((yc - biofilm.ic_y1) / delta));
                    b_val = b0 * blend;
                }
            } else if (biofilm.ic_type == "DISK") {
                const double dxp = xc - biofilm.ic_xc;
                const double dyp = yc - biofilm.ic_yc;
                if (dxp * dxp + dyp * dyp <= biofilm.ic_radius * biofilm.ic_radius) {
                    b_val = b0;
                }
            } else if (biofilm.ic_type == "CONFORMAL_BED") {
                double d_bed = yc;
                for (const auto& obs : obstacles) {
                    const double d_obs = point_obstacle_distance(obs, xc, yc);
                    d_bed = std::min(d_bed, d_obs);
                }
                if (d_bed >= 0.0 && d_bed <= biofilm.ic_layer_thickness + 1.0e-9) {
                    b_val = b0;
                }
            }
            fields.B[idx] = b_val;
        }
    }
    update_biofilm_porous_fields(mesh, fields);
}

void InterfaceTracker::update_biofilm_porous_fields(const Mesh2D& mesh, FlowFields& fields) const {
    if (!biofilm.enabled || fields.B.empty()) return;
    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    const double inv_rho_bio = 1.0 / std::max(1.0e-12, biofilm.rho_bio);

    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            const int idx = mesh.cell_idx(i, j);
            if (!fields.solid_mask.empty() && fields.solid_mask[idx] != 0) {
                fields.B[idx] = 0.0;
                fields.eps_f[idx] = 1.0;
                fields.inv_K[idx] = 0.0;
                continue;
            }
            const double b_val = std::max(0.0, fields.B[idx]);
            const double eps_val = std::clamp(1.0 - b_val * inv_rho_bio, biofilm.eps_min, 1.0);
            fields.B[idx] = b_val;
            fields.eps_f[idx] = eps_val;
            fields.inv_K[idx] = kozeny_carman_inv_k(b_val, eps_val, biofilm);
        }
    }

    auto sync_with_neumann = [&](std::vector<double>& arr) {
        MpiComm::sync_cell_scalar(mesh, arr);
        if (mesh.is_boundary_left)   for (int j = 0; j <= ny + 1; ++j) arr[mesh.cell_idx(0, j)]      = arr[mesh.cell_idx(1, j)];
        if (mesh.is_boundary_right)  for (int j = 0; j <= ny + 1; ++j) arr[mesh.cell_idx(nx + 1, j)] = arr[mesh.cell_idx(nx, j)];
        if (mesh.is_boundary_bottom) for (int i = 0; i <= nx + 1; ++i) arr[mesh.cell_idx(i, 0)]      = arr[mesh.cell_idx(i, 1)];
        if (mesh.is_boundary_top)    for (int i = 0; i <= nx + 1; ++i) arr[mesh.cell_idx(i, ny + 1)] = arr[mesh.cell_idx(i, ny)];
    };
    sync_with_neumann(fields.B);
    sync_with_neumann(fields.eps_f);
    sync_with_neumann(fields.inv_K);
}

bool InterfaceTracker::step_biofilm_growth(const Mesh2D& mesh, FlowFields& fields, double dt_bio) const {
    if (!biofilm.enabled || fields.B.empty()) return false;
    const bool slough_on = (biofilm.k_slough > 0.0 && biofilm.sigma_vm_crit > 0.0);
    if (!biofilm.reaction_enabled && !biofilm.growth_enabled && !slough_on) return false;

    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    const double dx = mesh.dx;
    const double dy = mesh.dy;
    const double dvol = dx * dy;

    if (biofilm.reaction_enabled && !fields.phi.empty()) {
        double loc_sub_rate = 0.0;
        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                const int idx = mesh.cell_idx(i, j);
                if (!fields.solid_mask.empty() && fields.solid_mask[idx] != 0) continue;
                if (enable_two_phase && fields.C[idx] < 0.5) continue;
                const double phi_pos = std::max(0.0, fields.phi[idx]);
                const double lam = monod_consumption_coeff(phi_pos, fields.B[idx], biofilm);
                loc_sub_rate += lam * phi_pos * dvol;
            }
        }
        fields.biofilm_substrate_rate = MpiComm::global_sum(mesh, loc_sub_rate);
    } else {
        fields.biofilm_substrate_rate = 0.0;
    }

    const bool slough_active = (biofilm.k_slough > 0.0 && biofilm.sigma_vm_crit > 0.0);
    if ((!biofilm.growth_enabled && !slough_active) || dt_bio <= 0.0) {
        fields.biofilm_detached_mass = 0.0;
        fields.biofilm_sloughed_mass = 0.0;
        fields.biofilm_max_sigma_vm = 0.0;
        return false;
    }

    MpiComm::sync_u(mesh, fields.u);
    MpiComm::sync_v(mesh, fields.v);
    MpiComm::apply_boundary_conditions(mesh, bc, fields, false);
    MpiComm::sync_cell_scalar(mesh, fields.B);
    if (!fields.phi.empty()) MpiComm::sync_cell_scalar(mesh, fields.phi);
    if (!fields.S.empty()) MpiComm::sync_cell_scalar(mesh, fields.S);

    const double b_max = std::max(1.0e-12, biofilm.rho_bio * std::max(0.0, 1.0 - biofilm.eps_min));
    const double b_surf_thresh = 0.05 * b_max;
    const bool use_log_bottom = (turbulence.enabled && turbulence.wall_stress_model == "LOG_LAW" && turbulence.roughness_ks > 0.0);
    const double c_log = use_log_bottom ? nikuradse_log_coeff(dy, turbulence.roughness_ks) : 0.0;

    auto is_fluid_cell = [&](int ii, int jj) -> bool {
        if (ii < 0 || ii > nx + 1 || jj < 0 || jj > ny + 1) return false;
        if (ii == 0 && mesh.is_boundary_left) return false;
        if (ii == nx + 1 && mesh.is_boundary_right) return false;
        if (jj == 0 && mesh.is_boundary_bottom) return false;
        if (jj == ny + 1 && mesh.is_boundary_top) return false;
        const int nidx = mesh.cell_idx(ii, jj);
        if (!fields.solid_mask.empty() && fields.solid_mask[nidx] != 0) return false;
        if (enable_two_phase && fields.C[nidx] < 0.5) return false;
        return true;
    };

    std::vector<double> B_work = fields.B;
    double loc_det_mass = 0.0;
    double loc_slough_mass = 0.0;
    double loc_max_sigma_vm = 0.0;

    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            const int idx = mesh.cell_idx(i, j);
            if (!fields.solid_mask.empty() && fields.solid_mask[idx] != 0) {
                B_work[idx] = 0.0;
                continue;
            }
            if (enable_two_phase && fields.C[idx] < 0.5) {
                B_work[idx] = 0.0;
                continue;
            }

            const double b_old = std::max(0.0, fields.B[idx]);
            const bool has_att = (biofilm.growth_enabled && biofilm.k_att > 0.0 && !fields.S.empty() && fields.S[idx] > 1.0e-15);
            if (b_old <= 1.0e-15 && !has_att) continue;

            double g11 = 0.0, g22 = 0.0, g12 = 0.0, g21 = 0.0, s_ij_sq = 0.0, s_mag = 0.0;
            compute_cell_vel_grad(mesh, fields, i, j, dx, dy, g11, g22, g12, g21, s_ij_sq, s_mag);
            const double mu_tot = std::max(1.0e-12, fields.mu[idx]);
            double tau_w = mu_tot * s_mag;
            if (use_log_bottom && j == 1 && mesh.is_boundary_bottom && bc.bottom.type == BCType::DIRICHLET) {
                const double uc = 0.5 * (fields.u[mesh.u_idx(i, 1)] + fields.u[mesh.u_idx(i + 1, 1)]);
                const double du = std::abs(uc - bc.bottom.u_val);
                tau_w = std::max(tau_w, fields.rho[idx] * c_log * du * du);
            }

            double sigma_vm = 0.0;
            if (b_old > 1.0e-15) {
                sigma_vm = eval_von_mises_stress_2d(mu_tot, g11, g22, g12, g21);
                loc_max_sigma_vm = std::max(loc_max_sigma_vm, sigma_vm);
            }

            double g_net = 0.0;
            if (biofilm.growth_enabled) {
                double g_monod = std::max(0.0, biofilm.mu_max);
                if (!fields.phi.empty() && biofilm.reaction_enabled) {
                    const double phi_pos = std::max(0.0, fields.phi[idx]);
                    const double denom = biofilm.Ks + phi_pos;
                    g_monod = (denom > 1.0e-30) ? (g_monod * phi_pos / denom) : 0.0;
                }
                const double shear_inh = (biofilm.tau_in > 0.0) ? (1.0 / (1.0 + tau_w / biofilm.tau_in)) : 1.0;
                g_net = (g_monod - std::max(0.0, biofilm.kd)) * shear_inh;
            }

            double r_det = 0.0;
            if (biofilm.growth_enabled && biofilm.k_det > 0.0 && biofilm.tau_ce_bio > 0.0 && tau_w > biofilm.tau_ce_bio && b_old > 1.0e-15) {
                bool is_surface = false;
                for (int dj = -1; dj <= 1 && !is_surface; ++dj) {
                    for (int di = -1; di <= 1; ++di) {
                        if (di == 0 && dj == 0) continue;
                        if (is_fluid_cell(i + di, j + dj) && fields.B[mesh.cell_idx(i + di, j + dj)] < b_surf_thresh) {
                            is_surface = true;
                            break;
                        }
                    }
                }
                if (is_surface) {
                    r_det = biofilm.k_det * (tau_w / biofilm.tau_ce_bio - 1.0);
                }
            }

            double r_slough = 0.0;
            if (slough_active && sigma_vm > biofilm.sigma_vm_crit && b_old > 1.0e-15) {
                r_slough = biofilm.k_slough * (sigma_vm / biofilm.sigma_vm_crit - 1.0);
            }
            const double r_tot = r_det + r_slough;

            const double exponent = std::clamp((g_net - r_tot) * dt_bio, -50.0, 50.0);
            double b_new = b_old * std::exp(exponent);
            if (has_att) {
                bool has_anchor = (j == 1 && mesh.is_boundary_bottom);
                for (int dj = -1; dj <= 1 && !has_anchor; ++dj) {
                    for (int di = -1; di <= 1; ++di) {
                        const int ni = i + di, nj = j + dj;
                        if (ni < 0 || ni > nx + 1 || nj < 0 || nj > ny + 1) continue;
                        const int nidx = mesh.cell_idx(ni, nj);
                        if ((!fields.solid_mask.empty() && fields.solid_mask[nidx] != 0) || fields.B[nidx] > 1.0e-9) {
                            has_anchor = true;
                            break;
                        }
                    }
                }
                if (has_anchor) {
                    const double dm_att = std::min(dt_bio * biofilm.k_att * std::max(0.0, fields.S[idx]),
                                                   std::max(0.0, fields.S[idx]) * std::max(1.0, biofilm.rho_bio));
                    b_new += dm_att;
                    if (biofilm.couple_detachment_to_sediment && sediment.enabled && !fields.S.empty()) {
                        fields.S[idx] = std::max(0.0, fields.S[idx] - dm_att / std::max(1.0, biofilm.rho_bio));
                    }
                }
            }
            B_work[idx] = std::max(0.0, b_new);

            if (r_tot > 0.0) {
                const double dm = b_old * (1.0 - std::exp(-std::min(50.0, r_tot * dt_bio)));
                loc_det_mass += dm * dvol;
                if (r_slough > 0.0) {
                    loc_slough_mass += dm * (r_slough / r_tot) * dvol;
                }
                if (biofilm.couple_detachment_to_sediment && sediment.enabled && !fields.S.empty()) {
                    fields.S[idx] = std::max(0.0, fields.S[idx] + dm / std::max(1.0, biofilm.rho_bio));
                }
            }
        }
    }

    // Redistribution conservative FCT / Jacobi 1/8 pour garantir B <= B_max
    std::vector<double> delta_recv(B_work.size(), 0.0);
    const int n_passes = std::max(1, biofilm.fct_max_passes);
    for (int pass = 0; pass < n_passes; ++pass) {
        double loc_excess = 0.0;
        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                loc_excess = std::max(loc_excess, B_work[mesh.cell_idx(i, j)] - b_max);
            }
        }
        const double glob_excess = MpiComm::global_max(mesh, loc_excess);
        if (glob_excess <= 1.0e-13 * b_max) break;

        MpiComm::sync_cell_scalar(mesh, B_work);
        std::fill(delta_recv.begin(), delta_recv.end(), 0.0);

        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                const int idx = mesh.cell_idx(i, j);
                const double ex = B_work[idx] - b_max;
                if (ex <= 1.0e-15 * b_max) continue;

                int n_elig = 0;
                double cap_sum = 0.0;
                for (int dj = -1; dj <= 1; ++dj) {
                    for (int di = -1; di <= 1; ++di) {
                        if (di == 0 && dj == 0) continue;
                        const int ni = i + di, nj = j + dj;
                        if (!is_fluid_cell(ni, nj)) continue;
                        n_elig++;
                        const double cap = std::max(0.0, b_max - B_work[mesh.cell_idx(ni, nj)]);
                        cap_sum += cap;
                    }
                }
                if (cap_sum > 1.0e-30) {
                    const double move = std::min(ex, cap_sum);
                    delta_recv[idx] -= move;
                    for (int dj = -1; dj <= 1; ++dj) {
                        for (int di = -1; di <= 1; ++di) {
                            if (di == 0 && dj == 0) continue;
                            const int ni = i + di, nj = j + dj;
                            if (!is_fluid_cell(ni, nj)) continue;
                            const int nidx = mesh.cell_idx(ni, nj);
                            const double cap = std::max(0.0, b_max - B_work[nidx]);
                            if (cap > 0.0) {
                                delta_recv[nidx] += move * (cap / cap_sum);
                            }
                        }
                    }
                } else if (n_elig > 0) {
                    const double move = ex * (static_cast<double>(n_elig) / static_cast<double>(n_elig + 1));
                    delta_recv[idx] -= move;
                    const double share = move / static_cast<double>(n_elig);
                    for (int dj = -1; dj <= 1; ++dj) {
                        for (int di = -1; di <= 1; ++di) {
                            if (di == 0 && dj == 0) continue;
                            const int ni = i + di, nj = j + dj;
                            if (!is_fluid_cell(ni, nj)) continue;
                            delta_recv[mesh.cell_idx(ni, nj)] += share;
                        }
                    }
                }
            }
        }
        MpiComm::accumulate_cell_halo(mesh, delta_recv);
        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                const int idx = mesh.cell_idx(i, j);
                B_work[idx] = std::max(0.0, B_work[idx] + delta_recv[idx]);
            }
        }
    }

    fields.B.swap(B_work);
    update_biofilm_porous_fields(mesh, fields);
    fields.biofilm_detached_mass = MpiComm::global_sum(mesh, loc_det_mass);
    fields.biofilm_sloughed_mass = MpiComm::global_sum(mesh, loc_slough_mass);
    fields.biofilm_max_sigma_vm  = MpiComm::global_max(mesh, loc_max_sigma_vm);
    if (biofilm.couple_detachment_to_sediment && sediment.enabled && !fields.S.empty()) {
        MpiComm::sync_cell_scalar(mesh, fields.S);
    }
    return true;
}

void InterfaceTracker::compute_biofilm_hydraulic_metrics(const Mesh2D& mesh, const FlowFields& fields,
                                                       double fluid1_mu, double gy,
                                                       double& re_k_max, double& cf_eff,
                                                       double& n_manning_eff) const {
    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;
    const double dx = mesh.dx;
    const double dy = mesh.dy;
    const double dvol = dx * dy;
    const bool use_log_bottom = (turbulence.enabled && turbulence.wall_stress_model == "LOG_LAW" && turbulence.roughness_ks > 0.0);
    const double c_log = use_log_bottom ? nikuradse_log_coeff(dy, turbulence.roughness_ks) : 0.0;

    double loc_re_k_max = 0.0;
    double loc_tau_b_sum = 0.0, loc_tau_b_cnt = 0.0;
    double loc_u_vol_sum = 0.0, loc_w_vol_sum = 0.0;

    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            const int idx = mesh.cell_idx(i, j);
            if (!fields.solid_mask.empty() && fields.solid_mask[idx] != 0) continue;
            const double c_w = enable_two_phase ? std::max(0.0, std::min(1.0, fields.C[idx])) : 1.0;
            if (enable_two_phase && c_w < 0.5) continue;

            const double uc = 0.5 * (fields.u[mesh.u_idx(i, j)] + fields.u[mesh.u_idx(i + 1, j)]);
            const double vc = 0.5 * (fields.v[mesh.v_idx(i, j)] + fields.v[mesh.v_idx(i, j + 1)]);
            loc_u_vol_sum += std::hypot(uc, vc) * c_w * dvol;
            loc_w_vol_sum += c_w * dvol;

            double g11 = 0.0, g22 = 0.0, g12 = 0.0, g21 = 0.0, s_ij_sq = 0.0, s_mag = 0.0;
            compute_cell_vel_grad(mesh, fields, i, j, dx, dy, g11, g22, g12, g21, s_ij_sq, s_mag);
            const double mu_tot = std::max(1.0e-12, fields.mu[idx]);
            const double rho_c = std::max(1.0e-12, fields.rho[idx]);
            double tau_w = mu_tot * s_mag;
            if (use_log_bottom && j == 1 && mesh.is_boundary_bottom && bc.bottom.type == BCType::DIRICHLET) {
                const double du = std::abs(uc - bc.bottom.u_val);
                tau_w = std::max(tau_w, rho_c * c_log * du * du);
            }
            if (j == 1 && mesh.is_boundary_bottom) {
                loc_tau_b_sum += tau_w;
                loc_tau_b_cnt += 1.0;
            }
            if (!fields.B.empty() && !fields.eps_f.empty() && fields.eps_f[idx] <= 0.95 &&
                !fields.inv_K.empty() && fields.inv_K[idx] > 1.0) {
                const double k_eff = 1.0 / fields.inv_K[idx];
                const double u_tau = std::sqrt(tau_w / rho_c);
                const double nu_lam = std::max(1.0e-12, fluid1_mu / rho_c);
                loc_re_k_max = std::max(loc_re_k_max, std::sqrt(k_eff) * u_tau / nu_lam);
            }
        }
    }

    re_k_max = MpiComm::global_max(mesh, loc_re_k_max);
    const double g_tau_sum = MpiComm::global_sum(mesh, loc_tau_b_sum);
    const double g_tau_cnt = MpiComm::global_sum(mesh, loc_tau_b_cnt);
    const double g_u_sum   = MpiComm::global_sum(mesh, loc_u_vol_sum);
    const double g_w_vol   = MpiComm::global_sum(mesh, loc_w_vol_sum);

    const double tau_b_mean = (g_tau_cnt > 0.5) ? (g_tau_sum / g_tau_cnt) : 0.0;
    const double u_bulk     = (g_w_vol > 1.0e-12) ? (g_u_sum / g_w_vol) : 0.0;
    const double h_water    = g_w_vol / std::max(1.0e-12, mesh.lx);
    const double g_ref      = std::max(9.81, std::abs(gy));
    cf_eff        = (2.0 * tau_b_mean) / std::max(1.0e-12, fluid1.rho * u_bulk * u_bulk);
    n_manning_eff = std::sqrt(0.5 * std::max(0.0, cf_eff)) * std::pow(std::max(1.0e-12, h_water), 1.0 / 6.0) / std::sqrt(g_ref);
}

void InterfaceTracker::compute_curvature_and_CSF(const Mesh2D& mesh, FlowFields& fields) {
    // Évaluation de la condition de contrôle
    if (!enable_surface_tension || sigma == 0.0) {
        std::fill(fields.F_sigma_x.begin(), fields.F_sigma_x.end(), 0.0);
        std::fill(fields.F_sigma_y.begin(), fields.F_sigma_y.end(), 0.0);
        // Retour de fonction
        return;
    }

    // Déclaration de variable typée
    int nx = mesh.nx_local;
    // Déclaration de variable typée
    int ny = mesh.ny_local;
    // Déclaration de variable typée
    double dx = mesh.dx;
    // Déclaration de variable typée
    double dy = mesh.dy;

    // 1. Calcul du gradient et du vecteur normal unitaire aux centres
    const std::vector<double>& c_field =
        (enable_diffusion_smoothing && !fields.C_tilde.empty()) ? fields.C_tilde :
        ((enable_svof_smoothing && !fields.C_s.empty()) ? fields.C_s : fields.C);
    for (int j = 1; j <= ny; ++j) {
        // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
        for (int i = 1; i <= nx; ++i) {
            // Déclaration de variable typée
            int idx = mesh.cell_idx(i, j);
            // Déclaration de variable typée
            double dC_dx = (c_field[mesh.cell_idx(i + 1, j)] - c_field[mesh.cell_idx(i - 1, j)]) / (2.0 * dx);
            // Déclaration de variable typée
            double dC_dy = (c_field[mesh.cell_idx(i, j + 1)] - c_field[mesh.cell_idx(i, j - 1)]) / (2.0 * dy);
            // Déclaration de variable typée
            double grad_mag = std::sqrt(dC_dx * dC_dx + dC_dy * dC_dy);
            // Évaluation de la condition de contrôle
            if (grad_mag > 1.0e-3 / dx) {
                // Calcul de la résolution géométrique de cellule
                fields.norm_x[idx] = dC_dx / grad_mag;
                // Calcul de la résolution géométrique de cellule
                fields.norm_y[idx] = dC_dy / grad_mag;
            } else {
                // Calcul de la résolution géométrique de cellule
                fields.norm_x[idx] = 0.0;
                // Calcul de la résolution géométrique de cellule
                fields.norm_y[idx] = 0.0;
            }
        }
    }
    MpiComm::sync_cell_scalar(mesh, fields.norm_x);
    MpiComm::sync_cell_scalar(mesh, fields.norm_y);

    // 2. Calcul de la courbure kappa = -div(n)
    for (int j = 1; j <= ny; ++j) {
        // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
        for (int i = 1; i <= nx; ++i) {
            // Déclaration de variable typée
            int idx = mesh.cell_idx(i, j);
            // Évaluation de la condition de contrôle
            if (fields.norm_x[idx] == 0.0 && fields.norm_y[idx] == 0.0) {
                // Calcul de la résolution géométrique de cellule
                fields.kappa[idx] = 0.0;
            } else {
                // Déclaration de variable typée
                double dnx_dx = (fields.norm_x[mesh.cell_idx(i + 1, j)] - fields.norm_x[mesh.cell_idx(i - 1, j)]) / (2.0 * dx);
                // Déclaration de variable typée
                double dny_dy = (fields.norm_y[mesh.cell_idx(i, j + 1)] - fields.norm_y[mesh.cell_idx(i, j - 1)]) / (2.0 * dy);
                // Calcul de la résolution géométrique de cellule
                fields.kappa[idx] = -(dnx_dx + dny_dy);
            }
        }
    }
    MpiComm::sync_cell_scalar(mesh, fields.kappa);

    // 2.5 Surcharge par la normale et la courbure parabolique issues des marqueurs si activés
    if (vof_cfg.use_markers) {
        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                int idx = mesh.cell_idx(i, j);
                if (fields.has_marker_normal[idx]) {
                    fields.norm_x[idx] = fields.marker_nx[idx];
                    fields.norm_y[idx] = fields.marker_ny[idx];
                }
                if (vof_cfg.marker_curvature && fields.has_marker_kappa[idx]) {
                    fields.kappa[idx] = fields.marker_kappa[idx];
                }
            }
        }
        MpiComm::sync_cell_scalar(mesh, fields.norm_x);
        MpiComm::sync_cell_scalar(mesh, fields.norm_y);
        MpiComm::sync_cell_scalar(mesh, fields.kappa);
    }

    // 3. Force capillaire CSF équilibrée (balanced-force) sur les faces décalées
    // Selon X sur faces u
    for (int j = 1; j <= ny; ++j) {
        // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
        for (int i = 1; i <= nx + 1; ++i) {
            // Déclaration de variable typée
            int idx_u = mesh.u_idx(i, j);
            int idx_L = mesh.cell_idx(i - 1, j);
            int idx_R = mesh.cell_idx(i, j);
            double kap_avg = 0.0;
            if (vof_cfg.use_markers && vof_cfg.marker_curvature) {
                if (fields.has_marker_kappa[idx_L] && fields.has_marker_kappa[idx_R]) {
                    kap_avg = 0.5 * (fields.kappa[idx_L] + fields.kappa[idx_R]);
                } else if (fields.has_marker_kappa[idx_L]) {
                    kap_avg = fields.kappa[idx_L];
                } else if (fields.has_marker_kappa[idx_R]) {
                    kap_avg = fields.kappa[idx_R];
                } else {
                    kap_avg = 0.5 * (fields.kappa[idx_L] + fields.kappa[idx_R]);
                }
            } else {
                kap_avg = 0.5 * (fields.kappa[idx_L] + fields.kappa[idx_R]);
            }
            // Déclaration de variable typée
            double grad_C = (fields.C[idx_R] - fields.C[idx_L]) / dx;
            // Calcul de la résolution géométrique de cellule
            fields.F_sigma_x[idx_u] = sigma * kap_avg * grad_C;
        }
    }

    // Selon Y sur faces v
    for (int j = 1; j <= ny + 1; ++j) {
        // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
        for (int i = 1; i <= nx; ++i) {
            // Déclaration de variable typée
            int idx_v = mesh.v_idx(i, j);
            int idx_B = mesh.cell_idx(i, j - 1);
            int idx_T = mesh.cell_idx(i, j);
            double kap_avg = 0.0;
            if (vof_cfg.use_markers && vof_cfg.marker_curvature) {
                if (fields.has_marker_kappa[idx_B] && fields.has_marker_kappa[idx_T]) {
                    kap_avg = 0.5 * (fields.kappa[idx_B] + fields.kappa[idx_T]);
                } else if (fields.has_marker_kappa[idx_B]) {
                    kap_avg = fields.kappa[idx_B];
                } else if (fields.has_marker_kappa[idx_T]) {
                    kap_avg = fields.kappa[idx_T];
                } else {
                    kap_avg = 0.5 * (fields.kappa[idx_B] + fields.kappa[idx_T]);
                }
            } else {
                kap_avg = 0.5 * (fields.kappa[idx_B] + fields.kappa[idx_T]);
            }
            // Déclaration de variable typée
            double grad_C = (fields.C[idx_T] - fields.C[idx_B]) / dy;
            // Calcul de la résolution géométrique de cellule
            fields.F_sigma_y[idx_v] = sigma * kap_avg * grad_C;
        }
    }
}

void InterfaceTracker::apply_marker_normals_to_segments(const Mesh2D& mesh, const FlowFields& fields,
                                                        const std::vector<double>& C_in) {
    if (!vof_cfg.use_markers || !vof_cfg.marker_normals_plic) return;

    int nx = mesh.nx_local;
    int ny = mesh.ny_local;
    double dx = mesh.dx;
    double dy = mesh.dy;

    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            int idx = mesh.cell_idx(i, j);
            double c = C_in[idx];
            if (c > 1.0e-4 && c < 1.0 - 1.0e-4 && fields.has_marker_normal[idx]) {
                double snx = -fields.marker_nx[idx];
                double sny = -fields.marker_ny[idx];
                double nrm = std::hypot(snx, sny);
                if (nrm > 1.0e-12) {
                    snx /= nrm;
                    sny /= nrm;

                    // Contrôle de cohérence angulaire avec le gradient volumique de C (ELVIRA / Youngs)
                    double c_mm = C_in[mesh.cell_idx(i - 1, j - 1)];
                    double c_0m = C_in[mesh.cell_idx(i,     j - 1)];
                    double c_pm = C_in[mesh.cell_idx(i + 1, j - 1)];
                    double c_m0 = C_in[mesh.cell_idx(i - 1, j    )];
                    double c_p0 = C_in[mesh.cell_idx(i + 1, j    )];
                    double c_mp = C_in[mesh.cell_idx(i - 1, j + 1)];
                    double c_0p = C_in[mesh.cell_idx(i,     j + 1)];
                    double c_pp = C_in[mesh.cell_idx(i + 1, j + 1)];

                    double gx = -((c_pp + 2.0 * c_p0 + c_pm) - (c_mp + 2.0 * c_m0 + c_mm)) / (8.0 * dx);
                    double gy = -((c_pp + 2.0 * c_0p + c_mp) - (c_pm + 2.0 * c_0m + c_mm)) / (8.0 * dy);
                    double g_mag = std::hypot(gx, gy);

                    bool coherent = true;
                    if (g_mag > 1.0e-3 / std::min(dx, dy)) {
                        double dot_prod = (snx * gx + sny * gy) / g_mag;
                        if (dot_prod < 0.5) {
                            coherent = false;
                        }
                    }

                    if (coherent) {
                        double alpha = InterfaceReconstruction::compute_alpha(
                            mesh.xv(i), mesh.xv(i + 1), mesh.yv(j), mesh.yv(j + 1), snx, sny, c);
                        interface_segments[idx] = {snx, sny, alpha};
                    }
                }
            }
        }
    }

    // Synchronisation MPI / periodique des segments modifies vers les mailles fantomes
    std::vector<double> seg_nx((nx + 2) * (ny + 2), 0.0);
    std::vector<double> seg_ny((nx + 2) * (ny + 2), 0.0);
    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            int idx = mesh.cell_idx(i, j);
            seg_nx[idx] = interface_segments[idx].nx;
            seg_ny[idx] = interface_segments[idx].ny;
        }
    }
    MpiComm::sync_cell_scalar(mesh, seg_nx);
    MpiComm::sync_cell_scalar(mesh, seg_ny);
    if (mesh.is_boundary_left) {
        for (int j = 1; j <= ny; ++j) {
            seg_nx[mesh.cell_idx(0, j)] = seg_nx[mesh.cell_idx(1, j)];
            seg_ny[mesh.cell_idx(0, j)] = seg_ny[mesh.cell_idx(1, j)];
        }
    }
    if (mesh.is_boundary_right) {
        for (int j = 1; j <= ny; ++j) {
            seg_nx[mesh.cell_idx(nx + 1, j)] = seg_nx[mesh.cell_idx(nx, j)];
            seg_ny[mesh.cell_idx(nx + 1, j)] = seg_ny[mesh.cell_idx(nx, j)];
        }
    }
    if (mesh.is_boundary_bottom) {
        for (int i = 0; i <= nx + 1; ++i) {
            seg_nx[mesh.cell_idx(i, 0)] = seg_nx[mesh.cell_idx(i, 1)];
            seg_ny[mesh.cell_idx(i, 0)] = seg_ny[mesh.cell_idx(i, 1)];
        }
    }
    if (mesh.is_boundary_top) {
        for (int i = 0; i <= nx + 1; ++i) {
            seg_nx[mesh.cell_idx(i, ny + 1)] = seg_nx[mesh.cell_idx(i, ny)];
            seg_ny[mesh.cell_idx(i, ny + 1)] = seg_ny[mesh.cell_idx(i, ny)];
        }
    }
    auto update_ghost_seg = [&](int gi, int gj) {
        int gidx = mesh.cell_idx(gi, gj);
        double cg = C_in[gidx];
        if (cg > 1.0e-6 && cg < 1.0 - 1.0e-6) {
            double snx = seg_nx[gidx], sny = seg_ny[gidx];
            double nrm = std::hypot(snx, sny);
            if (nrm > 1.0e-12) {
                snx /= nrm; sny /= nrm;
                double alpha = InterfaceReconstruction::compute_alpha(
                    mesh.xv(gi), mesh.xv(gi + 1), mesh.yv(gj), mesh.yv(gj + 1), snx, sny, cg);
                interface_segments[gidx] = {snx, sny, alpha};
            }
        }
    };
    for (int j = 1; j <= ny; ++j) {
        update_ghost_seg(0, j);
        update_ghost_seg(nx + 1, j);
    }
    for (int i = 0; i <= nx + 1; ++i) {
        update_ghost_seg(i, 0);
        update_ghost_seg(i, ny + 1);
    }
}

void InterfaceTracker::advect(const Mesh2D& mesh, FlowFields& fields, double dt) {
    // Sélection de la méthode d'advection configurée par l'utilisateur
    AdvectionMethod adv_method = InterfaceReconstruction::parse_advection_method(vof_cfg.advection_method);

    // Initialisation du vecteur de segments d'interface si nécessaire
    int total_cells = (mesh.nx_local + 2) * (mesh.ny_local + 2);
    if (static_cast<int>(interface_segments.size()) != total_cells) {
        interface_segments.resize(total_cells);
    }

    // Répartition vers l'algorithme d'advection sélectionné
    switch (adv_method) {
        case AdvectionMethod::CIAM:
            advect_ciam(mesh, fields, dt);
            break;
        case AdvectionMethod::WEYMOUTH_YUE:
            advect_weymouth_yue(mesh, fields, dt);
            break;
        case AdvectionMethod::VOF_TVD:
        default:
            advect_tvd(mesh, fields, dt);
            break;
    }

    // Incrémentation du compteur de pas pour Strang splitting alterné
    step_count++;

    // Synchronisation MPI des fractions volumiques sur les mailles fantômes
    MpiComm::sync_cell_scalar(mesh, fields.C);

    // Mise à jour des grandeurs physiques dérivées (masse volumique, viscosité, tension de surface)
    if (enable_svof_smoothing) {
        smooth_svof_helmholtz(mesh, fields);
    }
    update_physical_properties(mesh, fields, compressible && enable_ssp_rk3_momentum);
    if (enable_diffusion_smoothing) {
        smooth_diffusion(mesh, fields);
    }
    if (vof_cfg.use_markers) {
        markers.advect_rk2(mesh, vof_cfg, bc, fields, dt);
        markers.migrate_mpi(mesh, vof_cfg, bc);
        markers.prune_and_reseed(mesh, vof_cfg, bc, fields);
        markers.compute_curvature_from_markers(mesh, vof_cfg, bc, fields);
    }
    compute_curvature_and_CSF(mesh, fields);
}

void InterfaceTracker::advect_tvd(const Mesh2D& mesh, FlowFields& fields, double dt) {
    int nx = mesh.nx_local;
    int ny = mesh.ny_local;
    double dx = mesh.dx;
    double dy = mesh.dy;

    std::vector<double> C_new = fields.C;
    TvdLimiter limiter = InterfaceReconstruction::parse_tvd_limiter(vof_cfg.tvd_limiter);

    // Calcul des flux de fraction volumique sur les faces X
    std::vector<double> flux_x((nx + 2) * (ny + 2), 0.0);
    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx + 1; ++i) {
            double u_face = fields.u[mesh.u_idx(i, j)];
            double c_L = fields.C[mesh.cell_idx(i - 1, j)];
            double c_R = fields.C[mesh.cell_idx(i, j)];

            double cfl_x = std::min(1.0, std::abs(u_face) * dt / dx);
            if (u_face >= 0.0) {
                int i_up = std::max(0, i - 2);
                double c_U = fields.C[mesh.cell_idx(i_up, j)];
                double dC_up = c_L - c_U;
                double dC_loc = c_R - c_L;
                double r = (std::abs(dC_loc) > 1.0e-12) ? dC_up / dC_loc : 0.0;
                double phi = InterfaceReconstruction::evaluate_limiter(limiter, r, c_L, c_U, c_R);
                flux_x[mesh.cell_idx(i, j)] = u_face * (c_L + 0.5 * phi * (1.0 - cfl_x) * dC_loc);
            } else {
                int i_down = std::min(nx + 1, i + 1);
                double c_U = fields.C[mesh.cell_idx(i_down, j)];
                double dC_up = c_U - c_R;
                double dC_loc = c_R - c_L;
                double r = (std::abs(dC_loc) > 1.0e-12) ? dC_up / dC_loc : 0.0;
                double phi = InterfaceReconstruction::evaluate_limiter(limiter, r, c_R, c_U, c_L);
                flux_x[mesh.cell_idx(i, j)] = u_face * (c_R - 0.5 * phi * (1.0 - cfl_x) * dC_loc);
            }
        }
    }

    // Calcul des flux sur les faces Y
    std::vector<double> flux_y((nx + 2) * (ny + 2), 0.0);
    for (int j = 1; j <= ny + 1; ++j) {
        for (int i = 1; i <= nx; ++i) {
            double v_face = fields.v[mesh.v_idx(i, j)];
            double c_B = fields.C[mesh.cell_idx(i, j - 1)];
            double c_T = fields.C[mesh.cell_idx(i, j)];
            double cfl_y = std::min(1.0, std::abs(v_face) * dt / dy);

            if (v_face >= 0.0) {
                int j_up = std::max(0, j - 2);
                double c_U = fields.C[mesh.cell_idx(i, j_up)];
                double dC_up = c_B - c_U;
                double dC_loc = c_T - c_B;
                double r = (std::abs(dC_loc) > 1.0e-12) ? dC_up / dC_loc : 0.0;
                double phi = InterfaceReconstruction::evaluate_limiter(limiter, r, c_B, c_U, c_T);
                flux_y[mesh.cell_idx(i, j)] = v_face * (c_B + 0.5 * phi * (1.0 - cfl_y) * dC_loc);
            } else {
                int j_down = std::min(ny + 1, j + 1);
                double c_U = fields.C[mesh.cell_idx(i, j_down)];
                double dC_up = c_U - c_T;
                double dC_loc = c_T - c_B;
                double r = (std::abs(dC_loc) > 1.0e-12) ? dC_up / dC_loc : 0.0;
                double phi = InterfaceReconstruction::evaluate_limiter(limiter, r, c_T, c_U, c_B);
                flux_y[mesh.cell_idx(i, j)] = v_face * (c_T - 0.5 * phi * (1.0 - cfl_y) * dC_loc);
            }
        }
    }

    // Mise à jour conservative directe
    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            int idx = mesh.cell_idx(i, j);
            double fx_in  = flux_x[mesh.cell_idx(i, j)];
            double fx_out = flux_x[mesh.cell_idx(i + 1, j)];
            double fy_in  = flux_y[mesh.cell_idx(i, j)];
            double fy_out = flux_y[mesh.cell_idx(i, j + 1)];

            C_new[idx] = fields.C[idx] - (dt / dx) * (fx_out - fx_in) - (dt / dy) * (fy_out - fy_in);
            C_new[idx] = std::clamp(C_new[idx], 0.0, 1.0);
        }
    }

    fields.C = C_new;
}

void InterfaceTracker::advect_ciam(const Mesh2D& mesh, FlowFields& fields, double dt) {
    int nx = mesh.nx_local;
    int ny = mesh.ny_local;
    double dx = mesh.dx;
    double dy = mesh.dy;

    ReconstructionMethod recon_method = InterfaceReconstruction::parse_reconstruction_method(vof_cfg.reconstruction_method);
    bool x_first = (step_count % 2 == 0);

    // Fonction lambda pour un balayage directionnel X
    auto sweep_x = [&](std::vector<double>& C_in, std::vector<double>& C_out) {
        InterfaceReconstruction::reconstruct(recon_method, mesh, C_in, interface_segments);
        apply_marker_normals_to_segments(mesh, fields, C_in);
        std::vector<double> flux_vol_x((nx + 2) * (ny + 2), 0.0);

        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx + 1; ++i) {
                double u_face = fields.u[mesh.u_idx(i, j)];
                double delta_x = std::abs(u_face) * dt;
                if (delta_x <= 1.0e-14) continue;

                if (u_face > 0.0) {
                    // Donneur cellule i-1
                    int donor_idx = mesh.cell_idx(i - 1, j);
                    double x_face_pos = mesh.xv(i);
                    double box_xmin = x_face_pos - delta_x;
                    double box_xmax = x_face_pos;
                    double box_ymin = mesh.yv(j);
                    double box_ymax = mesh.yv(j + 1);

                    const auto& seg = interface_segments[donor_idx];
                    flux_vol_x[mesh.cell_idx(i, j)] = InterfaceReconstruction::cut_box_area(box_xmin, box_xmax, box_ymin, box_ymax,
                                                                                           seg.nx, seg.ny, seg.alpha);
                } else {
                    // Donneur cellule i
                    int donor_idx = mesh.cell_idx(i, j);
                    double x_face_pos = mesh.xv(i);
                    double box_xmin = x_face_pos;
                    double box_xmax = x_face_pos + delta_x;
                    double box_ymin = mesh.yv(j);
                    double box_ymax = mesh.yv(j + 1);

                    const auto& seg = interface_segments[donor_idx];
                    flux_vol_x[mesh.cell_idx(i, j)] = -InterfaceReconstruction::cut_box_area(box_xmin, box_xmax, box_ymin, box_ymax,
                                                                                            seg.nx, seg.ny, seg.alpha);
                }
            }
        }

        // Raccordement périodique strict des flux géométriques VOF
        if (!mesh.is_boundary_left && mesh.dims[0] == 1) {
            for (int j = 1; j <= ny; ++j) {
                if (fields.u[mesh.u_idx(1, j)] >= 0.0) {
                    flux_vol_x[mesh.cell_idx(1, j)] = flux_vol_x[mesh.cell_idx(nx + 1, j)];
                } else {
                    flux_vol_x[mesh.cell_idx(nx + 1, j)] = flux_vol_x[mesh.cell_idx(1, j)];
                }
            }
        }

        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                int idx = mesh.cell_idx(i, j);
                double f_in  = flux_vol_x[mesh.cell_idx(i, j)];
                double f_out = flux_vol_x[mesh.cell_idx(i + 1, j)];
                double u_in  = fields.u[mesh.u_idx(i, j)];
                double u_out = fields.u[mesh.u_idx(i + 1, j)];

                // Mise à jour conservative 1D avec compensation de divergence
                double denom = dx - dt * (u_out - u_in);
                if (denom > 1.0e-12) {
                    C_out[idx] = (C_in[idx] * dx - (f_out - f_in) / dy) / denom;
                } else {
                    C_out[idx] = C_in[idx] - (f_out - f_in) / (dx * dy);
                }
                C_out[idx] = std::clamp(C_out[idx], 0.0, 1.0);
            }
        }
        MpiComm::sync_cell_scalar(mesh, C_out);
    };

    // Fonction lambda pour un balayage directionnel Y
    auto sweep_y = [&](std::vector<double>& C_in, std::vector<double>& C_out) {
        InterfaceReconstruction::reconstruct(recon_method, mesh, C_in, interface_segments);
        apply_marker_normals_to_segments(mesh, fields, C_in);
        std::vector<double> flux_vol_y((nx + 2) * (ny + 2), 0.0);

        for (int j = 1; j <= ny + 1; ++j) {
            for (int i = 1; i <= nx; ++i) {
                double v_face = fields.v[mesh.v_idx(i, j)];
                double delta_y = std::abs(v_face) * dt;
                if (delta_y <= 1.0e-14) continue;

                if (v_face > 0.0) {
                    // Donneur cellule j-1
                    int donor_idx = mesh.cell_idx(i, j - 1);
                    double y_face_pos = mesh.yv(j);
                    double box_xmin = mesh.xv(i);
                    double box_xmax = mesh.xv(i + 1);
                    double box_ymin = y_face_pos - delta_y;
                    double box_ymax = y_face_pos;

                    const auto& seg = interface_segments[donor_idx];
                    flux_vol_y[mesh.cell_idx(i, j)] = InterfaceReconstruction::cut_box_area(box_xmin, box_xmax, box_ymin, box_ymax,
                                                                                           seg.nx, seg.ny, seg.alpha);
                } else {
                    // Donneur cellule j
                    int donor_idx = mesh.cell_idx(i, j);
                    double y_face_pos = mesh.yv(j);
                    double box_xmin = mesh.xv(i);
                    double box_xmax = mesh.xv(i + 1);
                    double box_ymin = y_face_pos;
                    double box_ymax = y_face_pos + delta_y;

                    const auto& seg = interface_segments[donor_idx];
                    flux_vol_y[mesh.cell_idx(i, j)] = -InterfaceReconstruction::cut_box_area(box_xmin, box_xmax, box_ymin, box_ymax,
                                                                                            seg.nx, seg.ny, seg.alpha);
                }
            }
        }

        // Raccordement périodique strict des flux géométriques VOF en Y
        if (!mesh.is_boundary_bottom && mesh.dims[1] == 1) {
            for (int i = 1; i <= nx; ++i) {
                if (fields.v[mesh.v_idx(i, 1)] >= 0.0) {
                    flux_vol_y[mesh.cell_idx(i, 1)] = flux_vol_y[mesh.cell_idx(i, ny + 1)];
                } else {
                    flux_vol_y[mesh.cell_idx(i, ny + 1)] = flux_vol_y[mesh.cell_idx(i, 1)];
                }
            }
        }

        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                int idx = mesh.cell_idx(i, j);
                double f_in  = flux_vol_y[mesh.cell_idx(i, j)];
                double f_out = flux_vol_y[mesh.cell_idx(i, j + 1)];
                double v_in  = fields.v[mesh.v_idx(i, j)];
                double v_out = fields.v[mesh.v_idx(i, j + 1)];

                double denom = dy - dt * (v_out - v_in);
                if (denom > 1.0e-12) {
                    C_out[idx] = (C_in[idx] * dy - (f_out - f_in) / dx) / denom;
                } else {
                    C_out[idx] = C_in[idx] - (f_out - f_in) / (dx * dy);
                }
                C_out[idx] = std::clamp(C_out[idx], 0.0, 1.0);
            }
        }
        MpiComm::sync_cell_scalar(mesh, C_out);
    };

    std::vector<double> C_star = fields.C;
    std::vector<double> C_final = fields.C;

    if (x_first) {
        // Balayage X puis Y
        sweep_x(fields.C, C_star);
        sweep_y(C_star, C_final);
    } else {
        // Balayage Y puis X
        sweep_y(fields.C, C_star);
        sweep_x(C_star, C_final);
    }

    fields.C = C_final;
}

void InterfaceTracker::advect_weymouth_yue(const Mesh2D& mesh, FlowFields& fields, double dt) {
    int nx = mesh.nx_local;
    int ny = mesh.ny_local;
    double dx = mesh.dx;
    double dy = mesh.dy;
    double cell_area = dx * dy;

    ReconstructionMethod recon_method = InterfaceReconstruction::parse_reconstruction_method(vof_cfg.reconstruction_method);
    bool x_first = (step_count % 2 == 0);

    // 1. Fonction indicatrice de dilatation C_d figée au temps n :
    //    - Incompressible : binaire (Weymouth & Yue, JCP 2010, Eq. 14)
    //    - Compressible   : continue C^n (El Ouafa et al., Fluids 2024, Eq. 8)
    std::vector<double> C_d((nx + 2) * (ny + 2), 0.0);
    for (int j = 0; j <= ny + 1; ++j) {
        for (int i = 0; i <= nx + 1; ++i) {
            int idx = mesh.cell_idx(i, j);
            if (compressible) {
                C_d[idx] = std::clamp(fields.C[idx], 0.0, 1.0);
            } else {
                C_d[idx] = (fields.C[idx] >= 0.5) ? 1.0 : 0.0;
            }
        }
    }

    // Vitesse advectrice : v_adv^{(2)} = (3 v^n - v^{n-1}) / 2 en All-Mach SSP-RK3
    std::vector<double> u_adv_buf, v_adv_buf;
    const std::vector<double>* u_ptr = &fields.u;
    const std::vector<double>* v_ptr = &fields.v;
    if (compressible && enable_ssp_rk3_momentum && fields.has_nm1 &&
        fields.u_nm1.size() == fields.u.size() && fields.v_nm1.size() == fields.v.size()) {
        u_adv_buf.resize(fields.u.size());
        v_adv_buf.resize(fields.v.size());
        for (size_t k = 0; k < fields.u.size(); ++k) {
            u_adv_buf[k] = 1.5 * fields.u[k] - 0.5 * fields.u_nm1[k];
        }
        for (size_t k = 0; k < fields.v.size(); ++k) {
            v_adv_buf[k] = 1.5 * fields.v[k] - 0.5 * fields.v_nm1[k];
        }
        u_ptr = &u_adv_buf;
        v_ptr = &v_adv_buf;
    }
    const std::vector<double>& u_adv = *u_ptr;
    const std::vector<double>& v_adv = *v_ptr;

    // Remplissage des conditions aux limites fantômes pour C
    auto fill_ghost_C = [&](std::vector<double>& c_arr) {
        MpiComm::sync_cell_scalar(mesh, c_arr);
        if (mesh.is_boundary_left) {
            for (int j = 1; j <= ny; ++j) c_arr[mesh.cell_idx(0, j)] = c_arr[mesh.cell_idx(1, j)];
        }
        if (mesh.is_boundary_right) {
            for (int j = 1; j <= ny; ++j) c_arr[mesh.cell_idx(nx + 1, j)] = c_arr[mesh.cell_idx(nx, j)];
        }
        if (mesh.is_boundary_bottom) {
            for (int i = 1; i <= nx; ++i) c_arr[mesh.cell_idx(i, 0)] = c_arr[mesh.cell_idx(i, 1)];
        }
        if (mesh.is_boundary_top) {
            if (bc.top.profile == "JET_INLET") {
                double xc = (bc.top.jet_center > 0.0) ? bc.top.jet_center : 0.5 * mesh.lx;
                double half_w = (bc.top.jet_width > 0.0) ? 0.5 * bc.top.jet_width : 0.04;
                for (int i = 1; i <= nx; ++i) {
                    double x_c = mesh.xc(i);
                    if (std::abs(x_c - xc) <= half_w) {
                        c_arr[mesh.cell_idx(i, ny + 1)] = 0.0;
                    } else {
                        c_arr[mesh.cell_idx(i, ny + 1)] = 1.0;
                    }
                }
            } else {
                for (int i = 1; i <= nx; ++i) c_arr[mesh.cell_idx(i, ny + 1)] = c_arr[mesh.cell_idx(i, ny)];
            }
        }
        if (mesh.is_boundary_left  && mesh.is_boundary_bottom) c_arr[mesh.cell_idx(0, 0)]          = c_arr[mesh.cell_idx(1, 1)];
        if (mesh.is_boundary_right && mesh.is_boundary_bottom) c_arr[mesh.cell_idx(nx + 1, 0)]     = c_arr[mesh.cell_idx(nx, 1)];
        if (mesh.is_boundary_left  && mesh.is_boundary_top)    c_arr[mesh.cell_idx(0, ny + 1)]     = c_arr[mesh.cell_idx(1, ny)];
        if (mesh.is_boundary_right && mesh.is_boundary_top)    c_arr[mesh.cell_idx(nx + 1, ny + 1)] = c_arr[mesh.cell_idx(nx, ny)];
    };

    // 2. Balayage directionnel 1D selon X (Weymouth & Yue, JCP 2010, Eq. 15)
    auto sweep_x = [&](std::vector<double>& C_in, std::vector<double>& C_out, bool clamp_out) {
        fill_ghost_C(C_in);
        InterfaceReconstruction::reconstruct(recon_method, mesh, C_in, interface_segments);
        apply_marker_normals_to_segments(mesh, fields, C_in);
        std::vector<double> f_vol_x((nx + 2) * (ny + 2), 0.0);

        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx + 1; ++i) {
                double u_face = u_adv[mesh.u_idx(i, j)];
                double delta_x = std::abs(u_face) * dt;
                if (delta_x <= 1.0e-14) continue;

                double x_pos = mesh.xv(i);
                if (u_face > 0.0) {
                    int donor_idx = mesh.cell_idx(i - 1, j);
                    const auto& seg = interface_segments[donor_idx];
                    f_vol_x[mesh.cell_idx(i, j)] = InterfaceReconstruction::cut_box_area(
                        x_pos - delta_x, x_pos, mesh.yv(j), mesh.yv(j + 1), seg.nx, seg.ny, seg.alpha);
                } else {
                    int donor_idx = mesh.cell_idx(i, j);
                    const auto& seg = interface_segments[donor_idx];
                    f_vol_x[mesh.cell_idx(i, j)] = -InterfaceReconstruction::cut_box_area(
                        x_pos, x_pos + delta_x, mesh.yv(j), mesh.yv(j + 1), seg.nx, seg.ny, seg.alpha);
                }
            }
        }

        // Raccordement périodique strict des flux géométriques VOF
        if (!mesh.is_boundary_left && mesh.dims[0] == 1) {
            for (int j = 1; j <= ny; ++j) {
                if (u_adv[mesh.u_idx(1, j)] >= 0.0) {
                    f_vol_x[mesh.cell_idx(1, j)] = f_vol_x[mesh.cell_idx(nx + 1, j)];
                } else {
                    f_vol_x[mesh.cell_idx(nx + 1, j)] = f_vol_x[mesh.cell_idx(1, j)];
                }
            }
        }

        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                int idx = mesh.cell_idx(i, j);
                double fx_in  = f_vol_x[mesh.cell_idx(i, j)];
                double fx_out = f_vol_x[mesh.cell_idx(i + 1, j)];
                double u_in   = u_adv[mesh.u_idx(i, j)];
                double u_out  = u_adv[mesh.u_idx(i + 1, j)];

                // Advection conservatrice Weymouth & Yue (JCP 2010, Eq. 15) avec compensation de dilatation 1D
                C_out[idx] = C_in[idx] - (fx_out - fx_in) / cell_area + C_d[idx] * (dt / dx) * (u_out - u_in);
                if (clamp_out) {
                    C_out[idx] = std::clamp(C_out[idx], 0.0, 1.0);
                }
            }
        }
        MpiComm::sync_cell_scalar(mesh, C_out);
    };

    // 3. Balayage directionnel 1D selon Y (Weymouth & Yue, JCP 2010, Eq. 16)
    auto sweep_y = [&](std::vector<double>& C_in, std::vector<double>& C_out, bool clamp_out) {
        fill_ghost_C(C_in);
        InterfaceReconstruction::reconstruct(recon_method, mesh, C_in, interface_segments);
        apply_marker_normals_to_segments(mesh, fields, C_in);
        std::vector<double> f_vol_y((nx + 2) * (ny + 2), 0.0);

        for (int j = 1; j <= ny + 1; ++j) {
            for (int i = 1; i <= nx; ++i) {
                double v_face = v_adv[mesh.v_idx(i, j)];
                double delta_y = std::abs(v_face) * dt;
                if (delta_y <= 1.0e-14) continue;

                double y_pos = mesh.yv(j);
                if (v_face > 0.0) {
                    int donor_idx = mesh.cell_idx(i, j - 1);
                    const auto& seg = interface_segments[donor_idx];
                    f_vol_y[mesh.cell_idx(i, j)] = InterfaceReconstruction::cut_box_area(
                        mesh.xv(i), mesh.xv(i + 1), y_pos - delta_y, y_pos, seg.nx, seg.ny, seg.alpha);
                } else {
                    int donor_idx = mesh.cell_idx(i, j);
                    const auto& seg = interface_segments[donor_idx];
                    f_vol_y[mesh.cell_idx(i, j)] = -InterfaceReconstruction::cut_box_area(
                        mesh.xv(i), mesh.xv(i + 1), y_pos, y_pos + delta_y, seg.nx, seg.ny, seg.alpha);
                }
            }
        }

        // Raccordement périodique strict des flux géométriques VOF en Y
        if (!mesh.is_boundary_bottom && mesh.dims[1] == 1) {
            for (int i = 1; i <= nx; ++i) {
                if (v_adv[mesh.v_idx(i, 1)] >= 0.0) {
                    f_vol_y[mesh.cell_idx(i, 1)] = f_vol_y[mesh.cell_idx(i, ny + 1)];
                } else {
                    f_vol_y[mesh.cell_idx(i, ny + 1)] = f_vol_y[mesh.cell_idx(i, 1)];
                }
            }
        }

        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                int idx = mesh.cell_idx(i, j);
                double fy_in  = f_vol_y[mesh.cell_idx(i, j)];
                double fy_out = f_vol_y[mesh.cell_idx(i, j + 1)];
                double v_in   = v_adv[mesh.v_idx(i, j)];
                double v_out  = v_adv[mesh.v_idx(i, j + 1)];

                // Advection conservatrice Weymouth & Yue (JCP 2010, Eq. 16) avec compensation de dilatation 1D
                C_out[idx] = C_in[idx] - (fy_out - fy_in) / cell_area + C_d[idx] * (dt / dy) * (v_out - v_in);
                if (clamp_out) {
                    C_out[idx] = std::clamp(C_out[idx], 0.0, 1.0);
                }
            }
        }
        MpiComm::sync_cell_scalar(mesh, C_out);
    };

    std::vector<double> C_star = fields.C;
    std::vector<double> C_final = fields.C;

    if (x_first) {
        sweep_x(fields.C, C_star, false);
        sweep_y(C_star, C_final, true);
    } else {
        sweep_y(fields.C, C_star, false);
        sweep_x(C_star, C_final, true);
    }

    fields.C = C_final;
}

void InterfaceTracker::smooth_diffusion(const Mesh2D& mesh, FlowFields& fields) {
    int nx = mesh.nx_local;
    int ny = mesh.ny_local;
    double dx = mesh.dx;
    double dy = mesh.dy;

    fields.C_tilde = fields.C;
    double dtau = 0.2 * std::min(dx * dx, dy * dy);
    std::vector<double> C_next = fields.C_tilde;

    auto apply_neumann_C_tilde = [&]() {
        if (mesh.is_boundary_left)   for (int j = 1; j <= ny; ++j) fields.C_tilde[mesh.cell_idx(0, j)]      = fields.C_tilde[mesh.cell_idx(1, j)];
        if (mesh.is_boundary_right)  for (int j = 1; j <= ny; ++j) fields.C_tilde[mesh.cell_idx(nx + 1, j)] = fields.C_tilde[mesh.cell_idx(nx, j)];
        if (mesh.is_boundary_bottom) for (int i = 0; i <= nx + 1; ++i) fields.C_tilde[mesh.cell_idx(i, 0)]    = fields.C_tilde[mesh.cell_idx(i, 1)];
        if (mesh.is_boundary_top)    for (int i = 0; i <= nx + 1; ++i) fields.C_tilde[mesh.cell_idx(i, ny + 1)] = fields.C_tilde[mesh.cell_idx(i, ny)];
    };

    for (int step = 0; step < diffusion_smoothing_steps; ++step) {
        MpiComm::sync_cell_scalar(mesh, fields.C_tilde);
        apply_neumann_C_tilde();

        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                int idx = mesh.cell_idx(i, j);
                double lap_x = (fields.C_tilde[mesh.cell_idx(i + 1, j)] - 2.0 * fields.C_tilde[idx] + fields.C_tilde[mesh.cell_idx(i - 1, j)]) / (dx * dx);
                double lap_y = (fields.C_tilde[mesh.cell_idx(i, j + 1)] - 2.0 * fields.C_tilde[idx] + fields.C_tilde[mesh.cell_idx(i, j - 1)]) / (dy * dy);
                C_next[idx] = fields.C_tilde[idx] + dtau * (lap_x + lap_y);
            }
        }
        fields.C_tilde = C_next;
    }
    MpiComm::sync_cell_scalar(mesh, fields.C_tilde);
    apply_neumann_C_tilde();
}

} // namespace covof
