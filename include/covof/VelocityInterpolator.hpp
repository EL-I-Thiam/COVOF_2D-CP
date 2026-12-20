#pragma once

#include "Mesh.hpp"
#include "Field.hpp"
#include <algorithm>
#include <cmath>
#include <vector>

namespace covof {

/**
 * @brief Utilitaires d'interpolation sur grille décalée MAC :
 *        - CVI H(div)-conforme Variante B (Wang et al. 2015 ; Pusok et al. 2017)
 *        - Interpolation bilinéaire Q1 standard sur boîtes décalées MAC
 *        - Interpolation bilinéaire cell-centered sur le halo 1-cellule (pour G2P)
 */
class VelocityInterpolator {
public:
    static inline void cvi(const Mesh2D& mesh, const FlowFields& fields,
                           double xp, double yp, double& up, double& vp) {
        if (!std::isfinite(xp) || !std::isfinite(yp)) {
            up = 0.0;
            vp = 0.0;
            return;
        }

        const int nx = mesh.nx_local;
        const int ny = mesh.ny_local;
        const double dx = mesh.dx;
        const double dy = mesh.dy;

        int i = static_cast<int>(std::floor((xp - mesh.xu(1)) / dx)) + 1;
        int j = static_cast<int>(std::floor((yp - mesh.yv(1)) / dy)) + 1;
        i = std::clamp(i, 1, nx);
        j = std::clamp(j, 1, ny);

        const int j_u = (yp < mesh.yc(j)) ? (j - 1) : j;
        const int i_v = (xp < mesh.xc(i)) ? (i - 1) : i;

        const double xi_u  = std::clamp((xp - mesh.xu(i))   / dx, 0.0, 1.0);
        const double eta_u = std::clamp((yp - mesh.yc(j_u)) / dy, 0.0, 1.0);
        const double xi_v  = std::clamp((xp - mesh.xc(i_v)) / dx, 0.0, 1.0);
        const double eta_v = std::clamp((yp - mesh.yv(j))   / dy, 0.0, 1.0);

        const double u_sw = fields.u[mesh.u_idx(i,     j_u    )];
        const double u_se = fields.u[mesh.u_idx(i + 1, j_u    )];
        const double u_nw = fields.u[mesh.u_idx(i,     j_u + 1)];
        const double u_ne = fields.u[mesh.u_idx(i + 1, j_u + 1)];

        const double v_sw = fields.v[mesh.v_idx(i_v,     j    )];
        const double v_se = fields.v[mesh.v_idx(i_v + 1, j    )];
        const double v_nw = fields.v[mesh.v_idx(i_v,     j + 1)];
        const double v_ne = fields.v[mesh.v_idx(i_v + 1, j + 1)];

        const double du_s = u_se - u_sw;
        const double du_n = u_ne - u_nw;
        const double dv_w = v_nw - v_sw;
        const double dv_e = v_ne - v_se;

        const double u_bilin = (1.0 - eta_u) * ((1.0 - xi_u) * u_sw + xi_u * u_se)
                             +        eta_u  * ((1.0 - xi_u) * u_nw + xi_u * u_ne);
        const double v_bilin = (1.0 - xi_v)  * ((1.0 - eta_v) * v_sw + eta_v * v_nw)
                             +        xi_v   * ((1.0 - eta_v) * v_se + eta_v * v_ne);

        const double corr_u = 0.5 * (dx / dy) * xi_u  * (1.0 - xi_u)  * (dv_e - dv_w);
        const double corr_v = 0.5 * (dy / dx) * eta_v * (1.0 - eta_v) * (du_n - du_s);

        up = u_bilin + corr_u;
        vp = v_bilin + corr_v;
    }

    static inline void bilinear(const Mesh2D& mesh, const FlowFields& fields,
                                double xp, double yp, double& up, double& vp) {
        if (!std::isfinite(xp) || !std::isfinite(yp)) {
            up = 0.0;
            vp = 0.0;
            return;
        }

        const int nx = mesh.nx_local;
        const int ny = mesh.ny_local;
        const double dx = mesh.dx;
        const double dy = mesh.dy;

        int i = static_cast<int>(std::floor((xp - mesh.xu(1)) / dx)) + 1;
        int j = static_cast<int>(std::floor((yp - mesh.yv(1)) / dy)) + 1;
        i = std::clamp(i, 1, nx);
        j = std::clamp(j, 1, ny);

        const int j_u = (yp < mesh.yc(j)) ? (j - 1) : j;
        const int i_v = (xp < mesh.xc(i)) ? (i - 1) : i;

        const double xi_u  = std::clamp((xp - mesh.xu(i))   / dx, 0.0, 1.0);
        const double eta_u = std::clamp((yp - mesh.yc(j_u)) / dy, 0.0, 1.0);
        const double xi_v  = std::clamp((xp - mesh.xc(i_v)) / dx, 0.0, 1.0);
        const double eta_v = std::clamp((yp - mesh.yv(j))   / dy, 0.0, 1.0);

        const double u_sw = fields.u[mesh.u_idx(i,     j_u    )];
        const double u_se = fields.u[mesh.u_idx(i + 1, j_u    )];
        const double u_nw = fields.u[mesh.u_idx(i,     j_u + 1)];
        const double u_ne = fields.u[mesh.u_idx(i + 1, j_u + 1)];

        const double v_sw = fields.v[mesh.v_idx(i_v,     j    )];
        const double v_se = fields.v[mesh.v_idx(i_v + 1, j    )];
        const double v_nw = fields.v[mesh.v_idx(i_v,     j + 1)];
        const double v_ne = fields.v[mesh.v_idx(i_v + 1, j + 1)];

        up = (1.0 - eta_u) * ((1.0 - xi_u) * u_sw + xi_u * u_se)
           +        eta_u  * ((1.0 - xi_u) * u_nw + xi_u * u_ne);
        vp = (1.0 - xi_v)  * ((1.0 - eta_v) * v_sw + eta_v * v_nw)
           +        xi_v   * ((1.0 - eta_v) * v_se + eta_v * v_ne);
    }

    static inline double scalar_cell_bilinear(const Mesh2D& mesh, const std::vector<double>& phi,
                                              double xp, double yp) {
        if (!std::isfinite(xp) || !std::isfinite(yp) || phi.empty()) return 0.0;

        const int nx = mesh.nx_local;
        const int ny = mesh.ny_local;
        const double dx = mesh.dx;
        const double dy = mesh.dy;

        int i0 = static_cast<int>(std::floor((xp - mesh.xc(0)) / dx));
        int j0 = static_cast<int>(std::floor((yp - mesh.yc(0)) / dy));
        i0 = std::clamp(i0, 0, nx);
        j0 = std::clamp(j0, 0, ny);

        const double xi  = std::clamp((xp - mesh.xc(i0)) / dx, 0.0, 1.0);
        const double eta = std::clamp((yp - mesh.yc(j0)) / dy, 0.0, 1.0);

        const double f_sw = phi[mesh.cell_idx(i0,     j0    )];
        const double f_se = phi[mesh.cell_idx(i0 + 1, j0    )];
        const double f_nw = phi[mesh.cell_idx(i0,     j0 + 1)];
        const double f_ne = phi[mesh.cell_idx(i0 + 1, j0 + 1)];

        return (1.0 - eta) * ((1.0 - xi) * f_sw + xi * f_se)
             +        eta  * ((1.0 - xi) * f_nw + xi * f_ne);
    }
};

} // namespace covof
