#pragma once

#include "Mesh.hpp"
#include <vector>

namespace covof {

struct MGLevel2D {
    int nx_global = 0;
    int ny_global = 0;
    int nx_local = 0;
    int ny_local = 0;
    int i_offset = 0;
    int j_offset = 0;
    double dx = 0.0;
    double dy = 0.0;

    MPI_Comm comm = MPI_COMM_NULL;
    int num_procs = 1;
    int rank_left = MPI_PROC_NULL;
    int rank_right = MPI_PROC_NULL;
    int rank_bottom = MPI_PROC_NULL;
    int rank_top = MPI_PROC_NULL;
    bool is_boundary_left = false;
    bool is_boundary_right = false;
    bool is_boundary_bottom = false;
    bool is_boundary_top = false;

    bool coarsen_x = false;
    bool coarsen_y = false;

    // 5-point cell operator (1-based (i,j) -> (j-1)*nx_local + (i-1))
    std::vector<double> aW, aE, aS, aN, aP;
    std::vector<double> b, r;
    // Solution with 1-cell halo corona ((nx_local + 2) * (ny_local + 2))
    std::vector<double> x;

    // Preallocated MPI buffers (Zero-Allocation per V-cycle)
    std::vector<double> s_left, r_left, s_right, r_right;
    std::vector<double> s_bot, r_bot, s_top, r_top;

    inline int cidx(int i, int j) const { return (j - 1) * nx_local + (i - 1); }
    inline int hidx(int i, int j) const { return j * (nx_local + 2) + i; }

    void exchange_halos() const;
};

/**
 * @brief Solveur et préconditionneur Multigrille Géométrique 2D (V-cycle MPI)
 * - Semi-grossissement global sur axes pairs
 * - Lissage Red-Black Gauss-Seidel (parité globale invariante MPI)
 * - Restriction conservative par volumes finis & prolongation constante par blocs
 */
class Multigrid2D {
public:
    int n_levels = 0;
    int nu_pre = 2;
    int nu_post = 2;
    int coarse_sweeps = 16;
    double omega = 1.0;
    bool zero_mean = false;
    bool is_init = false;

    mutable std::vector<MGLevel2D> lvl;

    void destroy();
    void init(const Mesh2D& fine_mesh, int max_levels_in, int nu_pre_in,
              int nu_post_in, int coarse_sweeps_in, double omega_in, bool zero_mean_in);

    void update_operator(const std::vector<double>& aW, const std::vector<double>& aE,
                         const std::vector<double>& aS, const std::vector<double>& aN,
                         const std::vector<double>& aP);

    void vcycle(const std::vector<double>& rhs, std::vector<double>& sol_halo,
                int n_cycles = 1, bool zero_init = true) const;

private:
    void rb_gs_smooth(int l, int n_sweeps, double w, bool skip_first_sync) const;
    void compute_residual_and_restrict(int l) const;
    void prolongate_and_add(int l_coarse, int l_fine) const;
    void vcycle_recursive(int l, bool is_zero) const;
};

/**
 * @brief Lisseur Red-Black 5-points générique sur domaine 2D quelconque (u, v ou p)
 */
void rb_gs_5pt_2d(const Mesh2D& mesh, int nx_loc, int ny_loc,
                  const std::vector<double>& aW, const std::vector<double>& aE,
                  const std::vector<double>& aS, const std::vector<double>& aN,
                  const std::vector<double>& aP, const std::vector<double>& rhs,
                  std::vector<double>& sol_halo, int n_sweeps, double omega,
                  void (*sync_fn)(const Mesh2D&, std::vector<double>&),
                  int (*idx_fn)(const Mesh2D&, int, int), bool need_sync);

} // namespace covof
