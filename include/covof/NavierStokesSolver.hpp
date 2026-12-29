#pragma once

#include "Mesh.hpp"
#include "Field.hpp"
#include "Config.hpp"
#include "CSRMatrix.hpp"
#include "Multigrid2D.hpp"
#include "EOS.hpp"
#include <vector>

namespace covof {
class LinearSolverBase;
class PreconditionerBase;

/**
 * @brief Opérateur couplé monolithique pour Navier-Stokes diphasique
 * Implémente l'action du système point-selle A * x et la construction du second membre b.
 */
class NavierStokesSolver {
public:
    Mesh2D mesh;
    DomainBC bc;
    // Déclaration de variable typée
    bool enable_two_phase = false;
    bool enable_convection = true;
    std::string convective_scheme = "UPWIND";
    std::string viscosity_model = "CONSTANT";
    std::string viscous_model = "NEWTONIAN";
    // Déclaration de variable typée
    bool enable_energy = false;
    // Déclaration de variable typée
    double gx = 0.0;
    // Déclaration de variable typée
    double gy = 0.0;
    // Déclaration de variable typée
    double beta = 3.33e-3;
    // Déclaration de variable typée
    double T_ref = 0.0;
    // Déclaration de variable typée
    double Cp = 1006.0;
    // Déclaration de variable typée
    double k_thermal = 0.026;
    // Déclaration de variable typée
    double Ra = 1.0e5;
    // Déclaration de variable typée
    double Pr = 0.71;
    // Déclaration de variable typée
    std::string solver_type = "AUGMENTED_LAGRANGIAN";
    std::string precond_type = "JACOBI";
    SolverOptions::MultigridOptions mg_cfg;
    std::string time_scheme = "EULER"; ///< "EULER", "GEAR", "BDF2"
    std::string convective_linearization = "PICARD"; ///< "PICARD", "ADAMS_BASHFORTH", "AB2", "NEWTON"
    // Déclaration de variable typée
    double r_al = 500.0;
    bool adaptative_al = false;
    double k_aal = 100.0;
    double uzawa_tol = 1.0e-12;
    double l0_ref = 0.0;
    double t0_ref = 0.0;
    double u0_ref = 0.0;
    double p0_ref = 0.0;
    std::string aal_mode = "PHYSICAL";
    double sigma_surf = 0.0;
    // Déclaration de variable typée
    int uzawa_iter = 1;
    // Formulation compressible / All-Mach (Fluids 2024)
    bool compressible = false;
    bool enable_ssp_rk3_momentum = false;
    FluidProperties fluid1;
    FluidProperties fluid2;
    SedimentConfig sediment;
    TurbulenceConfig turbulence;
    BiofilmConfig biofilm;
    // Déclaration de variable typée
    std::vector<Obstacle> obstacles;

    inline double effective_beta_s() const {
        return (sediment.beta_s >= 0.0)
                   ? sediment.beta_s
                   : ((fluid1.rho > 0.0) ? (sediment.rho_s - fluid1.rho) / fluid1.rho : 0.0);
    }

    inline double laminar_mu_cell(const FlowFields& f, int idx) const {
        return (!f.mu_t.empty()) ? std::max(1.0e-12, f.mu[idx] - f.mu_t[idx]) : f.mu[idx];
    }

    inline bool is_monolithic() const {
        return (solver_type == "MONOLITHIC");
    }

    inline bool is_gear() const {
        return (time_scheme == "GEAR" || time_scheme == "BDF2");
    }

    inline bool is_newton_convection() const {
        return (enable_convection && convective_linearization == "NEWTON");
    }

    inline bool is_augmented_lagrangian() const {
        return (solver_type == "AUGMENTED_LAGRANGIAN" || solver_type == "AAL" ||
                solver_type == "C-AAL" || solver_type == "CAAL" ||
                solver_type == "ADAPTATIVE_AUGMENTED_LAGRANGIAN" ||
                solver_type == "ADAPTIVE_AUGMENTED_LAGRANGIAN");
    }

    inline bool is_caal() const {
        return (solver_type == "C-AAL" || solver_type == "CAAL" || solver_type == "COMPRESSIBLE_AAL");
    }

    inline bool is_aal_incompressible() const {
        return (solver_type == "AAL" || solver_type == "ADAPTATIVE_AUGMENTED_LAGRANGIAN" ||
                solver_type == "ADAPTIVE_AUGMENTED_LAGRANGIAN");
    }

    inline bool is_standard_projection() const {
        return (solver_type == "STANDARD_PROJECTION" || solver_type == "PROJECTION");
    }

    inline bool is_cell_in_obstacle(int i, int j) const {
        double x = mesh.xc(i);
        double y = mesh.yc(j);
        return is_point_in_obstacle(x, y);
    }

    inline double get_cell_obstacle_perm(int i, int j) const {
        const double x = mesh.xc(i);
        const double y = mesh.yc(j);
        for (const auto& obs : obstacles) {
            if (point_in_single_obstacle(obs, x, y)) return obs.permeability;
        }
        return 0.0;
    }

    inline bool is_point_in_obstacle(double x, double y) const {
        for (const auto& obs : obstacles) {
            if (point_in_single_obstacle(obs, x, y)) return true;
        }
        return false;
    }

    inline bool is_u_face_in_obstacle(int i, int j) const {
        return is_point_in_obstacle(mesh.xu(i), mesh.yc(j));
    }

    inline double get_u_obstacle_perm(int i, int j) const {
        const double x = mesh.xu(i);
        const double y = mesh.yc(j);
        for (const auto& obs : obstacles) {
            if (point_in_single_obstacle(obs, x, y)) return obs.permeability;
        }
        return 0.0;
    }

    inline bool is_v_face_in_obstacle(int i, int j) const {
        return is_point_in_obstacle(mesh.xc(i), mesh.yv(j));
    }

    inline double get_v_obstacle_perm(int i, int j) const {
        const double x = mesh.xc(i);
        const double y = mesh.yv(j);
        for (const auto& obs : obstacles) {
            if (point_in_single_obstacle(obs, x, y)) return obs.permeability;
        }
        return 0.0;
    }

    inline bool has_bottom_rough_log_wall() const {
        return (turbulence.enabled &&
                turbulence.wall_stress_model == "LOG_LAW" &&
                turbulence.roughness_ks > 0.0);
    }

    inline double bottom_rough_log_coeff(const FlowFields& f_ref, int i) const {
        const double rho_u = f_ref.rho_u[mesh.u_idx(i, 1)];
        const double du = std::abs(f_ref.u[mesh.u_idx(i, 1)] - bc.bottom.u_val);
        return rho_u * nikuradse_log_coeff(mesh.dy, turbulence.roughness_ks) * du * mesh.dx;
    }

    inline double get_cell_brinkman_inv_perm(const FlowFields& f, int i, int j) const {
        double inv_k = 0.0;
        if (is_cell_in_obstacle(i, j)) {
            const double p_obs = get_cell_obstacle_perm(i, j);
            if (p_obs > 1.0e-12) inv_k += 1.0 / p_obs;
        }
        if (biofilm.enabled && !f.inv_K.empty()) {
            inv_k += std::max(0.0, f.inv_K[mesh.cell_idx(i, j)]);
        }
        return inv_k;
    }

    inline double get_u_brinkman_coeff(const FlowFields& f, int i, int j, double dvol) const {
        double inv_k = 0.0;
        if (!obstacles.empty() && is_u_face_in_obstacle(i, j)) {
            const double p_obs = get_u_obstacle_perm(i, j);
            if (p_obs > 1.0e-12) inv_k += 1.0 / p_obs;
        }
        if (biofilm.enabled && !f.inv_K.empty()) {
            const double ik_w = f.inv_K[mesh.cell_idx(i - 1, j)];
            const double ik_e = f.inv_K[mesh.cell_idx(i, j)];
            inv_k += 0.5 * (std::max(0.0, ik_w) + std::max(0.0, ik_e));
        }
        if (inv_k <= 0.0) return 0.0;
        const double mu_u = 0.5 * (laminar_mu_cell(f, mesh.cell_idx(i - 1, j)) +
                                   laminar_mu_cell(f, mesh.cell_idx(i, j)));
        return mu_u * inv_k * dvol;
    }

    inline double get_v_brinkman_coeff(const FlowFields& f, int i, int j, double dvol) const {
        double inv_k = 0.0;
        if (!obstacles.empty() && is_v_face_in_obstacle(i, j)) {
            const double p_obs = get_v_obstacle_perm(i, j);
            if (p_obs > 1.0e-12) inv_k += 1.0 / p_obs;
        }
        if (biofilm.enabled && !f.inv_K.empty()) {
            const double ik_s = f.inv_K[mesh.cell_idx(i, j - 1)];
            const double ik_n = f.inv_K[mesh.cell_idx(i, j)];
            inv_k += 0.5 * (std::max(0.0, ik_s) + std::max(0.0, ik_n));
        }
        if (inv_k <= 0.0) return 0.0;
        const double mu_v = 0.5 * (laminar_mu_cell(f, mesh.cell_idx(i, j - 1)) +
                                   laminar_mu_cell(f, mesh.cell_idx(i, j)));
        return mu_v * inv_k * dvol;
    }

    // Dimensions locales des inconnues propres (sans duplication)
    int n_owned_u = 0;
    // Déclaration de variable typée
    int n_owned_v = 0;
    // Déclaration de variable typée
    int n_owned_p = 0;
    // Déclaration de variable typée
    int n_owned_total = 0;

    // Matrice bloc locale pour le préconditionnement (CSR)
    CSRMatrix Fuu;
    CSRMatrix Fvv;
    CSRMatrix SchurLaplace;
    // Couplages inter-rangs MPI / périodiques aux frontières des sous-domaines
    std::vector<double> u_bnd_W, u_bnd_E, u_bnd_S, u_bnd_N;
    std::vector<double> v_bnd_W, v_bnd_E, v_bnd_S, v_bnd_N;
    std::vector<double> schur_bnd_W, schur_bnd_E, schur_bnd_S, schur_bnd_N;
    // Stencils 5-points structurés (pour GMG 2D, RB-SSOR et PCD)
    std::vector<double> u_aW, u_aE, u_aS, u_aN, u_aP;
    std::vector<double> v_aW, v_aE, v_aS, v_aN, v_aP;
    std::vector<double> schur_aW, schur_aE, schur_aS, schur_aN, schur_aP;
    std::vector<double> pcd_aW, pcd_aE, pcd_aS, pcd_aN, pcd_aP;
    std::vector<double> mg_aW, mg_aE, mg_aS, mg_aN, mg_aP;
    Multigrid2D schur_mg, pcd_mg, u_mg, v_mg;
    // Déclaration de variable typée
    std::vector<double> diag_u;
    // Déclaration de variable typée
    std::vector<double> diag_v;
    // Déclaration de variable typée
    std::vector<double> diag_p;

    mutable FlowFields tf_scratch;
    mutable std::vector<double> div_cell_scratch;
    std::vector<double> u_aP_halo_scratch;
    std::vector<double> v_aP_halo_scratch;

    // Calcul et assignation numérique
    NavierStokesSolver() = default;

    /**
     * @brief Initialise les indexations et structures locales
     */
    void init(const Mesh2D& m, const Config& cfg);

    /**
     * @brief Applique l'opérateur couplé global : y = A(x) avec communications MPI
     */
    void apply_system_matrix(const FlowFields& fields_old, double dt,
                             const std::vector<double>& x, std::vector<double>& y) const;

    /**
     * @brief Construit le second membre b = rhs du système monolithique
     */
    void assemble_rhs(const FlowFields& fields, double dt, std::vector<double>& rhs) const;

    /**
     * @brief Construit les matrices locales des blocs Fuu, Fvv et du complément de Schur pour le préconditionneur
     */
    void assemble_preconditioner_blocks(const FlowFields& fields, double dt);

    /**
     * @brief Applique le couplage hors-diagonale F_uv sur rhs_u (rhs_u -= F_uv * r_v) pour BGS supérieur
     */
    void apply_Fuv(const FlowFields& fields, const std::vector<double>& rv_halo, std::vector<double>& rhs_u) const;

    /**
     * @brief Opérateur convectif scalaire N_p^(1) dans l'espace de pression pour PCD (El Ouafa C&F 2023 Éq. 21c)
     */
    void apply_Np(const FlowFields& fields, const std::vector<double>& phi_halo, std::vector<double>& np_out) const;

    /**
     * @brief Convertit les champs décalés (u, v, p) en vecteur 1D distribué
     */
    void pack_vector(const FlowFields& fields, std::vector<double>& vec) const;

    /**
     * @brief Déballe le vecteur 1D distribué dans les champs décalés (u, v, p)
     */
    void unpack_vector(const std::vector<double>& vec, FlowFields& fields, bool homogeneous = false) const;

    /**
     * @brief Calcule le champ de pénalité adaptatif r(t, M) (Vincent et al. 2004, Éq. 14)
     */
    void compute_adaptative_r_al(FlowFields& fields, double dt) const;

    /**
     * @brief Met à jour le champ de pression via le Lagrangien augmenté (C-AAL compressible ou incompressible)
     */
    void update_pressure_al(FlowFields& fields, double dt = 0.0) const;

    /**
     * @brief Résout un pas de temps par la méthode de Projection Standard (Chorin-Temam)
     * 1. Prédiction visqueuse u* sans pression
     * 2. Équation de Poisson pour la pression : div(1/rho grad p) = 1/dt div(u*)
     * 3. Projection / correction de vitesse : u^{n+1} = u* - dt/rho grad p
     */
    int solve_standard_projection(FlowFields& fields, double dt,
                                 const LinearSolverBase& linear_solver,
                                 const PreconditionerBase& precond);

    /**
     * @brief Résout l'équation de transport-diffusion de la température T^{n+1}
     */
    void solve_energy(FlowFields& fields, double dt) const;

    /**
     * @brief Advection inertielle SSP-RK3 préservant la quantité de mouvement (Étape 1 Fluids 2024)
     */
    void advect_ssp_rk3_momentum(FlowFields& fields, double dt) const;

    /**
     * @brief Résout l'équation de l'énergie totale (rho*e)^{n+1} (Étape 7 Fluids 2024, Éq. 13)
     */
    void solve_total_energy(FlowFields& fields, double dt) const;

    /**
     * @brief Calcule le nombre de Nusselt moyen sur la paroi chaude (x = 0)
     */
    double compute_mean_nusselt_hot_wall(const FlowFields& fields) const;

    // Convertisseurs d'indices locaux
    inline int local_u_dof(int i, int j) const {
        // Retour de fonction
        return (j - 1) * (mesh.nx_local + (mesh.is_boundary_right ? 1 : 0)) + (i - 1);
    }
    inline int local_v_dof(int i, int j) const {
        // Retour de fonction
        return (j - 1) * mesh.nx_local + (i - 1);
    }
    inline int local_p_dof(int i, int j) const {
        // Retour de fonction
        return (j - 1) * mesh.nx_local + (i - 1);
    }
};

} // namespace covof
