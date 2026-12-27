#pragma once

#include "Mesh.hpp"
#include "Field.hpp"
#include "Types.hpp"
#include <functional>
#include <string>
#include <vector>

namespace covof {

/**
 * @brief Particule lagrangienne volumique pour transport scalaire VSM-CVI (Palier P1)
 */
struct VsmParticle {
    double x = 0.0;      ///< Abscisse lagrangienne [m]
    double y = 0.0;      ///< Ordonnée lagrangienne [m]
    double phi = 0.0;    ///< Valeur scalaire portée par la particule
    double wx = 0.0;     ///< Largeur de la boîte associée selon X [m]
    double wy = 0.0;     ///< Hauteur de la boîte associée selon Y [m]
    int cell_i = 1;      ///< Indice local X de la cellule hôte (1..nx_local)
    int cell_j = 1;      ///< Indice local Y de la cellule hôte (1..ny_local)
    bool active = true;  ///< Indicateur d'activité
};

struct CombinedP2GDiagnostics {
    std::vector<double> adv_out_bottom; ///< Flux advectif sortant [S*m] au lit y=0 pendant le pas (taille nx_ghost)
    std::vector<double> num_acc;        ///< Numérateur P2G par cellule
    std::vector<double> den_acc;        ///< Dénominateur (aire couverte) P2G par cellule
};

/**
 * @brief Solveur hybride VSM (Volume-of-fluid Sub-Mesh) + CVI H(div)-conforme
 *        pour l'équation d'advection-diffusion scalaire à grand nombre de Péclet.
 *        Référence : Trouette, Atallah & Vincent (Acta Mech. 2020 ; HAL hal-03129042, 2021).
 */
class ScalarVsmSolver {
public:
    std::vector<VsmParticle> particles;
    long long last_reseeding_ops = 0;

    // État P2G mémorisé pour la rétroprojection FLIP conservative par recouvrement exact
    mutable std::vector<double> last_num_acc;
    mutable std::vector<double> last_den_acc;
    mutable std::vector<double> last_vol_p2g;
    mutable std::vector<int> last_active_mask;

    ScalarVsmSolver() = default;

    /**
     * @brief Ensemencement initial régulier P x P par cellule depuis une fonction analytique (ou champ grille)
     */
    void init_particles(const Mesh2D& mesh, const VsmConfig& vsm_cfg,
                        const std::function<double(double, double)>& init_fn);

    void init_particles_from_field(const Mesh2D& mesh, const VsmConfig& vsm_cfg,
                                   const std::vector<double>& phi);

    /**
     * @brief Advection lagrangienne RK2 (Heun ordre 2) avec CVI H(div)-conforme ou bilinéaire Q1
     */
    void advect_rk2(const Mesh2D& mesh, const VsmConfig& vsm_cfg, const DomainBC& bc,
                    const FlowFields& fields_stage1, const FlowFields& fields_stage2, double dt,
                    bool keep_bottom_overlapping = false);

    /**
     * @brief Migration parallèle MPI en 2 passes (X puis Y) et repliement périodique
     */
    void migrate_mpi(const Mesh2D& mesh, const DomainBC& bc);

    /**
     * @brief Projection conservative Particules -> Grille (P2G) par recouvrement exact de boîtes sur stencil 3x3
     */
    void project_to_grid(const Mesh2D& mesh, const DomainBC& bc,
                         const std::vector<double>& phi_fallback,
                         std::vector<double>& phi_star) const;

    /**
     * @brief Mise à jour incrémentale FLIP des particules après étape de diffusion eulérienne
     */
    void update_particles_flip(const Mesh2D& mesh, const DomainBC& bc,
                               const std::vector<double>& phi_star,
                               const std::vector<double>& phi_np1);

    /**
     * @brief Élagage et ré-ensemencement (NONE, SUBQUADRANT_2X2, CELL_R1_R2)
     */
    long long prune_and_reseed(const Mesh2D& mesh, const VsmConfig& vsm_cfg,
                               const std::vector<double>& phi_grid);

    /**
     * @brief Applique les conditions aux limites scalaires (réutilisation des CL thermiques T_type / T_val)
     */
    static void apply_scalar_bc(const Mesh2D& mesh, const DomainBC& bc, std::vector<double>& phi);

    /**
     * @brief Résout une étape de diffusion pure implicite (Euler implicite theta=1 ou Crank-Nicolson theta=0.5)
     */
    static void solve_diffusion(const Mesh2D& mesh, const DomainBC& bc,
                                double gamma, double dt, double theta,
                                std::vector<double>& phi);

    /**
     * @brief Solveur eulérien de référence pour comparaison P1 ("EULERIAN_UPWIND", "EULERIAN_TVD")
     */
    static void solve_eulerian_ade(const Mesh2D& mesh, const DomainBC& bc,
                                   const FlowFields& fields, double gamma, double dt,
                                   const std::string& scheme, std::vector<double>& phi);

    /**
     * @brief Avance d'un pas de temps complet par splitting (SOS ou STRANG)
     */
    void step(const Mesh2D& mesh, const VsmConfig& vsm_cfg, const DomainBC& bc,
              const FlowFields& fields_n, const FlowFields& fields_np1,
              double gamma, double dt, std::vector<double>& phi);

    /**
     * @brief Export VTK Legacy ASCII POLYDATA du nuage de particules scalaires
     */
    void write_vtk(const Mesh2D& mesh, const std::string& output_dir,
                   const std::string& case_name, int step) const;

    // --- Extensions Palier P2 : couplage Navier-Stokes + VOF + Brinkman + sources ---
    static double eval_boundary_scalar(const BoundaryCondition& bcs, double coord);
    static double eval_volumetric_sources(const ScalarTransportConfig& s_cfg, double x, double y, double t);
    static void apply_scalar_bc_cfg(const Mesh2D& mesh, const DomainBC& bc, std::vector<double>& phi);
    static void compute_active_mask(const Mesh2D& mesh, const FlowFields& fields,
                                    const ScalarTransportConfig& s_cfg, bool enable_two_phase,
                                    std::vector<int>& active_mask,
                                    const BiofilmConfig* bio_cfg = nullptr);
    static void solve_diffusion_coupled(const Mesh2D& mesh, const DomainBC& bc,
                                        const ScalarTransportConfig& s_cfg,
                                        const std::vector<int>& active_mask,
                                        double t_mid, double dt, double theta,
                                        std::vector<double>& phi,
                                        const std::vector<double>* gamma_field = nullptr,
                                        const BiofilmConfig* bio_cfg = nullptr,
                                        const std::vector<double>* B_field = nullptr);
    static void solve_eulerian_ade_coupled(const Mesh2D& mesh, const DomainBC& bc,
                                           const ScalarTransportConfig& s_cfg,
                                           const FlowFields& fields,
                                           const std::vector<int>& active_mask,
                                           double t_mid, double dt,
                                           const std::string& scheme,
                                           std::vector<double>& phi,
                                           const std::vector<double>* gamma_field = nullptr,
                                           const BiofilmConfig* bio_cfg = nullptr,
                                           const std::vector<double>* B_field = nullptr);
    void step_coupled(const Mesh2D& mesh, const VsmConfig& vsm_cfg,
                      const ScalarTransportConfig& s_cfg, const DomainBC& bc,
                      bool enable_two_phase, const FlowFields& fields_n,
                      const FlowFields& fields_np1, double t_n, double dt,
                      std::vector<double>& phi,
                      const TurbulenceConfig* turb_cfg = nullptr,
                      CombinedP2GDiagnostics* combined_diag = nullptr,
                      const BiofilmConfig* bio_cfg = nullptr,
                      bool allow_bio_reaction = true);

    // --- Extensions Palier P3 : sédiments avec vitesse de chute w_s et flux au lit ---
    static double compute_settling_velocity(const SedimentConfig& sed_cfg, double s_val);
    static DomainBC make_sediment_bc(const DomainBC& bc);
    static ScalarTransportConfig to_scalar_transport_config(const SedimentConfig& sed_cfg);
    static void solve_vertical_settling_and_bed(const Mesh2D& mesh, const DomainBC& bc_s,
                                                const SedimentConfig& sed_cfg,
                                                FlowFields& fields,
                                                const std::vector<int>& active_mask,
                                                double gy, double dt,
                                                std::vector<double>& S,
                                                const TurbulenceConfig* turb_cfg = nullptr);
    void step_sediment(const Mesh2D& mesh, const VsmConfig& vsm_cfg,
                       const SedimentConfig& sed_cfg, const DomainBC& bc,
                       bool enable_two_phase, double gy,
                       const FlowFields& fields_n, FlowFields& fields_np1,
                       double t_n, double dt, std::vector<double>& S,
                       const TurbulenceConfig* turb_cfg = nullptr,
                       const BiofilmConfig* bio_cfg = nullptr);

    void apply_eulerian_delta_to_particles(const Mesh2D& mesh, const VsmConfig& vsm_cfg,
                                           const SedimentConfig& sed_cfg, bool enable_two_phase,
                                           const FlowFields& fields,
                                           const std::vector<double>& s_pre,
                                           const std::vector<double>& s_post,
                                           const BiofilmConfig* bio_cfg = nullptr);
};

} // namespace covof
