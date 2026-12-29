#pragma once

#include "Mesh.hpp"
#include "Field.hpp"
#include "Config.hpp"
#include "InterfaceReconstruction.hpp"
#include "InterfaceMarkers.hpp"

namespace covof {
/**
 * @brief Module de capture d'interface et de calcul de la tension de surface (Modèle CSF)
 */
class InterfaceTracker {
public:
    FluidProperties fluid1;
    FluidProperties fluid2;
    // Déclaration de variable typée
    double sigma = 0.0;
    // Déclaration de variable typée
    bool enable_surface_tension = true;
    // Déclaration de variable typée
    bool enable_two_phase = false;
    // Déclaration de variable typée
    std::string viscosity_model = "CONSTANT";
    // Déclaration de variable typée
    double visc_a = 2.0;
    // Déclaration de variable typée
    double visc_e = 0.01;
    // Déclaration de variable typée
    double visc_mu0 = 1.85e-5;
    std::string viscous_model = "NEWTONIAN";
    std::string tensorial_nvl = "NVL3";
    double kappa_ratio = 2.0;
    double zeta_ratio  = 2.0;
    double eta_ratio   = 1.0;
    double lambda_ratio = 0.0;
    bool has_lambda_ratio = false;
    double hb_K = 1.0e-3;
    double hb_n = 1.0;
    double hb_tau_y = 0.0;
    double hb_m_reg = 200.0;
    double hb_gamma_min = 1.0e-6;
    double hb_mu_max = 100.0;
    double cy_mu0 = 1.0;
    double cy_mu_inf = 1.0e-3;
    double cy_lambda = 1.0;
    double cy_n = 0.5;
    double cy_a = 2.0;

    // Configuration VOF avancée (SLIC, PLIC, LVIRA, ELVIRA, CIAM, Weymouth & Yue, limiteurs)
    VofConfig vof_cfg;
    // Segments d'interface géométriques reconstruits
    std::vector<InterfaceSegment> interface_segments;
    // Nuage de marqueurs lagrangiens non connectés (Méthode hybride FC-WY-CVI-Marqueurs)
    InterfaceMarkers markers;
    // Compteur de pas pour Strang splitting alterné
    int step_count = 0;

    // Calcul et assignation numérique
    InterfaceTracker() = default;

    DomainBC bc;

    void init(const Config& cfg) {
        bc = cfg.bc;
        // Calcul et assignation numérique
        fluid1 = cfg.fluid1;
        // Calcul et assignation numérique
        fluid2 = cfg.fluid2;
        // Calcul et assignation numérique
        sigma = cfg.sigma;
        // Calcul et assignation numérique
        enable_surface_tension = cfg.enable_surface_tension;
        // Calcul et assignation numérique
        enable_two_phase = cfg.enable_two_phase;
        // Calcul et assignation numérique
        viscosity_model = cfg.viscosity_model;
        // Calcul et assignation numérique
        visc_a = cfg.visc_a;
        // Calcul et assignation numérique
        visc_e = cfg.visc_e;
        // Calcul et assignation numérique
        visc_mu0 = cfg.visc_mu0;
        viscous_model = cfg.viscous_model;
        tensorial_nvl = cfg.tensorial_nvl;
        kappa_ratio = cfg.kappa_ratio;
        zeta_ratio = cfg.zeta_ratio;
        eta_ratio = cfg.eta_ratio;
        lambda_ratio = cfg.lambda_ratio;
        has_lambda_ratio = cfg.has_lambda_ratio;
        hb_K = cfg.hb_K;
        hb_n = cfg.hb_n;
        hb_tau_y = cfg.hb_tau_y;
        hb_m_reg = cfg.hb_m_reg;
        hb_gamma_min = cfg.hb_gamma_min;
        hb_mu_max = cfg.hb_mu_max;
        cy_mu0 = cfg.cy_mu0;
        cy_mu_inf = cfg.cy_mu_inf;
        cy_lambda = cfg.cy_lambda;
        cy_n = cfg.cy_n;
        cy_a = cfg.cy_a;
        // Options VOF
        vof_cfg = cfg.vof;
        compressible = cfg.compressible;
        enable_ssp_rk3_momentum = cfg.enable_ssp_rk3_momentum;
        enable_diffusion_smoothing = cfg.enable_diffusion_smoothing;
        diffusion_smoothing_steps = cfg.diffusion_smoothing_steps;
        enable_svof_smoothing = cfg.enable_svof_smoothing;
        svof_filter_width = cfg.svof_filter_width;
        sediment = cfg.sediment;
        turbulence = cfg.turbulence;
        biofilm = cfg.biofilm;
        obstacles = cfg.obstacles;
        gy_turb = cfg.gy;
    }

    SedimentConfig sediment;
    TurbulenceConfig turbulence;
    BiofilmConfig biofilm;
    std::vector<Obstacle> obstacles;
    double gy_turb = -9.81;

    bool compressible = false;
    bool enable_ssp_rk3_momentum = false;
    bool enable_diffusion_smoothing = false;
    int diffusion_smoothing_steps = 3;
    bool enable_svof_smoothing = false;
    double svof_filter_width = 1.0;

    /**
     * @brief Lissage SVOF de la fonction couleur par filtre de Helmholtz (Fluids 2021, Éq. 4-5)
     */
    void smooth_svof_helmholtz(const Mesh2D& mesh, FlowFields& fields);
    void compute_tensorial_viscosities(const Mesh2D& mesh, FlowFields& fields);

    /**
     * @brief Lissage par diffusion parabolique pour courbure CSF (Fluids 2024, Étape 4)
     */
    void smooth_diffusion(const Mesh2D& mesh, FlowFields& fields);

    /**
     * @brief Initialise le champ de fraction volumique C selon la configuration
     */
    void set_initial_condition(const Mesh2D& mesh, const InitialConditionConfig& ic, FlowFields& fields);

    /**
     * @brief Transporte le champ C selon l'algorithme choisi (VOF-TVD, CIAM, Weymouth & Yue)
     */
    void advect(const Mesh2D& mesh, FlowFields& fields, double dt);

    /**
     * @brief Transport algébrique VOF-TVD avec limiteurs (Superbee, Van Leer, MUSCL, HRIC)
     */
    void advect_tvd(const Mesh2D& mesh, FlowFields& fields, double dt);

    /**
     * @brief Transport géométrique directionnel CIAM (Calcul d'Interface Affine par Morceaux)
     */
    void advect_ciam(const Mesh2D& mesh, FlowFields& fields, double dt);

    /**
     * @brief Transport géométrique unsplit multidimensionnel de Weymouth et Yue (2010)
     */
    void advect_weymouth_yue(const Mesh2D& mesh, FlowFields& fields, double dt);

    /**
     * @brief Met à jour les propriétés physiques effectives (rho, mu) aux centres, faces et nœuds
     */
    void update_physical_properties(const Mesh2D& mesh, FlowFields& fields, bool skip_rho_update = false);

    /**
     * @brief Calcule la viscosité dynamique turbulente sous-maille LES mu_t (Palier P4)
     */
    void update_turbulence_viscosity(const Mesh2D& mesh, FlowFields& fields);

    /**
     * @brief Initialise les champs de biomasse B, porosité eps_f et K^{-1} (Palier B1)
     */
    void init_biofilm_fields(const Mesh2D& mesh, FlowFields& fields) const;

    /**
     * @brief Met à jour eps_f et inv_K depuis B et synchronise les halos MPI (Palier B1)
     */
    void update_biofilm_porous_fields(const Mesh2D& mesh, FlowFields& fields) const;

    /**
     * @brief Avance la réaction/croissance du biofilm (Monod, cisaillement tau_w, FCT 1/8) (Palier B2)
     * @return true si B / eps_f / inv_K ont été modifiés (nécessite réassemblage préconditionneur)
     */
    bool step_biofilm_growth(const Mesh2D& mesh, FlowFields& fields, double dt_bio) const;

    /**
     * @brief Calcule Re_K, C_f et n_Manning effectifs sur lit/biofilm (Palier B4)
     */
    void compute_biofilm_hydraulic_metrics(const Mesh2D& mesh, const FlowFields& fields,
                                           double fluid1_mu, double gy,
                                           double& re_k_max, double& cf_eff, double& n_manning_eff) const;

    /**
     * @brief Calcule la normale, la courbure kappa et la force capillaire CSF équilibrée
     */
    void compute_curvature_and_CSF(const Mesh2D& mesh, FlowFields& fields);

    /**
     * @brief Injecte les normales issues des marqueurs dans les segments PLIC reconstruits
     */
    void apply_marker_normals_to_segments(const Mesh2D& mesh, const FlowFields& fields,
                                          const std::vector<double>& C_in);
};

} // namespace covof
