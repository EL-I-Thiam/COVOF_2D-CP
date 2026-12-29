#pragma once

#include "Types.hpp"
#include <string>

namespace covof {
/**
 * @brief Structure complète regroupant tous les paramètres de simulation
 */
class Config {
public:
    // Paramètres de maillage
    int nx = 64;             ///< Nombre de mailles globales en X
    // Déclaration de variable typée
    int ny = 64;             ///< Nombre de mailles globales en Y
    // Déclaration de variable typée
    double lx = 1.0;         ///< Longueur physique du domaine en X [m]
    // Déclaration de variable typée
    double ly = 1.0;         ///< Hauteur physique du domaine en Y [m]

    // Équations résolues et modèles physiques
    std::string mode = "NAVIER_STOKES";  ///< "NAVIER_STOKES", "LAPLACIAN", "VORTEX_ADVECTION"
    std::string test_case = "CAS_3_1";   ///< "CAS_3_1", "CAS_3_2_NEUMANN", etc.
    // Déclaration de variable typée
    bool enable_two_phase = false;       ///< Modèle diphasique (true) ou monophasique (false)
    // Déclaration de variable typée
    bool enable_surface_tension = false; ///< Activer la force capillaire CSF
    // Déclaration de variable typée
    bool enable_convection = true;       ///< Activer le transport convectif (Navier-Stokes vs Stokes)
    std::string convective_scheme = "UPWIND"; ///< Schéma convectif ("UPWIND", "CENTERED", "TVD_SUPERBEE")
    std::string convective_linearization = "PICARD"; ///< "PICARD", "ADAMS_BASHFORTH", "AB2", "NEWTON" (Fluids 2021)
    bool enable_svof_smoothing = false;  ///< Lissage SVOF Helmholtz de la fonction couleur pour rho et mu (Éq. 4-5 Fluids 2021)
    double svof_filter_width = 1.0;      ///< Facteur k pour filtre Helmholtz D = k * dx * dy
    // Déclaration de variable typée
    bool enable_energy = false;          ///< Activer l'équation de l'énergie (température T)
    // Déclaration de variable typée
    double steady_state_tol = 0.0;       ///< Tolérance d'arrêt sur l'état stationnaire ||u^{n+1}-u^n||

    // Formulation All-Mach / Compressible (Fluids 2024, El Ouafa et al.)
    bool compressible = false;             ///< Activer la formulation compressible
    std::string flow_regime = "INCOMPRESSIBLE"; ///< "INCOMPRESSIBLE" ou "COMPRESSIBLE"
    bool enable_ssp_rk3_momentum = false;  ///< Transport inertiel SSP-RK3 préservant la quantité de mouvement
    bool enable_diffusion_smoothing = false; ///< Lissage par diffusion parabolique pour courbure CSF
    int diffusion_smoothing_steps = 3;     ///< Nombre d'itérations de diffusion pour C_tilde

    // Convection thermique Boussinesq (Cas 6.1)
    double Ra = 1.0e5;                   ///< Nombre de Rayleigh
    // Déclaration de variable typée
    double Pr = 0.71;                    ///< Nombre de Prandtl
    // Déclaration de variable typée
    double T_ref = 0.0;                  ///< Température de référence Boussinesq
    // Déclaration de variable typée
    double beta = 3.33e-3;               ///< Coefficient de dilatation volumique [1/K]

    // Modèle de viscosité spatiale (Cas 3.9) et rhéologie non-newtonienne (Palier B3)
    std::string viscosity_model = "CONSTANT"; ///< "CONSTANT", "EXPONENTIAL", "ASYMMETRIC_EXPONENTIAL", "HERSCHEL_BULKLEY", "CARREAU_YASUDA"
    // Déclaration de variable typée
    double visc_a = 0.02;
    // Déclaration de variable typée
    double visc_e = 0.01;
    // Déclaration de variable typée
    double visc_mu0 = 1.85e-5;
    // Décomposition tensorielle en 4 viscosités (Caltagirone & Vincent 2001 / Vincent JCP 2014)
    std::string viscous_model = "NEWTONIAN"; ///< "NEWTONIAN" (défaut) ou "TENSORIAL" (SVP/ITPM)
    std::string tensorial_nvl = "NVL3";      ///< "NVL1", "NVL2", "NVL3", "NVL4"
    double kappa_ratio = 2.0;                ///< kappa_v / mu_c (élongation)
    double zeta_ratio  = 2.0;                ///< zeta / mu_e (cisaillement pur aux nœuds)
    double eta_ratio   = 1.0;                ///< eta / mu_e (terme croisé/rotation aux nœuds)
    double lambda_ratio = 0.0;               ///< lambda_v / mu_c (0 incomp., -2/3 comp.)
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

    // Terme source scalaire pour le mode LAPLACIAN (-Delta Psi = -f)
    double source_term = 1.0;

    // Obstacles immergés (Pénalisation de Brinkman)
    std::vector<Obstacle> obstacles;

    // Propriétés physiques
    FluidProperties fluid1;  ///< Fluide 1 (ex: liquide ou fluide lourd)
    FluidProperties fluid2;  ///< Fluide 2 (ex: gaz ou fluide léger)
    // Déclaration de variable typée
    double sigma = 0.0;      ///< Tension de surface [N/m]
    // Déclaration de variable typée
    double gx = 0.0;         ///< Gravité selon X [m/s^2]
    // Déclaration de variable typée
    double gy = 0.0;         ///< Gravité selon Y [m/s^2]

    // Intégration temporelle
    std::string time_scheme = "EULER"; ///< "EULER", "GEAR", "BDF2"
    double dt = 0.001;       ///< Pas de temps initial [s]
    // Déclaration de variable typée
    double t_final = 1.0;    ///< Temps physique final [s]
    // Déclaration de variable typée
    double cfl_max = 0.4;    ///< Nombre de CFL maximum pour le pas de temps adaptatif
    // Déclaration de variable typée
    bool adaptive_dt = false;///< Activer le pas de temps automatique selon CFL

    // Conditions aux limites et conditions initiales
    DomainBC bc;
    InitialConditionConfig init_cond;

    // Solveur linéaire et sorties
    SolverOptions solver;
    OutputConfig output;

    // Capture d'interface et transport VOF
    VofConfig vof;

    // Transport scalaire VSM-CVI et benchmark rotation solide (Palier P1)
    VsmConfig vsm;
    ScalarRotationConfig scalar_rotation;

    // Transport scalaire générique couplé Navier-Stokes / VOF / Brinkman (Palier P2)
    ScalarTransportConfig scalar_transport;

    // Transport sédimentaire actif et courants de turbidité (Palier P3)
    SedimentConfig sediment;

    // Turbulence sous-maille LES et diffusivités turbulentes (Palier P4)
    TurbulenceConfig turbulence;

    // Biofilm poreux Darcy-Brinkman-Stokes (Palier B1)
    BiofilmConfig biofilm;

    /**
     * @brief Charge la configuration depuis un fichier JSON
     * @param filepath Chemin vers le fichier .json du cas test
     * @return true si le chargement a réussi
     */
    bool load_from_json(const std::string& filepath);

    /**
     * @brief Affiche la configuration synthétique dans la console
     */
    void print() const;
};

} // namespace covof
