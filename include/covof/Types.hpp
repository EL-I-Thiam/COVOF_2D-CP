#pragma once

#include <string>
#include <vector>
#include <iostream>
#include <algorithm>
#include <cmath>

namespace covof {
/**
 * @brief Types de conditions aux limites physiques (Annexe B thèse M. El Ouafa)
 */
enum class BCType {
    // Calcul et assignation numérique
    DIRICHLET,  ///< Vitesse imposée (adhérence u=0, paroi mobile u=U_wall, ou profil d'entrée)
    // Calcul de norme euclidienne ou résidu de convergence
    NEUMANN,    ///< Dérivée normale nulle (sortie libre dU/dn = 0)
    FREE_SLIP,  ///< Glissement libre (composante normale nulle, contrainte tangentielle nulle)
    PERIODIC    ///< Conditions aux limites périodiques
};

/**
 * @brief Spécification des conditions aux limites sur les 4 frontières du domaine 2D
 */
struct BoundaryCondition {
    // Calcul et assignation numérique
    BCType type = BCType::DIRICHLET;
    // Déclaration de variable typée
    double u_val = 0.0;  ///< Valeur de u imposée si Dirichlet
    // Déclaration de variable typée
    double v_val = 0.0;  ///< Valeur de v imposée si Dirichlet
    // Déclaration de variable typée
    std::string profile = "UNIFORM"; ///< "UNIFORM", "PARABOLIC", "POISEUILLE_STEP"
    // Déclaration de variable typée
    double u_mean = 0.0; ///< Vitesse moyenne pour profils paraboliques
    // Déclaration de variable typée
    double y_step = 0.0; ///< Hauteur de la marche pour POISEUILLE_STEP
    // Déclaration de variable typée pour la largeur de l'injecteur (Cas 3.3 Fluids 2021)
    double jet_width = 0.08; ///< Largeur de l'injecteur pour profil JET_INLET [m]
    // Déclaration de variable typée pour le centre de l'injecteur
    double jet_center = 0.5; ///< Position centrale de l'injecteur selon X [m]
    // Calcul et assignation numérique
    BCType T_type = BCType::NEUMANN; ///< Type de CL pour l'énergie (DIRICHLET ou NEUMANN)
    // Déclaration de variable typée
    double T_val = 0.0;             ///< Température imposée si DIRICHLET
    // Conditions aux limites dédiées au scalaire générique / polluant (Palier P2)
    BCType phi_type = BCType::NEUMANN;        ///< DIRICHLET | NEUMANN | PERIODIC
    double phi_val = 0.0;                     ///< Concentration imposée si DIRICHLET
    std::string phi_profile = "UNIFORM";      ///< "UNIFORM" | "JET_INLET" | "GAUSSIAN"
    double phi_center = 0.5;                  ///< Centre du jet scalaire [m]
    double phi_width = 0.1;                   ///< Largeur du jet scalaire [m]
    double water_height = -1.0;               ///< Hauteur d'eau imposée en entrée VOF si >= 0 [m]
    // Conditions aux limites dédiées aux sédiments en suspension S (Palier P3)
    BCType S_type = BCType::NEUMANN;          ///< DIRICHLET | NEUMANN | PERIODIC
    double S_val = 0.0;                       ///< Concentration sédimentaire imposée si DIRICHLET
    std::string S_profile = "UNIFORM";        ///< "UNIFORM" | "JET_INLET" | "GAUSSIAN"
    double S_center = 0.5;                    ///< Centre du jet sédimentaire [m]
    double S_width = 0.1;                     ///< Largeur du jet sédimentaire [m]
};

/**
 * @brief Obstacle immergé avec pénalisation de Brinkman (Standard CFD)
 */
struct Obstacle {
    // Déclaration de variable typée
    std::string type = "BOX"; ///< Forme géométrique ("BOX", "CYLINDER", "ROUGH_BED_SINUS", "ROUGH_BED_PEBBLES")
    // Déclaration de variable typée
    double x0 = 0.0;          ///< Borne inférieure X [m]
    // Déclaration de variable typée
    double y0 = 0.0;          ///< Borne inférieure Y [m]
    // Déclaration de variable typée
    double x1 = 0.0;          ///< Borne supérieure X [m]
    // Déclaration de variable typée
    double y1 = 0.0;          ///< Borne supérieure Y [m]
    // Déclaration de variable typée
    double xc = 0.0;          ///< Centre cylindre X [m]
    // Déclaration de variable typée
    double yc = 0.0;          ///< Centre cylindre Y [m]
    // Déclaration de variable typée
    double radius = 0.0;      ///< Rayon cylindre [m]
    double amplitude = 0.0;   ///< Hauteur crête-à-creux ROUGH_BED_SINUS [m]
    double wavelength = 0.2;  ///< Longueur d'onde ROUGH_BED_SINUS [m]
    double phase = 0.0;       ///< Déphasage ROUGH_BED_SINUS [rad]
    // Déclaration de variable typée
    double permeability = 1.0e-14; ///< Perméabilité de Darcy-Brinkman K
};

/**
 * @brief Ordonnée analytique du lit sinusoïdal ROUGH_BED_SINUS en x
 */
inline double rough_sinus_bed_y(const Obstacle& obs, double x) {
    const double lambda = (obs.wavelength > 1.0e-12) ? obs.wavelength : 0.2;
    constexpr double kTwoPi = 6.283185307179586476925286766559;
    return obs.y0 + 0.5 * std::max(0.0, obs.amplitude) *
           (1.0 + std::sin(kTwoPi * (x - obs.x0) / lambda + obs.phase));
}

/**
 * @brief Test géométrique uniforme d'appartenance d'un point (x, y) à un obstacle Brinkman
 */
inline bool point_in_single_obstacle(const Obstacle& obs, double x, double y) {
    if (obs.type == "CYLINDER") {
        const double dx = x - obs.xc;
        const double dy = y - obs.yc;
        return (dx * dx + dy * dy <= obs.radius * obs.radius);
    }
    if (obs.type == "ROUGH_BED_SINUS") {
        if (x < obs.x0 - 1.0e-9 || x > obs.x1 + 1.0e-9) return false;
        return (y >= -1.0e-9 && y <= rough_sinus_bed_y(obs, x) + 1.0e-9);
    }
    return (x >= obs.x0 - 1.0e-9 && x <= obs.x1 + 1.0e-9 &&
            y >= obs.y0 - 1.0e-9 && y <= obs.y1 + 1.0e-9);
}

/**
 * @brief Distance minimale d'un point (x, y) à l'extérieur d'un obstacle Brinkman (<=0 si intérieur)
 */
inline double point_obstacle_distance(const Obstacle& obs, double x, double y) {
    if (obs.type == "CYLINDER") {
        return std::hypot(x - obs.xc, y - obs.yc) - obs.radius;
    }
    if (obs.type == "ROUGH_BED_SINUS") {
        if (x < obs.x0 - 1.0e-9 || x > obs.x1 + 1.0e-9) {
            const double dx_e = std::max(obs.x0 - x, x - obs.x1);
            const double x_cl = std::max(obs.x0, std::min(obs.x1, x));
            const double dy_e = std::max(0.0, y - rough_sinus_bed_y(obs, x_cl));
            return std::hypot(dx_e, dy_e);
        }
        return y - rough_sinus_bed_y(obs, x);
    }
    const double dx_o = std::max({obs.x0 - x, 0.0, x - obs.x1});
    const double dy_o = std::max({obs.y0 - y, 0.0, y - obs.y1});
    return std::hypot(dx_o, dy_o);
}

struct DomainBC {
    // Calcul et assignation numérique
    BoundaryCondition left;    ///< Frontière x = 0
    // Calcul et assignation numérique
    BoundaryCondition right;   ///< Frontière x = Lx
    // Calcul et assignation numérique
    BoundaryCondition bottom;  ///< Frontière y = 0
    // Calcul et assignation numérique
    BoundaryCondition top;     ///< Frontière y = Ly
};

/**
 * @brief Propriétés physiques d'une phase fluide
 */
struct FluidProperties {
    // Déclaration de variable typée
    double rho = 1.0;         ///< Masse volumique [kg/m^3]
    // Déclaration de variable typée
    double mu  = 1.0;         ///< Viscosité dynamique [Pa.s]
    // Déclaration de variable typée
    double Cp = 1006.0;       ///< Capacité calorifique à pression constante [J/(kg.K)]
    // Déclaration de variable typée
    double k_thermal = 0.026; ///< Conductivité thermique [W/(m.K)]
    // Déclaration de variable typée
    double beta = 3.33e-3;    ///< Coefficient de dilatation thermique volumique [1/K]

    // Propriétés thermodynamiques et lois d'état (Fluids 2024 / All-Mach)
    std::string eos = "INCOMPRESSIBLE"; ///< "INCOMPRESSIBLE", "LINEAR", "IDEAL_GAS", "NASG"
    double chi_T = 0.0;                 ///< Compressibilité isotherme chi_T = (1/rho)*(drho/dp)_T [1/Pa]
    double gamma = 1.4;                 ///< Rapport des capacités calorifiques cp/cv
    double r_gas = 287.05;              ///< Constante massique des gaz parfaits [J/(kg.K)]
    double cv = 717.5;                  ///< Capacité calorifique à volume constant [J/(kg.K)]
    double p_inf = 0.0;                 ///< Pression de raideur de l'EOS NASG [Pa]
    double b_nasg = 0.0;                ///< Covariable de volume b de l'EOS NASG [m^3/kg]
    double q_nasg = 0.0;                ///< Énergie de référence q de l'EOS NASG [J/kg]
};

/**
 * @brief Types de configurations initiales de la fraction volumique C
 */
enum class InitialConditionType {
    // Calcul et assignation numérique
    SINGLE_PHASE,    ///< Écoulement monophasique (C = 1 partout)
    DROPLET,         ///< Goutte (Fluide 1 à l'intérieur, Fluide 2 à l'extérieur)
    BUBBLE,          ///< Bulle (Fluide 2 à l'intérieur, Fluide 1 à l'extérieur)
    CYLINDER,        ///< Cylindre rigide/dense net avec intégration géométrique PLIC (Cas 3.1 Fluids 2021)
    DAM_BREAK,       ///< Colonne rectangulaire d'eau (rupture de barrage)
    SHEAR_LAYER,     ///< Nappe liquide cisaillée avec perturbation
    LIQUID_SHEET,    ///< Nappe liquide cisaillée périodique (Cas 3.2 Fluids 2021)
    VISCOUS_JET,     ///< Jet liquide visqueux injecté / flambement (Cas 3.3 Fluids 2021)
    RAYLEIGH_TAYLOR, ///< Interface perturbée avec fluide lourd au-dessus
    VORTEX_SHEAR,    ///< Tâche circulaire déformée par vortex avec cisaillement
    SOD_SHOCK_TUBE   ///< Tube de choc 1D/2D de Sod (fluide compressible)
};

/**
 * @brief Paramètres géométriques de la condition initiale diphasique
 */
struct InitialConditionConfig {
    // Calcul et assignation numérique
    InitialConditionType type = InitialConditionType::SINGLE_PHASE;
    double u        = 0.0;   ///< Vitesse initiale uniforme X [m/s]
    double v        = 0.0;   ///< Vitesse initiale uniforme Y [m/s]
    // Déclaration de variable typée
    double center_x = 0.5;   ///< Centre de la goutte en X [m]
    // Déclaration de variable typée
    double center_y = 0.5;   ///< Centre de la goutte en Y [m]
    // Déclaration de variable typée
    double radius   = 0.25;  ///< Rayon de la goutte [m]
    double axis_a   = 0.0;   ///< Demi-axe X pour bulle/goutte elliptique (Lamb) [m]
    double axis_b   = 0.0;   ///< Demi-axe Y pour bulle/goutte elliptique (Lamb) [m]
    // Déclaration de variable typée
    double box_x0   = 0.0;   ///< Coin inf-gauche du rectangle (Dam break)
    // Déclaration de variable typée
    double box_y0   = 0.0;
    // Déclaration de variable typée
    double box_x1   = 1.0;   ///< Coin sup-droit du rectangle (Dam break)
    // Déclaration de variable typée
    double box_y1   = 1.0;
    // Déclaration de variable typée
    double pert_amp = 0.0;   ///< Amplitude de perturbation (Rayleigh-Taylor / Lamb)
    // Déclaration de variable typée
    double pert_k   = 1.0;   ///< Nombre d'onde de perturbation
    // Déclaration de variable typée pour l'épaisseur de nappe liquide
    double thickness = 0.0003; ///< Épaisseur de la nappe liquide (Cas 3.2 Fluids 2021) [m]
    // Déclaration de variable typée pour la largeur du jet liquide
    double jet_width = 0.08;   ///< Largeur du jet liquide injecté (Cas 3.3 Fluids 2021) [m]
    double p_init    = 0.0;    ///< Pression thermodynamique initiale [Pa] (1.01325e5 si compressible)
    double p_right   = 0.0;    ///< Pression droite (SOD_SHOCK_TUBE)
    double T_left    = 0.0;    ///< Température gauche (SOD_SHOCK_TUBE)
    double T_right   = 0.0;    ///< Température droite (SOD_SHOCK_TUBE)
};

/**
 * @brief Options de paramétrage du solveur linéaire de Krylov BiCGSTAB(2)
 */
struct SolverOptions {
    // Déclaration de variable typée
    std::string type = "AUGMENTED_LAGRANGIAN"; ///< AUGMENTED_LAGRANGIAN, ADAPTATIVE_AUGMENTED_LAGRANGIAN (AAL), MONOLITHIC
    std::string linear_solver = "BICGSTAB2";   ///< BICGSTAB2, DIRECT, MUMPS, CG, etc.
    // Déclaration de variable typée
    double tol = 1.0e-7;                        ///< Résidu relatif d'arrêt ||r_k|| / ||r_0||
    // Déclaration de variable typée
    int max_iter = 1000;                        ///< Nombre maximum d'itérations
    // Déclaration de variable typée
    double r_al = 500.0;                        ///< Paramètre de pénalité constant r [Pa.s] (si non-adaptatif)
    // Paramètres du Lagrangien Augmenté Adaptatif (Vincent et al., Computers & Fluids 33, 2004, Éq. 10 & 14)
    bool adaptative_al = false;                 ///< Activer r(t, M) adaptatif spatio-temporel (Éq. 14)
    double k_aal = 100.0;                       ///< Facteur d'amplification K in [10, 1000] (Éq. 14)
    double uzawa_tol = 1.0e-12;                 ///< Seuil d'arrêt d'Uzawa sur ||div(u^{*,m})||_inf (Éq. 10)
    double l0_ref = 0.0;                        ///< Échelle de longueur L0 [m] (0 = auto)
    double t0_ref = 0.0;                        ///< Échelle de temps t0 [s] (0 = auto = dt)
    double u0_ref = 0.0;                        ///< Échelle de vitesse u0 [m/s] (0 = auto)
    double p0_ref = 0.0;                        ///< Échelle de pression p0 [Pa] (0 = auto)
    std::string aal_mode = "PHYSICAL";          ///< "PHYSICAL" (C&F 2004) ou "ALGEBRAIC" / "3AL" (JCP 2014)
    bool aal_projection_corrector = false;      ///< Étape 3 post-Uzawa (Vincent 2004 §2.2)
    // Déclaration de variable typée
    int uzawa_iter = 1;                         ///< Nombre maximum d'itérations d'Uzawa par pas de temps
    // Déclaration de variable typée
    bool use_precond = true;                    ///< Activer le préconditionneur
    // Déclaration de variable typée
    std::string precond_type = "JACOBI";        ///< JACOBI, BLOCK_TRIANGULAR, BT_SBP_GMG, BT_PCD, BT_PCD_GMG, RB_SSOR, ILU0, SSOR, NONE
    struct MultigridOptions {
        bool enabled = true;
        int max_levels = 6;
        int nu_pre = 2;
        int nu_post = 2;
        int coarse_sweeps = 16;
        double omega = 1.0;
    } multigrid;
};

/**
 * @brief Options de gestion des sorties et de la visualisation ParaView
 */
struct OutputConfig {
    // Déclaration de variable typée
    std::string output_dir = "output"; ///< Répertoire d'écriture
    // Déclaration de variable typée
    std::string case_name  = "covof";   ///< Préfixe des fichiers VTK
    // Déclaration de variable typée
    int vtk_interval = 10;             ///< Pas d'export VTK (tous les N pas de temps)
    // Déclaration de variable typée
    int log_interval = 1;              ///< Pas d'affichage console et CSV
    // Déclaration de variable typée
    bool write_csv_history = true;     ///< Écrire l'historique temporel (centre de masse, vitesse...)
};

/**
 * @brief Options de capture d'interface et d'advection VOF
 */
struct VofConfig {
    // Déclaration de variable typée
    std::string reconstruction_method = "PLIC";       ///< "PLIC", "ELVIRA", "LVIRA", "SLIC", "NONE"
    // Déclaration de variable typée
    std::string advection_method = "WEYMOUTH_YUE";    ///< "WEYMOUTH_YUE", "CIAM", "VOF_TVD"
    // Déclaration de variable typée
    std::string tvd_limiter = "NONE";                 ///< "SUPERBEE", "VAN_LEER", "MUSCL", "HRIC", "NONE"
    // Déclaration de variable typée
    double cfl_vof = 0.5;                             ///< Nombre de CFL maximum pour le transport VOF
    // Options pour la méthode hybride VOF-PLIC (Weymouth & Yue) + CVI + Marqueurs Lagrangiens Non Connectés
    bool use_markers = false;                         ///< Activer les marqueurs d'interface lagrangiens non connectés
    int markers_per_cell = 4;                         ///< Nombre initial de marqueurs par segment PLIC coupé
    std::string marker_advection_scheme = "CVI_RK2";  ///< Schéma d'advection des marqueurs ("CVI_RK2", "BILINEAR_RK2")
    bool marker_curvature = true;                     ///< Calculer la courbure par régression parabolique sur les marqueurs
    bool marker_normals_plic = true;                  ///< Coupler les normales des marqueurs dans la reconstruction PLIC
    int marker_max_per_cell = 8;                      ///< Seuil d'élagage par sous-octants dans une cellule
    bool write_markers_vtk = false;                   ///< Exporter le nuage de marqueurs au format VTK POLYDATA
};

/**
 * @brief Options du solveur hybride VSM-CVI pour le transport scalaire à grand Péclet (Palier P1)
 */
struct VsmConfig {
    bool enabled = false;                             ///< Activer le transport scalaire lagrangien VSM
    int ppdpc = 4;                                    ///< Particules par direction et par cellule (P -> P^2/cellule)
    std::string advection_scheme = "CVI_RK2";         ///< "CVI_RK2" ou "BILINEAR_RK2"
    std::string time_splitting = "SOS";               ///< "SOS" ou "STRANG"
    std::string diffusion_time = "CRANK_NICOLSON";    ///< "IMPLICIT_EULER" ou "CRANK_NICOLSON"
    std::string reseeding_mode = "SUBQUADRANT_2X2";   ///< "NONE", "SUBQUADRANT_2X2", "CELL_R1_R2"
    int max_per_quadrant = 8;                         ///< Seuil d'élagage par sous-quadrant 2x2
    bool write_particles_vtk = false;                 ///< Exporter le nuage de particules VSM au format VTK POLYDATA
};

/**
 * @brief Paramètres du benchmark analytique P1 (pic conique en rotation solide, Trouette et al. 2020/2021)
 */
struct ScalarRotationConfig {
    double omega = 0.5 * M_PI;                        ///< Vitesse angulaire [rad/s] (T = 4 s)
    double rot_center_x = 0.5;                        ///< Centre de rotation X [m]
    double rot_center_y = 0.5;                        ///< Centre de rotation Y [m]
    double peak_center_x = 0.5;                       ///< Centre initial du pic X [m]
    double peak_center_y = 0.75;                      ///< Centre initial du pic Y [m]
    double peak_radius = 0.1;                         ///< Rayon initial du cône r0 [m]
    double diffusivity = 1.0e-6;                      ///< Diffusivité scalaire Gamma [m^2/s]
    double dom_radius = 0.5;                          ///< Rayon du domaine de référence Bessel-Struve [m]
    int bessel_modes = 200;                           ///< Nombre de modes de Fourier-Bessel
    std::string scheme = "VSM_CVI";                   ///< "SOLVE_ENERGY", "EULERIAN_UPWIND", "EULERIAN_TVD", "VSM_CVI", "VSM_BILINEAR"
};

/**
 * @brief Source volumique interne Q_phi(x, z, t) pour rejet de polluant (Palier P2)
 */
struct ScalarSourceConfig {
    std::string type = "BOX";     ///< "BOX" | "DISK" | "GAUSSIAN"
    double x0 = 0.0, y0 = 0.0;    ///< Bornes BOX [m]
    double x1 = 0.0, y1 = 0.0;
    double xc = 0.0, yc = 0.0;    ///< Centre DISK / GAUSSIAN [m]
    double radius = 0.05;         ///< Rayon / écart-type [m]
    double rate = 0.0;            ///< Intensité volumique [phi/s]
    double t_start = 0.0;         ///< Début d'activation [s]
    double t_end = 1.0e30;        ///< Fin d'activation [s]
};

/**
 * @brief Paramètres du transport scalaire générique couplé Navier-Stokes / VOF / Brinkman (Palier P2)
 */
struct ScalarTransportConfig {
    bool enabled = false;
    std::string field_name = "Scalar_Phi";
    std::string scheme = "VSM_CVI";       ///< "VSM_CVI" | "VSM_BILINEAR" | "EULERIAN_TVD" | "EULERIAN_UPWIND"
    double diffusivity = 1.0e-5;          ///< Diffusivité moléculaire/turbulente Gamma [m^2/s]
    bool phase_confined = true;           ///< Confiner le polluant à la phase liquide (C >= water_threshold)
    double water_threshold = 0.5;         ///< Seuil VOF d'activité fluide eau
    bool mask_obstacles = true;           ///< Étanchéité dPhi/dn=0 sur solid_mask==1
    bool drop_outflow_particles = true;   ///< Purger les particules sortant par bord NEUMANN
    bool write_diagnostics = true;        ///< Écrire scalar_plume_diagnostics.csv
    double ic_value = 0.0;                ///< Valeur initiale uniforme optionnelle
    std::string ic_type = "ZERO";         ///< "ZERO" | "BOX" | "DISK"
    double ic_x0 = 0.0, ic_y0 = 0.0, ic_x1 = 0.0, ic_y1 = 0.0;
    double ic_xc = 0.0, ic_yc = 0.0, ic_radius = 0.1;
    std::vector<double> station_x;        ///< Abscisses X de suivi aval [m]
    std::vector<ScalarSourceConfig> sources;
    bool clear_settling_top = false;      ///< Eau claire entrante (S=0) au bord supérieur lors de la sédimentation combinée CVI
    bool combined_sediment_mode = false;  ///< Suivi lagrangien exact au lit & FLIP conservatif pour COMBINED_CVI
    bool combined_bed_out = false;        ///< Flux advectif au lit actif en COMBINED_CVI (false => fond imperméable)
};

/**
 * @brief Paramètres du transport sédimentaire actif et courants de turbidité (Palier P3)
 */
struct SedimentConfig {
    bool enabled = false;
    std::string field_name = "Scalar_S";
    std::string scheme = "VSM_CVI";                  ///< "VSM_CVI" | "VSM_BILINEAR" | "EULERIAN_TVD" | "EULERIAN_UPWIND"
    std::string buoyancy_mode = "BOUSSINESQ";        ///< "NONE" | "BOUSSINESQ" | "FULL_DENSITY"
    std::string settling_model = "CONSTANT";         ///< "CONSTANT" | "RICHARDSON_ZAKI"
    std::string settling_splitting = "STRANG_VERTICAL"; ///< "STRANG_VERTICAL" | "COMBINED_CVI"
    std::string viscosity_model = "CONSTANT";        ///< "CONSTANT" | "KRIEGER_DOUGHERTY"

    double rho_s = 2650.0;                           ///< Masse volumique des sédiments [kg/m^3]
    double beta_s = -1.0;                            ///< Facteur d'excès de densité (<0 => (rho_s-rho_w)/rho_w)
    double S_ref = 0.0;                              ///< Concentration de référence Boussinesq
    double S_max = 0.65;                             ///< Compacité maximale (Richardson-Zaki / Krieger-Dougherty)
    double rz_exponent = 4.65;                       ///< Exposant de Richardson-Zaki
    double w_s0 = 0.0;                               ///< Vitesse de chute en eau calme [m/s] (>0 vers le bas)
    double diffusivity = 1.0e-5;                     ///< Diffusivité sédimentaire Gamma_S [m^2/s]

    // Flux au lit et faces supérieures d'obstacles (Krone + Partheniades)
    bool bed_flux_enabled = true;
    bool deposit_on_obstacles = true;
    double tau_cd = -1.0;                            ///< Contrainte critique de dépôt [Pa] (<0 => dépôt pur)
    double tau_ce = 0.2;                             ///< Contrainte critique d'érosion [Pa]
    double M_e = 0.0;                                ///< Taux d'érosion Partheniades [flux S]
    bool erodible_infinite_bed = false;              ///< false => érosion bornée par M_bed accumulé
    double initial_bed_mass = 0.0;                   ///< Stock initial sur le lit [m*S]

    bool phase_confined = true;
    double water_threshold = 0.5;
    bool mask_obstacles = true;
    bool drop_outflow_particles = true;
    bool write_diagnostics = true;

    std::string ic_type = "ZERO";                    ///< "ZERO"|"BOX"|"DISK"|"UNIFORM"|"LOCK_EXCHANGE_LEFT"|"LOCK_EXCHANGE_RIGHT"|"ROUSE_INIT"
    double ic_value = 0.01;
    double ic_x0 = 0.0, ic_y0 = 0.0, ic_x1 = 0.5, ic_y1 = 1.0;
    double ic_xc = 0.5, ic_yc = 0.5, ic_radius = 0.1;
    std::vector<double> station_x;
    std::vector<ScalarSourceConfig> sources;
};

/**
 * @brief Paramètres du modèle de turbulence sous-maille LES & diffusivités turbulentes (Palier P4)
 */
struct TurbulenceConfig {
    bool enabled = false;
    std::string model = "WALE";                 ///< "SMAGORINSKY" | "WALE" | "VREMAN" | "PARABOLIC_ROUSE"
    double C_s = 0.17;                          ///< Constante Smagorinsky
    double C_w = 0.325;                         ///< Constante WALE (Nicoud & Ducros 1999)
    double C_v = 0.07;                          ///< Constante Vreman (2004)
    double Pr_t = 0.9;                          ///< Nombre de Prandtl turbulent
    double Sc_t_phi = 0.7;                      ///< Nombre de Schmidt turbulent (polluant Phi)
    double Sc_t_S = 0.7;                        ///< Nombre de Schmidt turbulent (sédiments S)
    std::string wall_damping = "NONE";          ///< "NONE" | "VAN_DRIEST"
    bool two_phase_water_only = true;           ///< Annuler mu_t dans l'air en diphasique (C < 0.5)
    bool buoyancy_damping = false;              ///< Amortissement Munk-Anderson par gradient de Richardson Ri_g
    double u_star = 0.0;                        ///< Vitesse de frottement u* [m/s] (PARABOLIC_ROUSE / Van Driest)
    double channel_height = 0.0;                ///< Hauteur d'eau h [m] (PARABOLIC_ROUSE, <=0 => ly)
    std::string wall_stress_model = "VISCOUS";  ///< "VISCOUS" | "QUADRATIC_CD" | "LOG_LAW"
    double bed_Cd = 0.0025;                     ///< Coefficient de traînée quadratique au lit
    double roughness_ks = 0.0;                  ///< Rugosité équivalente de Nikuradse k_s [m] (>0 => loi log rugueuse)
    bool fix_thermal_boussinesq_sign = false;   ///< Correction explicite du signe Boussinesq thermique (-beta)
};

/**
 * @brief Coefficient de frottement logarithmique de Nikuradse C_log(z1, ks) = (kappa / ln(1 + 30*z1/ks))^2
 */
inline double nikuradse_log_coeff(double dy, double roughness_ks) {
    constexpr double kappa = 0.41;
    const double z1 = 0.5 * std::max(1.0e-15, dy);
    const double ks = std::max(1.0e-15, roughness_ks);
    const double denom = std::log(1.0 + 30.0 * z1 / ks);
    if (denom <= 1.0e-12) return 0.0;
    const double ratio = kappa / denom;
    return ratio * ratio;
}

/**
 * @brief Paramètres du module biofilm poreux Darcy-Brinkman-Stokes (Palier B1)
 */
struct BiofilmConfig {
    bool enabled = false;
    std::string perm_model = "KOZENY_CARMAN";       ///< "KOZENY_CARMAN" | "CONSTANT_POROUS"
    double K0_bio = 1.0e-6;                         ///< Perméabilité de référence Kozeny-Carman [m^2]
    double rho_bio = 1040.0;                        ///< Masse volumique intrinsèque du biofilm [kg/m^3]
    double eps_min = 0.10;                          ///< Porosité fluide minimale autorisée [-]
    std::string les_damping_mode = "POROSITY_POWER";///< "POROSITY_POWER" | "HARD_THRESHOLD" | "NONE"
    double les_damping_exp = 2.0;                   ///< Exposant d'atténuation LES en porosité
    double eps_turb_thresh = 0.99;                  ///< Seuil pour mode HARD_THRESHOLD
    std::string diffusivity_model = "MILLINGTON_QUIRK"; ///< "MILLINGTON_QUIRK" | "CONSTANT_RATIO"
    double diffusivity_ratio = 0.25;                ///< Ratio Gamma_eff / Gamma_mol si CONSTANT_RATIO
    bool allow_scalar_inside = true;                ///< Permettre le transport de Phi/S dans le biofilm poreux
    bool write_diagnostics = true;                  ///< Écrire biofilm_diagnostics.csv

    std::string ic_type = "ZERO";                   ///< "ZERO" | "BOX" | "SMOOTH_BOX" | "DISK" | "CONFORMAL_BED"
    double ic_eps0 = 0.25;                          ///< Porosité initiale dans la colonie [-]
    double ic_x0 = 0.0, ic_y0 = 0.0, ic_x1 = 1.0, ic_y1 = 0.2;
    double ic_xc = 0.5, ic_yc = 0.0, ic_radius = 0.1;
    double ic_smooth_delta = 0.02;                  ///< Épaisseur de transition tanh (SMOOTH_BOX) [m]
    double ic_layer_thickness = 0.04;               ///< Épaisseur sur lit/galets (CONFORMAL_BED) [m]

    // Extensions Palier B2 : cinétique réactive de Monod, croissance biologique & FCT 1/8
    bool reaction_enabled = false;                  ///< Activer puits réactif Monod sur Phi
    bool growth_enabled = false;                    ///< Activer évolution temporelle de B(x,t)
    std::string kinetics_model = "MONOD";           ///< "MONOD" | "FIRST_ORDER"
    double mu_max = 1.5e-4;                         ///< Taux de croissance maximal [1/s]
    double yield_Y = 0.45;                          ///< Rendement substrat -> biomasse [-]
    double Ks = 0.05;                               ///< Demi-saturation de Monod [unité Phi]
    double kd = 1.0e-5;                             ///< Décroissance endogène [1/s]
    double tau_in = 0.0;                            ///< Inhibition par cisaillement (<=0 => désactivée) [Pa]
    double k_det = 0.0;                             ///< Coefficient de détachement surfacique [1/s]
    double tau_ce_bio = 0.5;                        ///< Contrainte critique d'érosion du biofilm [Pa]
    double k_att = 0.0;                             ///< Coefficient d'attachement depuis S [1/s]
    bool couple_detachment_to_sediment = false;     ///< Réinjecter masse érodée dans fields.S
    double time_accel = 1.0;                        ///< Facteur d'accélération temporelle multi-échelle [-]
    int update_interval = 1;                        ///< Période en pas hydrodynamiques pour mise à jour B
    int fct_max_passes = 256;                       ///< Passes max redistribution FCT 1/8 (B <= B_max)

    // Extensions Palier B3 : rhéologie non-newtonienne EPS & sloughing cohésif de von Mises
    std::string rheology_model = "NONE";            ///< "NONE" | "HERSCHEL_BULKLEY" | "CARREAU_YASUDA"
    double eps_hb_K = 1.0;                          ///< Consistance Herschel-Bulkley EPS [Pa.s^n]
    double eps_hb_n = 1.0;                          ///< Indice d'écoulement Herschel-Bulkley EPS [-]
    double eps_hb_tau_y = 0.0;                      ///< Contrainte seuil EPS [Pa]
    double eps_hb_m_reg = 200.0;                    ///< Paramètre de régularisation Papanastasiou [s]
    double eps_hb_gamma_min = 1.0e-6;               ///< Borne inférieure taux de cisaillement [1/s]
    double eps_hb_mu_max = 50.0;                    ///< Viscosité plafond EPS [Pa.s]
    double eps_cy_mu0 = 10.0;                       ///< Viscosité plateau nul Carreau-Yasuda EPS [Pa.s]
    double eps_cy_mu_inf = 1.0e-3;                  ///< Viscosité plateau infini Carreau-Yasuda EPS [Pa.s]
    double eps_cy_lambda = 1.0;                     ///< Temps de relaxation Carreau-Yasuda EPS [s]
    double eps_cy_n = 0.5;                          ///< Exposant Carreau-Yasuda EPS [-]
    double eps_cy_a = 2.0;                          ///< Paramètre Yasuda a [-]
    double sigma_vm_crit = 0.0;                     ///< Contrainte équivalente critique de von Mises (<=0 => désactivée) [Pa]
    double k_slough = 0.0;                          ///< Taux volumique de sloughing cohésif [1/s]
};

/**
 * @brief Viscosité apparente de Herschel-Bulkley régularisée à la Papanastasiou [Pa.s]
 */
inline double eval_herschel_bulkley_mu(double gamma_dot, double k_cons, double n_idx, double tau_y,
                                       double m_reg, double gamma_min, double mu_max) {
    const double gd = std::max(0.0, gamma_dot);
    const double gd_eff = std::max(gd, std::max(1.0e-12, gamma_min));
    const double visc_pl = std::max(0.0, k_cons) * std::pow(gd_eff, n_idx - 1.0);
    double visc_yield = 0.0;
    if (tau_y > 0.0) {
        const double m = std::max(0.0, m_reg);
        const double mg = m * gd;
        const double reg_factor = (mg < 1.0e-6) ? (m * (1.0 - 0.5 * mg)) : ((1.0 - std::exp(-mg)) / gd);
        visc_yield = tau_y * reg_factor;
    }
    const double cap = (mu_max > 0.0) ? mu_max : 1.0e12;
    return std::min(cap, visc_pl + visc_yield);
}

/**
 * @brief Viscosité apparente de Carreau-Yasuda [Pa.s]
 */
inline double eval_carreau_yasuda_mu(double gamma_dot, double mu0, double mu_inf,
                                     double lambda, double n_idx, double a_exp) {
    const double gd = std::max(0.0, gamma_dot);
    const double a = std::max(1.0e-6, a_exp);
    const double lg = std::max(0.0, lambda) * gd;
    const double base = 1.0 + std::pow(lg, a);
    return mu_inf + (mu0 - mu_inf) * std::pow(base, (n_idx - 1.0) / a);
}

/**
 * @brief Contrainte déviatorique équivalente de von Mises en déformation plane 2D [Pa]
 */
inline double eval_von_mises_stress_2d(double mu_eff, double g11, double g22, double g12, double g21) {
    const double mu = std::max(0.0, mu_eff);
    const double tau11 = 2.0 * mu * g11;
    const double tau22 = 2.0 * mu * g22;
    const double tau12 = mu * (g12 + g21);
    const double tr_third = (tau11 + tau22) / 3.0;
    const double d11 = tau11 - tr_third;
    const double d22 = tau22 - tr_third;
    const double d33 = -tr_third;
    return std::sqrt(1.5 * (d11 * d11 + d22 * d22 + d33 * d33 + 2.0 * tau12 * tau12));
}

/**
 * @brief Coefficient linéaire implicite du puits réactif de Monod / premier ordre sur Phi [1/s]
 */
inline double monod_consumption_coeff(double phi_val, double b_val, const BiofilmConfig& cfg) {
    if (!cfg.enabled || !cfg.reaction_enabled || b_val <= 1.0e-15) return 0.0;
    const double mu_b = std::max(0.0, cfg.mu_max) * b_val / std::max(1.0e-12, cfg.yield_Y);
    if (cfg.kinetics_model == "FIRST_ORDER") {
        return mu_b / std::max(1.0e-12, cfg.Ks);
    }
    const double denom = cfg.Ks + std::max(0.0, phi_val);
    return (denom > 1.0e-30) ? (mu_b / denom) : 0.0;
}

/**
 * @brief Perméabilité inverse locale K^{-1}(eps_f) selon Kozeny-Carman ou milieu poreux constant
 */
inline double kozeny_carman_inv_k(double b_val, double eps_f, const BiofilmConfig& cfg) {
    if (!cfg.enabled || b_val <= 1.0e-15) return 0.0;
    const double k0 = std::max(1.0e-30, cfg.K0_bio);
    if (cfg.perm_model == "CONSTANT_POROUS") {
        return 1.0 / k0;
    }
    const double e_eff = std::max(std::clamp(eps_f, cfg.eps_min, 1.0), std::max(1.0e-6, cfg.eps_min));
    const double phi_b = std::max(0.0, 1.0 - e_eff);
    return (phi_b * phi_b) / (k0 * e_eff * e_eff * e_eff);
}

/**
 * @brief Facteur d'atténuation de la viscosité turbulente sous-maille dans le biofilm poreux
 */
inline double biofilm_les_factor(double eps_f, const BiofilmConfig& cfg) {
    if (!cfg.enabled || eps_f >= 1.0 - 1.0e-12) return 1.0;
    if (cfg.les_damping_mode == "NONE") return 1.0;
    if (cfg.les_damping_mode == "HARD_THRESHOLD") {
        return (eps_f < cfg.eps_turb_thresh) ? 0.0 : 1.0;
    }
    const double den = std::max(1.0e-12, 1.0 - cfg.eps_min);
    const double s = std::clamp((eps_f - cfg.eps_min) / den, 0.0, 1.0);
    return std::pow(s, std::max(0.0, cfg.les_damping_exp));
}

/**
 * @brief Facteur de réduction de la diffusivité moléculaire dans le biofilm poreux (tortuosité)
 */
inline double biofilm_diffusivity_factor(double b_val, double eps_f, const BiofilmConfig& cfg) {
    if (!cfg.enabled || b_val <= 1.0e-15) return 1.0;
    if (cfg.diffusivity_model == "CONSTANT_RATIO") {
        return std::clamp(cfg.diffusivity_ratio, 0.0, 1.0);
    }
    const double e_eff = std::clamp(eps_f, cfg.eps_min, 1.0);
    return std::pow(e_eff, 4.0 / 3.0);
}

} // namespace covof
