#pragma once

#include "Mesh.hpp"
#include <vector>
#include <cstdint>

namespace covof {
/**
 * @brief Champs scalaires et vectoriels sur la grille décalée MAC
 * Tous les champs contiennent une couche de mailles fantômes pour le parallélisme MPI.
 */
class FlowFields {
public:
    // Champs cinématiques et thermodynamiques principaux
    std::vector<double> u;  ///< Vitesse horizontale sur les faces verticales
    // Déclaration de variable typée
    std::vector<double> v;  ///< Vitesse verticale sur les faces horizontales
    // Déclaration de variable typée
    std::vector<double> p;  ///< Pression scalaire au centre des cellules
    // Déclaration de variable typée
    std::vector<double> C;  ///< Fonction indicatrice de phase au centre des cellules (C in [0, 1])
    // Déclaration de variable typée
    std::vector<double> T;  ///< Température scalaire au centre des cellules [K ou adimensionnelle]

    // Propriétés physiques locales effectives (Lois de mélange)
    std::vector<double> rho;     ///< Masse volumique au centre des mailles
    // Déclaration de variable typée
    std::vector<double> rho_u;   ///< Masse volumique interpolée sur les faces u
    // Déclaration de variable typée
    std::vector<double> rho_v;   ///< Masse volumique interpolée sur les faces v
    // Déclaration de variable typée
    std::vector<double> mu;      ///< Viscosité dynamique au centre des mailles
    // Déclaration de variable typée
    std::vector<double> mu_node; ///< Viscosité dynamique harmonique aux nœuds (coins de maille)

    // Viscosité tensorielle optionnelle en 4 composantes (Vincent JCP 2014 ; allouée si TENSORIAL)
    std::vector<double> kappa_v;    ///< Viscosité d'élongation aux centres de mailles [Pa.s]
    std::vector<double> lambda_v;   ///< Viscosité de dilatation/compressibilité aux centres [Pa.s]
    std::vector<double> zeta_node;  ///< Viscosité de cisaillement pur aux nœuds duaux [Pa.s]
    std::vector<double> eta_node;   ///< Viscosité croisée/rotation aux nœuds duaux [Pa.s]

    void ensure_tensorial_allocated(const Mesh2D& mesh) {
        const size_t n_cells = static_cast<size_t>(mesh.nx_ghost * mesh.ny_ghost);
        const size_t n_nodes = static_cast<size_t>((mesh.nx_ghost + 1) * (mesh.ny_ghost + 1));
        if (kappa_v.size()   != n_cells) kappa_v.assign(n_cells, 2.0e-3);
        if (lambda_v.size()  != n_cells) lambda_v.assign(n_cells, 0.0);
        if (zeta_node.size() != n_nodes) zeta_node.assign(n_nodes, 2.0e-3);
        if (eta_node.size()  != n_nodes) eta_node.assign(n_nodes, 1.0e-3);
    }

    // Géométrie de l'interface et tension superficielle CSF
    std::vector<double> kappa;     ///< Courbure de l'interface au centre des cellules
    // Déclaration de variable typée
    std::vector<double> norm_x;    ///< Composante X du vecteur normal
    // Déclaration de variable typée
    std::vector<double> norm_y;    ///< Composante Y du vecteur normal
    // Déclaration de variable typée
    std::vector<double> F_sigma_x; ///< Force capillaire CSF selon X sur les faces u
    // Déclaration de variable typée
    std::vector<double> F_sigma_y; ///< Force capillaire CSF selon Y sur les faces v

    // Diagnostics et pénalité locale AAL (Vincent et al. 2004, Éq. 14)
    std::vector<double> div_u;     ///< Divergence de la vitesse au centre des mailles
    std::vector<double> r_aal;     ///< Paramètre de pénalité adaptatif local r(t, M) au centre des mailles [Pa.s]

    // Champs pour formulation compressible / All-Mach (Fluids 2024)
    std::vector<double> chi_T;     ///< Compressibilité isotherme locale au centre des cellules [1/Pa]
    std::vector<double> p_old;     ///< Pression au pas précédent p^n pour terme temporel / convectif
    std::vector<double> T_old;     ///< Température au pas précédent T^n
    std::vector<double> T_nm1;     ///< Température au pas n-1 pour dérivée temporelle dT/dt
    std::vector<double> u_old;     ///< Vitesse axiale au pas précédent pour extrapolation
    std::vector<double> v_old;     ///< Vitesse transversale au pas précédent pour extrapolation
    std::vector<double> u_nm1;     ///< Vitesse axiale au pas n-1 (Gear / BDF2 / Adams-Bashforth)
    std::vector<double> v_nm1;     ///< Vitesse transversale au pas n-1
    std::vector<double> rho_old;   ///< Masse volumique au pas précédent
    std::vector<double> rho_u_old; ///< Masse volumique sur les faces u au pas précédent
    std::vector<double> rho_v_old; ///< Masse volumique sur les faces v au pas précédent
    std::vector<double> rho_u_nm1; ///< Masse volumique faces u au pas n-1
    std::vector<double> rho_v_nm1; ///< Masse volumique faces v au pas n-1
    std::vector<double> C_s;       ///< Fraction volumique lissée SVOF (Éq. 4-5 Fluids 2021)
    bool has_nm1 = false;          ///< Vrai dès le pas 2 (autorise Gear / AB2)
    std::vector<double> energy;    ///< Énergie totale massique e = u + 0.5*||v||^2 [J/kg]
    std::vector<double> rho_e;     ///< Énergie totale volumique rho*e [J/m^3]
    std::vector<double> rhou_star; ///< Quantité de mouvement intermédiaire (rho*u)* après SSP-RK3
    std::vector<double> rhov_star; ///< Quantité de mouvement intermédiaire (rho*v)* après SSP-RK3
    std::vector<double> rhoe_star; ///< Énergie intermédiaire (rho*e)* après SSP-RK3
    std::vector<double> C_tilde;   ///< Fraction volumique lissée par diffusion pour courbure CSF

    // Champs géométriques issus des marqueurs lagrangiens non connectés (Méthode hybride FC-WY-CVI-Marqueurs)
    std::vector<double> marker_nx;          ///< Composante X de la normale issue des marqueurs (+grad C / |grad C|)
    std::vector<double> marker_ny;          ///< Composante Y de la normale issue des marqueurs (+grad C / |grad C|)
    std::vector<double> marker_kappa;       ///< Courbure parabolique locale issue des marqueurs
    std::vector<uint8_t> has_marker_normal; ///< Indicateur de validité de la normale issue des marqueurs dans la maille
    std::vector<uint8_t> has_marker_kappa;  ///< Indicateur de validité de la courbure issue des marqueurs dans la maille

    // Champs de vérification analytique scalaire (alloués uniquement en mode SCALAR_ROTATION)
    std::vector<double> phi_exact;          ///< Solution analytique de référence (ex: Bessel-Struve)
    std::vector<double> phi_err;            ///< Erreur absolue locale |Phi - Phi_exact|

    // Champs transport scalaire générique / polluant (Palier P2)
    std::vector<int> solid_mask;            ///< 1 si cellule dans un obstacle solide Brinkman, 0 sinon
    std::vector<double> phi;                ///< Concentration scalaire passive / polluant (allouée si scalar_transport.enabled)
    std::vector<int> scalar_active;         ///< Masque actif fluide/eau (0/1) pour P2G, diffusion et VTK

    // Champs transport sédimentaire & courants de turbidité (Palier P3, alloués uniquement si sediment.enabled)
    std::vector<double> S;                  ///< Concentration / fraction volumique sédimentaire en suspension
    std::vector<double> bed_mass;           ///< Masse surfacique déposée au lit z=0 [0..nx+1]
    std::vector<double> obstacle_bed_mass;  ///< Masse déposée sur faces horizontales supérieures d'obstacles [n_cells]

    // Champs turbulence sous-maille LES (Palier P4, alloués uniquement si turbulence.enabled)
    std::vector<double> mu_t;               ///< Viscosité dynamique turbulente aux centres des mailles [Pa.s]
    std::vector<double> mu_t_node;          ///< Viscosité dynamique turbulente aux nœuds [Pa.s]

    // Champs biofilm poreux Darcy-Brinkman-Stokes (Palier B1, alloués uniquement si biofilm.enabled)
    std::vector<double> B;                  ///< Densité locale de biomasse attachée [kg/m^3]
    std::vector<double> eps_f;              ///< Porosité fluide locale [-]
    std::vector<double> inv_K;              ///< Perméabilité inverse locale K^{-1} [1/m^2]
    double biofilm_substrate_rate = 0.0;    ///< Taux global instantané de consommation Monod [unité Phi * m^2 / s]
    double biofilm_detached_mass = 0.0;     ///< Masse totale détachée lors du dernier pas biologique [kg/m]
    double biofilm_sloughed_mass = 0.0;     ///< Masse détachée par rupture cohésive von Mises [kg/m]
    double biofilm_max_sigma_vm = 0.0;      ///< Contrainte équivalente de von Mises maximale dans le biofilm [Pa]

    // Calcul et assignation numérique
    FlowFields() = default;

    /**
     * @brief Alloue la mémoire selon les dimensions locales du maillage avec mailles fantômes
     */
    void allocate(const Mesh2D& mesh) {
        // Déclaration de variable typée
        int n_cells = mesh.nx_ghost * mesh.ny_ghost;
        // Déclaration de variable typée
        int n_u = (mesh.nx_ghost + 1) * mesh.ny_ghost;
        // Déclaration de variable typée
        int n_v = mesh.nx_ghost * (mesh.ny_ghost + 1);
        // Déclaration de variable typée
        int n_nodes = (mesh.nx_ghost + 1) * (mesh.ny_ghost + 1);

        u.assign(n_u, 0.0);
        v.assign(n_v, 0.0);
        p.assign(n_cells, 0.0);
        C.assign(n_cells, 0.0);
        T.assign(n_cells, 300.0);

        rho.assign(n_cells, 1.0);
        rho_u.assign(n_u, 1.0);
        rho_v.assign(n_v, 1.0);
        mu.assign(n_cells, 1.0);
        mu_node.assign(n_nodes, 1.0);

        kappa.assign(n_cells, 0.0);
        norm_x.assign(n_cells, 0.0);
        norm_y.assign(n_cells, 0.0);
        F_sigma_x.assign(n_u, 0.0);
        F_sigma_y.assign(n_v, 0.0);

        div_u.assign(n_cells, 0.0);
        r_aal.assign(n_cells, 500.0);

        chi_T.assign(n_cells, 0.0);
        p_old.assign(n_cells, 0.0);
        T_old.assign(n_cells, 300.0);
        T_nm1.assign(n_cells, 300.0);
        u_old.assign(n_u, 0.0);
        v_old.assign(n_v, 0.0);
        u_nm1.assign(n_u, 0.0);
        v_nm1.assign(n_v, 0.0);
        rho_old.assign(n_cells, 1.0);
        rho_u_old.assign(n_u, 1.0);
        rho_v_old.assign(n_v, 1.0);
        rho_u_nm1.assign(n_u, 1.0);
        rho_v_nm1.assign(n_v, 1.0);
        C_s.assign(n_cells, 0.0);
        has_nm1 = false;
        energy.assign(n_cells, 0.0);
        rho_e.assign(n_cells, 0.0);
        rhou_star.assign(n_u, 0.0);
        rhov_star.assign(n_v, 0.0);
        rhoe_star.assign(n_cells, 0.0);
        C_tilde.assign(n_cells, 0.0);

        marker_nx.assign(n_cells, 0.0);
        marker_ny.assign(n_cells, 0.0);
        marker_kappa.assign(n_cells, 0.0);
        has_marker_normal.assign(n_cells, 0);
        has_marker_kappa.assign(n_cells, 0);
        solid_mask.assign(n_cells, 0);
    }
};

} // namespace covof
