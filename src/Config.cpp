#include "covof/Config.hpp"
#include <fstream>
#include <sstream>
#include <iostream>
#include <algorithm>
#include <cctype>

namespace covof {
// Fonctions utilitaires locales pour parser le JSON simplement
static std::string trim(const std::string& str) {
    // Déclaration de variable typée
    size_t first = str.find_first_not_of(" \t\n\r");
    // Évaluation de la condition de contrôle
    if (first == std::string::npos) return "";
    // Déclaration de variable typée
    size_t last = str.find_last_not_of(" \t\n\r");
    // Retour de fonction
    return str.substr(first, (last - first + 1));
}

static std::string extract_value(const std::string& content, const std::string& key) {
    // Déclaration de variable typée
    std::string search = "\"" + key + "\"";
    // Déclaration de variable typée
    size_t pos = content.find(search);
    // Évaluation de la condition de contrôle
    if (pos == std::string::npos) return "";
    // Déclaration de variable typée
    size_t colon = content.find(':', pos + search.length());
    // Évaluation de la condition de contrôle
    if (colon == std::string::npos) return "";
    
    // Déclaration de variable typée
    size_t start = content.find_first_not_of(" \t\n\r", colon + 1);
    // Évaluation de la condition de contrôle
    if (start == std::string::npos) return "";

    // Évaluation de la condition de contrôle
    if (content[start] == '{' || content[start] == '[') {
        // Calcul et assignation numérique
        char open_c = content[start];
        // Calcul et assignation numérique
        char close_c = (open_c == '{') ? '}' : ']';
        // Déclaration de variable typée
        int depth = 1;
        // Déclaration de variable typée
        size_t end = start + 1;
        // Boucle itérative conditionnelle
        while (end < content.length() && depth > 0) {
            // Évaluation de la condition de contrôle
            if (content[end] == open_c) depth++;
            // Branche alternative conditionnelle
            else if (content[end] == close_c) depth--;
            end++;
        }
        // Retour de fonction
        return content.substr(start, end - start);
    // Calcul et assignation numérique
    } else if (content[start] == '"') {
        // Déclaration de variable typée
        size_t end = content.find('"', start + 1);
        // Évaluation de la condition de contrôle
        if (end == std::string::npos) return "";
        // Retour de fonction
        return content.substr(start + 1, end - start - 1);
    } else {
        // Déclaration de variable typée
        size_t end = content.find_first_of(",}\n\r", start);
        // Évaluation de la condition de contrôle
        if (end == std::string::npos) end = content.length();
        // Retour de fonction
        return trim(content.substr(start, end - start));
    }
}

static double get_double(const std::string& block, const std::string& key, double default_val) {
    // Déclaration de variable typée
    std::string val = extract_value(block, key);
    // Évaluation de la condition de contrôle
    if (val.empty()) return default_val;
    try { return std::stod(val); } catch (...) { return default_val; }
}

static int get_int(const std::string& block, const std::string& key, int default_val) {
    // Déclaration de variable typée
    std::string val = extract_value(block, key);
    // Évaluation de la condition de contrôle
    if (val.empty()) return default_val;
    try { return std::stoi(val); } catch (...) { return default_val; }
}

static bool get_bool(const std::string& block, const std::string& key, bool default_val) {
    // Déclaration de variable typée
    std::string val = extract_value(block, key);
    // Évaluation de la condition de contrôle
    if (val == "true" || val == "1") return true;
    // Évaluation de la condition de contrôle
    if (val == "false" || val == "0") return false;
    // Retour de fonction
    return default_val;
}

static std::string get_string(const std::string& block, const std::string& key, const std::string& default_val) {
    // Déclaration de variable typée
    std::string val = extract_value(block, key);
    // Retour de fonction
    return val.empty() ? default_val : val;
}

static BCType parse_bc_type(const std::string& str) {
    // Évaluation de la condition de contrôle
    if (str == "DIRICHLET") return BCType::DIRICHLET;
    // Évaluation de la condition de contrôle
    if (str == "NEUMANN") return BCType::NEUMANN;
    // Évaluation de la condition de contrôle
    if (str == "FREE_SLIP") return BCType::FREE_SLIP;
    // Évaluation de la condition de contrôle
    if (str == "PERIODIC") return BCType::PERIODIC;
    // Retour de fonction
    return BCType::DIRICHLET;
}

static void parse_single_bc(const std::string& block, BoundaryCondition& bc) {
    // Calcul et assignation numérique
    bc.type = parse_bc_type(get_string(block, "type", "DIRICHLET"));
    // Calcul et assignation numérique
    bc.u_val = get_double(block, "u", 0.0);
    // Calcul et assignation numérique
    bc.v_val = get_double(block, "v", 0.0);
    // Calcul et assignation numérique
    bc.profile = get_string(block, "profile", "UNIFORM");
    // Calcul et assignation numérique
    bc.u_mean = get_double(block, "u_mean", 0.0);
    // Calcul et assignation numérique
    bc.y_step = get_double(block, "y_step", 0.0);
    // Calcul et assignation de la largeur d'injecteur (Cas 3.3 Fluids 2021)
    bc.jet_width = get_double(block, "jet_width", bc.jet_width);
    // Calcul et assignation de la position centrale de l'injecteur
    bc.jet_center = get_double(block, "jet_center", bc.jet_center);
    // Calcul et assignation numérique
    bc.T_type = parse_bc_type(get_string(block, "T_type", "NEUMANN"));
    // Calcul et assignation numérique
    bc.T_val = get_double(block, "T", 0.0);
    // Paramètres scalaires dédiés P2
    bc.phi_type     = parse_bc_type(get_string(block, "phi_type", "NEUMANN"));
    bc.phi_val      = get_double(block, "phi", 0.0);
    bc.phi_profile  = get_string(block, "phi_profile", "UNIFORM");
    bc.phi_center   = get_double(block, "phi_center", bc.jet_center);
    bc.phi_width    = get_double(block, "phi_width", bc.jet_width);
    bc.water_height = get_double(block, "water_height", -1.0);
    // Paramètres sédimentaires dédiés P3
    bc.S_type       = parse_bc_type(get_string(block, "S_type", "NEUMANN"));
    bc.S_val        = get_double(block, "S", 0.0);
    bc.S_profile    = get_string(block, "S_profile", "UNIFORM");
    bc.S_center     = get_double(block, "S_center", bc.jet_center);
    bc.S_width      = get_double(block, "S_width", bc.jet_width);
}

// Déclaration de variable typée
bool Config::load_from_json(const std::string& filepath) {
    std::ifstream file(filepath);
    // Évaluation de la condition de contrôle
    if (!file.is_open()) {
        std::cerr << "[Config] Erreur: Impossible d'ouvrir le fichier JSON : " << filepath << std::endl;
        // Retour de fonction
        return false;
    }
    std::string line;
    std::string json = "";
    while (std::getline(file, line)) {
        size_t cpos = line.find("//");
        if (cpos != std::string::npos) {
            line = line.substr(0, cpos);
        }
        json += line + "\n";
    }

    // 0. Mode global et arrêt stationnaire
    mode = get_string(json, "mode", mode);
    test_case = get_string(json, "test_case", test_case);
    time_scheme = get_string(json, "time_scheme", time_scheme);
    convective_linearization = get_string(json, "convective_linearization", convective_linearization);
    enable_svof_smoothing = get_bool(json, "enable_svof_smoothing", enable_svof_smoothing);
    svof_filter_width = get_double(json, "svof_filter_width", svof_filter_width);
    // Calcul de la résolution géométrique de cellule
    steady_state_tol = get_double(json, "steady_state_tol", steady_state_tol);
    source_term = get_double(json, "source_term", source_term);
    source_term = get_double(json, "f", source_term);

    std::string lap_block = extract_value(json, "laplacian");
    if (!lap_block.empty()) {
        source_term = get_double(lap_block, "source_term", source_term);
        source_term = get_double(lap_block, "f", source_term);
    }

    // 1. Maillage
    std::string mesh_block = extract_value(json, "mesh");
    // Évaluation de la condition de contrôle
    if (!mesh_block.empty()) {
        // Calcul et assignation numérique
        nx = get_int(mesh_block, "nx", nx);
        // Calcul et assignation numérique
        ny = get_int(mesh_block, "ny", ny);
        // Calcul et assignation numérique
        lx = get_double(mesh_block, "lx", lx);
        // Calcul et assignation numérique
        ly = get_double(mesh_block, "ly", ly);
    }

    // 2. Modèle physique
    std::string model_block = extract_value(json, "physics");
    bool has_ssp_rk3_momentum = false;
    // Évaluation de la condition de contrôle
    if (!model_block.empty()) {
        // Calcul et assignation numérique
        enable_two_phase = get_bool(model_block, "enable_two_phase", enable_two_phase);
        // Calcul et assignation numérique
        enable_surface_tension = get_bool(model_block, "enable_surface_tension", enable_surface_tension);
        // Calcul et assignation numérique
        enable_convection = get_bool(model_block, "enable_convection", enable_convection);
        convective_scheme = get_string(model_block, "convective_scheme", convective_scheme);
        convective_linearization = get_string(model_block, "convective_linearization", convective_linearization);
        enable_svof_smoothing = get_bool(model_block, "enable_svof_smoothing", enable_svof_smoothing);
        svof_filter_width = get_double(model_block, "svof_filter_width", svof_filter_width);
        // Calcul et assignation numérique
        enable_energy = get_bool(model_block, "enable_energy", enable_energy);
        // Formulation compressible / All-Mach (Fluids 2024)
        compressible = get_bool(model_block, "compressible", compressible);
        flow_regime = get_string(model_block, "flow_regime", flow_regime);
        if (flow_regime == "COMPRESSIBLE" || flow_regime == "ALL_MACH") {
            compressible = true;
        }
        has_ssp_rk3_momentum = !extract_value(model_block, "enable_ssp_rk3_momentum").empty();
        enable_ssp_rk3_momentum = get_bool(model_block, "enable_ssp_rk3_momentum", compressible ? true : enable_ssp_rk3_momentum);
        enable_diffusion_smoothing = get_bool(model_block, "enable_diffusion_smoothing", enable_diffusion_smoothing);
        diffusion_smoothing_steps = get_int(model_block, "diffusion_smoothing_steps", diffusion_smoothing_steps);

        // Calcul et assignation numérique
        sigma = get_double(model_block, "sigma", sigma);
        // Calcul et assignation numérique
        gx = get_double(model_block, "gx", gx);
        // Calcul et assignation numérique
        gy = get_double(model_block, "gy", gy);

        // Calcul et assignation numérique
        Ra = get_double(model_block, "Ra", Ra);
        // Calcul et assignation numérique
        Pr = get_double(model_block, "Pr", Pr);
        // Calcul et assignation numérique
        T_ref = get_double(model_block, "T_ref", T_ref);
        // Calcul et assignation numérique
        beta = get_double(model_block, "beta", beta);

        // Terme source scalaire pour le mode LAPLACIAN
        source_term = get_double(model_block, "source_term", source_term);
        source_term = get_double(model_block, "f", source_term);

        // Calcul et assignation numérique
        viscosity_model = get_string(model_block, "viscosity_model", viscosity_model);
        // Calcul et assignation numérique
        visc_a = get_double(model_block, "visc_a", visc_a);
        // Calcul et assignation numérique
        visc_e = get_double(model_block, "visc_e", visc_e);
        // Calcul et assignation numérique
        visc_mu0 = get_double(model_block, "visc_mu0", visc_mu0);
        viscous_model = get_string(model_block, "viscous_model", viscous_model);
        {
            std::string vm_up = viscous_model;
            std::transform(vm_up.begin(), vm_up.end(), vm_up.begin(), ::toupper);
            if (vm_up == "TENSORIAL" || vm_up == "SVP" || vm_up == "ITPM" ||
                vm_up == "SPLIT_VISCOUS" || vm_up == "CALTAGIRONE_VINCENT") {
                viscous_model = "TENSORIAL";
            } else {
                viscous_model = "NEWTONIAN";
            }
        }
        tensorial_nvl = get_string(model_block, "tensorial_nvl", tensorial_nvl);
        {
            std::string nvl_up = tensorial_nvl;
            std::transform(nvl_up.begin(), nvl_up.end(), nvl_up.begin(), ::toupper);
            if (nvl_up == "NVL1" || nvl_up == "DISCONTINUOUS" || nvl_up == "HEAVISIDE") {
                tensorial_nvl = "NVL1";
            } else if (nvl_up == "NVL2" || nvl_up == "ARITHMETIC") {
                tensorial_nvl = "NVL2";
            } else if (nvl_up == "NVL4" || nvl_up == "MIXED") {
                tensorial_nvl = "NVL4";
            } else {
                tensorial_nvl = "NVL3";
            }
        }
        kappa_ratio = get_double(model_block, "kappa_ratio", kappa_ratio);
        zeta_ratio  = get_double(model_block, "zeta_ratio", zeta_ratio);
        eta_ratio   = get_double(model_block, "eta_ratio", eta_ratio);
        has_lambda_ratio = !extract_value(model_block, "lambda_ratio").empty();
        lambda_ratio = has_lambda_ratio ? get_double(model_block, "lambda_ratio", 0.0)
                                        : (compressible ? (-2.0 / 3.0) : 0.0);
        hb_K         = get_double(model_block, "hb_K", hb_K);
        hb_n         = get_double(model_block, "hb_n", hb_n);
        hb_tau_y     = get_double(model_block, "hb_tau_y", hb_tau_y);
        hb_m_reg     = get_double(model_block, "hb_m_reg", hb_m_reg);
        hb_gamma_min = get_double(model_block, "hb_gamma_min", hb_gamma_min);
        hb_mu_max    = get_double(model_block, "hb_mu_max", hb_mu_max);
        cy_mu0       = get_double(model_block, "cy_mu0", cy_mu0);
        cy_mu_inf    = get_double(model_block, "cy_mu_inf", cy_mu_inf);
        cy_lambda    = get_double(model_block, "cy_lambda", cy_lambda);
        cy_n         = get_double(model_block, "cy_n", cy_n);
        cy_a         = get_double(model_block, "cy_a", cy_a);

        // Déclaration de variable typée
        std::string f1_block = extract_value(model_block, "fluid1");
        // Évaluation de la condition de contrôle
        if (!f1_block.empty()) {
            // Calcul et assignation numérique
            fluid1.rho = get_double(f1_block, "rho", fluid1.rho);
            // Calcul et assignation numérique
            fluid1.mu  = get_double(f1_block, "mu", fluid1.mu);
            // Calcul et assignation numérique
            fluid1.Cp  = get_double(f1_block, "Cp", fluid1.Cp);
            // Calcul et assignation numérique
            fluid1.k_thermal = get_double(f1_block, "k_thermal", fluid1.k_thermal);
            // Calcul et assignation numérique
            fluid1.beta = get_double(f1_block, "beta", fluid1.beta);
            fluid1.eos = get_string(f1_block, "eos", fluid1.eos);
            fluid1.chi_T = get_double(f1_block, "chi_T", fluid1.chi_T);
            fluid1.gamma = get_double(f1_block, "gamma", fluid1.gamma);
            fluid1.r_gas = get_double(f1_block, "r_gas", fluid1.r_gas);
            fluid1.cv = get_double(f1_block, "cv", fluid1.cv);
            fluid1.p_inf = get_double(f1_block, "p_inf", fluid1.p_inf);
            fluid1.b_nasg = get_double(f1_block, "b_nasg", fluid1.b_nasg);
            fluid1.q_nasg = get_double(f1_block, "q_nasg", fluid1.q_nasg);
        }

        // Déclaration de variable typée
        std::string f2_block = extract_value(model_block, "fluid2");
        // Évaluation de la condition de contrôle
        if (!f2_block.empty()) {
            // Calcul et assignation numérique
            fluid2.rho = get_double(f2_block, "rho", fluid2.rho);
            // Calcul et assignation numérique
            fluid2.mu  = get_double(f2_block, "mu", fluid2.mu);
            // Calcul et assignation numérique
            fluid2.Cp  = get_double(f2_block, "Cp", fluid2.Cp);
            // Calcul et assignation numérique
            fluid2.k_thermal = get_double(f2_block, "k_thermal", fluid2.k_thermal);
            // Calcul et assignation numérique
            fluid2.beta = get_double(f2_block, "beta", fluid2.beta);
            fluid2.eos = get_string(f2_block, "eos", fluid2.eos);
            fluid2.chi_T = get_double(f2_block, "chi_T", fluid2.chi_T);
            fluid2.gamma = get_double(f2_block, "gamma", fluid2.gamma);
            fluid2.r_gas = get_double(f2_block, "r_gas", fluid2.r_gas);
            fluid2.cv = get_double(f2_block, "cv", fluid2.cv);
            fluid2.p_inf = get_double(f2_block, "p_inf", fluid2.p_inf);
            fluid2.b_nasg = get_double(f2_block, "b_nasg", fluid2.b_nasg);
            fluid2.q_nasg = get_double(f2_block, "q_nasg", fluid2.q_nasg);
        }
    }

    // 3. Intégration temporelle
    std::string time_block = extract_value(json, "time");
    // Évaluation de la condition de contrôle
    if (!time_block.empty()) {
        // Calcul et assignation numérique
        time_scheme = get_string(time_block, "time_scheme", time_scheme);
        dt = get_double(time_block, "dt", dt);
        // Calcul et assignation numérique
        t_final = get_double(time_block, "t_final", t_final);
        // Calcul et assignation numérique
        cfl_max = get_double(time_block, "cfl_max", cfl_max);
        // Calcul et assignation numérique
        adaptive_dt = get_bool(time_block, "adaptive_dt", adaptive_dt);
    }

    // 4. Conditions aux limites
    std::string bc_block = extract_value(json, "boundary_conditions");
    // Évaluation de la condition de contrôle
    if (!bc_block.empty()) {
        // Déclaration de variable typée
        std::string b_left = extract_value(bc_block, "left");
        // Évaluation de la condition de contrôle
        if (!b_left.empty()) parse_single_bc(b_left, bc.left);

        // Déclaration de variable typée
        std::string b_right = extract_value(bc_block, "right");
        // Évaluation de la condition de contrôle
        if (!b_right.empty()) parse_single_bc(b_right, bc.right);

        // Déclaration de variable typée
        std::string b_bot = extract_value(bc_block, "bottom");
        // Évaluation de la condition de contrôle
        if (!b_bot.empty()) parse_single_bc(b_bot, bc.bottom);

        // Déclaration de variable typée
        std::string b_top = extract_value(bc_block, "top");
        // Évaluation de la condition de contrôle
        if (!b_top.empty()) parse_single_bc(b_top, bc.top);
    }

    // 5. Condition initiale
    std::string ic_block = extract_value(json, "initial_condition");
    if (ic_block.empty()) {
        ic_block = extract_value(json, "initial_conditions");
    }
    // Évaluation de la condition de contrôle
    if (!ic_block.empty()) {
        // Déclaration de variable typée
        std::string type_str = get_string(ic_block, "type", "SINGLE_PHASE");
        // Évaluation de la condition de contrôle
        if (type_str == "DROPLET") init_cond.type = InitialConditionType::DROPLET;
        // Branche alternative conditionnelle pour cylindre immergé (Cas 3.1 Fluids 2021)
        else if (type_str == "CYLINDER") init_cond.type = InitialConditionType::CYLINDER;
        // Branche alternative conditionnelle pour bulle
        else if (type_str == "BUBBLE") init_cond.type = InitialConditionType::BUBBLE;
        // Branche alternative conditionnelle
        else if (type_str == "DAM_BREAK") init_cond.type = InitialConditionType::DAM_BREAK;
        // Branche alternative conditionnelle pour nappe liquide (Cas 3.2 Fluids 2021)
        else if (type_str == "LIQUID_SHEET") init_cond.type = InitialConditionType::LIQUID_SHEET;
        // Branche alternative conditionnelle pour jet liquide visqueux (Cas 3.3 Fluids 2021)
        else if (type_str == "VISCOUS_JET" || type_str == "JET_BUCKLING") init_cond.type = InitialConditionType::VISCOUS_JET;
        // Branche alternative conditionnelle
        else if (type_str == "SHEAR_LAYER") init_cond.type = InitialConditionType::SHEAR_LAYER;
        // Branche alternative conditionnelle
        else if (type_str == "VORTEX_SHEAR") init_cond.type = InitialConditionType::VORTEX_SHEAR;
        // Branche alternative conditionnelle
        else if (type_str == "RAYLEIGH_TAYLOR") init_cond.type = InitialConditionType::RAYLEIGH_TAYLOR;
        else if (type_str == "SOD_SHOCK_TUBE" || type_str == "SOD") init_cond.type = InitialConditionType::SOD_SHOCK_TUBE;
        // Branche par défaut
        else init_cond.type = InitialConditionType::SINGLE_PHASE;

        init_cond.u        = get_double(ic_block, "u", init_cond.u);
        init_cond.v        = get_double(ic_block, "v", init_cond.v);
        // Calcul et assignation numérique
        init_cond.center_x = get_double(ic_block, "center_x", init_cond.center_x);
        // Calcul et assignation numérique
        init_cond.center_y = get_double(ic_block, "center_y", init_cond.center_y);
        // Calcul et assignation numérique
        init_cond.radius   = get_double(ic_block, "radius", init_cond.radius);
        init_cond.axis_a   = get_double(ic_block, "axis_a", init_cond.axis_a);
        init_cond.axis_b   = get_double(ic_block, "axis_b", init_cond.axis_b);
        double default_pert = (init_cond.type == InitialConditionType::RAYLEIGH_TAYLOR ||
                               init_cond.type == InitialConditionType::SHEAR_LAYER) ? 0.01 : 0.0;
        init_cond.pert_amp = get_double(ic_block, "pert_amp", default_pert);
        init_cond.pert_k   = get_double(ic_block, "pert_k", init_cond.pert_k);
        if (init_cond.axis_a <= 0.0 && init_cond.pert_amp > 0.0 && init_cond.radius > 0.0 &&
            (init_cond.type == InitialConditionType::BUBBLE || init_cond.type == InitialConditionType::DROPLET)) {
            init_cond.axis_a = init_cond.radius * (1.0 + init_cond.pert_amp);
            init_cond.axis_b = init_cond.radius / (1.0 + init_cond.pert_amp);
        }
        // Calcul et assignation numérique
        init_cond.box_x0   = get_double(ic_block, "box_x0", init_cond.box_x0);
        // Calcul et assignation numérique
        init_cond.box_y0   = get_double(ic_block, "box_y0", init_cond.box_y0);
        // Calcul et assignation numérique
        init_cond.box_x1   = get_double(ic_block, "box_x1", init_cond.box_x1);
        // Calcul et assignation numérique
        init_cond.box_y1   = get_double(ic_block, "box_y1", init_cond.box_y1);
        // Calcul et assignation de l'épaisseur de nappe liquide
        init_cond.thickness = get_double(ic_block, "thickness", init_cond.thickness);
        // Calcul et assignation de la largeur du jet liquide
        init_cond.jet_width = get_double(ic_block, "jet_width", init_cond.jet_width);
        init_cond.p_init = get_double(ic_block, "p_init", init_cond.p_init);
        init_cond.p_init = get_double(ic_block, "p0", init_cond.p_init);
        init_cond.p_init = get_double(ic_block, "p_left", init_cond.p_init);
        init_cond.p_right = get_double(ic_block, "p_right", init_cond.p_right);
        init_cond.T_left  = get_double(ic_block, "T_left",  init_cond.T_left);
        init_cond.T_right = get_double(ic_block, "T_right", init_cond.T_right);
    }

    // 6. Solveur linéaire
    std::string sol_block = extract_value(json, "solver");
    // Évaluation de la condition de contrôle
    if (!sol_block.empty()) {
        // Calcul et assignation numérique
        solver.type = get_string(sol_block, "type", solver.type);
        solver.linear_solver = get_string(sol_block, "linear_solver", "BICGSTAB2");
        if (solver.type == "DIRECT") {
            solver.type = "AUGMENTED_LAGRANGIAN";
            solver.linear_solver = "DIRECT";
        }
        if (solver.type == "FULLY_COUPLED" || solver.type == "FC") {
            solver.type = "MONOLITHIC";
        }
        if (solver.type == "C-AAL" || solver.type == "CAAL" || solver.type == "COMPRESSIBLE_AAL") {
            solver.type = "C-AAL";
            solver.adaptative_al = true;
            compressible = true;
            if (!has_ssp_rk3_momentum) {
                enable_ssp_rk3_momentum = true;
            }
        } else if (solver.type == "ADAPTATIVE_AUGMENTED_LAGRANGIAN" ||
                   solver.type == "ADAPTIVE_AUGMENTED_LAGRANGIAN" ||
                   solver.type == "AAL") {
            solver.type = "AAL";
            solver.adaptative_al = true;
        }
        solver.tol = get_double(sol_block, "tol", solver.tol);
        // Calcul et assignation numérique
        solver.max_iter = get_int(sol_block, "max_iter", solver.max_iter);
        // Calcul et assignation numérique
        solver.r_al = get_double(sol_block, "r_al", solver.r_al);
        solver.adaptative_al = get_bool(sol_block, "adaptative_al", solver.adaptative_al);
        solver.adaptative_al = get_bool(sol_block, "adaptative_r", solver.adaptative_al);
        solver.adaptative_al = get_bool(sol_block, "adaptative_r_al", solver.adaptative_al);
        solver.k_aal = get_double(sol_block, "k_aal", solver.k_aal);
        solver.k_aal = get_double(sol_block, "r_factor", solver.k_aal);
        solver.uzawa_tol = get_double(sol_block, "uzawa_tol", solver.uzawa_tol);
        solver.l0_ref = get_double(sol_block, "l0_ref", solver.l0_ref);
        solver.t0_ref = get_double(sol_block, "t0_ref", solver.t0_ref);
        solver.u0_ref = get_double(sol_block, "u0_ref", solver.u0_ref);
        solver.p0_ref = get_double(sol_block, "p0_ref", solver.p0_ref);
        solver.aal_mode = get_string(sol_block, "aal_mode", solver.aal_mode);
        std::transform(solver.aal_mode.begin(), solver.aal_mode.end(), solver.aal_mode.begin(), ::toupper);
        if (solver.aal_mode == "3AL" || solver.aal_mode == "ALGEBRAIC") {
            solver.aal_mode = "ALGEBRAIC";
        } else {
            solver.aal_mode = "PHYSICAL";
        }
        solver.aal_projection_corrector = get_bool(sol_block, "aal_projection_corrector", solver.aal_projection_corrector);
        // Calcul et assignation numérique
        solver.uzawa_iter = get_int(sol_block, "uzawa_iter", solver.uzawa_iter);
        // Calcul et assignation numérique
        solver.use_precond = get_bool(sol_block, "use_precond", solver.use_precond);
        // Calcul et assignation numérique
        solver.precond_type = get_string(sol_block, "precond_type", solver.precond_type);
        std::string prec_alias = get_string(sol_block, "preconditioner", "");
        if (!prec_alias.empty()) solver.precond_type = prec_alias;

        std::string p_up = solver.precond_type;
        std::transform(p_up.begin(), p_up.end(), p_up.begin(), ::toupper);
        if (p_up == "BLOCK" || p_up == "BLOCK_TRIANGULAR" || p_up == "BLOCK_PRECONDITIONER" ||
            p_up == "BLOCK_PRECOND" || p_up == "SCHUR" || p_up == "BT_SBP" || p_up == "BT-SBP") {
            solver.precond_type = "BLOCK_TRIANGULAR";
        } else if (p_up == "BT_SBP_GMG" || p_up == "BT-SBP-GMG" || p_up == "BT_GMG" || p_up == "GMG") {
            solver.precond_type = "BT_SBP_GMG";
        } else if (p_up == "BT_PCD_GMG" || p_up == "BT-PCD-GMG" || p_up == "PCD_GMG") {
            solver.precond_type = "BT_PCD_GMG";
        } else if (p_up == "BT_PCD" || p_up == "BT-PCD" || p_up == "PCD") {
            solver.precond_type = "BT_PCD";
        } else if (p_up == "RB_SSOR" || p_up == "RB-SSOR" || p_up == "RB_GS" || p_up == "RB-GS") {
            solver.precond_type = "RB_SSOR";
        }
        std::string mg_block = extract_value(sol_block, "multigrid");
        if (mg_block.empty()) mg_block = extract_value(json, "multigrid");
        if (!mg_block.empty()) {
            solver.multigrid.enabled       = get_bool(mg_block,   "enabled",       solver.multigrid.enabled);
            solver.multigrid.max_levels    = get_int(mg_block,    "max_levels",    solver.multigrid.max_levels);
            solver.multigrid.nu_pre        = get_int(mg_block,    "nu_pre",        solver.multigrid.nu_pre);
            solver.multigrid.nu_post       = get_int(mg_block,    "nu_post",       solver.multigrid.nu_post);
            solver.multigrid.coarse_sweeps = get_int(mg_block,    "coarse_sweeps", solver.multigrid.coarse_sweeps);
            solver.multigrid.omega         = get_double(mg_block, "omega",         solver.multigrid.omega);
        }
        steady_state_tol = get_double(sol_block, "steady_state_tol", steady_state_tol);
    }

    // 7. Sorties et visualisation
    std::string out_block = extract_value(json, "output");
    // Évaluation de la condition de contrôle
    if (!out_block.empty()) {
        // Calcul et assignation numérique
        output.output_dir = get_string(out_block, "output_dir", output.output_dir);
        // Calcul et assignation numérique
        output.case_name  = get_string(out_block, "case_name", output.case_name);
        // Calcul et assignation numérique
        output.vtk_interval = get_int(out_block, "vtk_interval", output.vtk_interval);
        // Calcul et assignation numérique
        output.log_interval = get_int(out_block, "log_interval", output.log_interval);
        // Calcul et assignation numérique
        output.write_csv_history = get_bool(out_block, "write_csv_history", output.write_csv_history);
    }

    // 8. Capture d'interface et transport VOF
    vof.use_markers             = get_bool(json, "use_markers", vof.use_markers);
    vof.markers_per_cell        = get_int(json, "markers_per_cell", vof.markers_per_cell);
    vof.marker_advection_scheme = get_string(json, "marker_advection_scheme", vof.marker_advection_scheme);
    vof.marker_curvature        = get_bool(json, "marker_curvature", vof.marker_curvature);
    vof.marker_normals_plic     = get_bool(json, "marker_normals_plic", vof.marker_normals_plic);
    vof.marker_max_per_cell     = get_int(json, "marker_max_per_cell", vof.marker_max_per_cell);
    vof.write_markers_vtk       = get_bool(json, "write_markers_vtk", vof.write_markers_vtk);
    if (!out_block.empty()) {
        vof.write_markers_vtk   = get_bool(out_block, "write_markers_vtk", vof.write_markers_vtk);
    }

    std::string vof_block = extract_value(json, "vof");
    // Évaluation de la condition de contrôle
    if (!vof_block.empty()) {
        // Calcul et assignation numérique
        vof.advection_method        = get_string(vof_block, "advection_method", vof.advection_method);
        // Calcul et assignation numérique
        vof.reconstruction_method   = get_string(vof_block, "reconstruction_method", vof.reconstruction_method);
        // Calcul et assignation numérique
        vof.tvd_limiter             = get_string(vof_block, "tvd_limiter", vof.tvd_limiter);
        // Calcul et assignation numérique
        vof.cfl_vof                 = get_double(vof_block, "cfl_vof", vof.cfl_vof);
        vof.use_markers             = get_bool(vof_block, "use_markers", vof.use_markers);
        vof.markers_per_cell        = get_int(vof_block, "markers_per_cell", vof.markers_per_cell);
        vof.marker_advection_scheme = get_string(vof_block, "marker_advection_scheme", vof.marker_advection_scheme);
        vof.marker_curvature        = get_bool(vof_block, "marker_curvature", vof.marker_curvature);
        vof.marker_normals_plic     = get_bool(vof_block, "marker_normals_plic", vof.marker_normals_plic);
        vof.marker_max_per_cell     = get_int(vof_block, "marker_max_per_cell", vof.marker_max_per_cell);
        vof.write_markers_vtk       = get_bool(vof_block, "write_markers_vtk", vof.write_markers_vtk);
    }
    std::string markers_block = extract_value(json, "markers");
    if (!markers_block.empty()) {
        vof.use_markers             = get_bool(markers_block, "use_markers", vof.use_markers);
        vof.use_markers             = get_bool(markers_block, "enabled", vof.use_markers);
        vof.markers_per_cell        = get_int(markers_block, "markers_per_cell", vof.markers_per_cell);
        vof.marker_advection_scheme = get_string(markers_block, "marker_advection_scheme", vof.marker_advection_scheme);
        vof.marker_advection_scheme = get_string(markers_block, "advection_scheme", vof.marker_advection_scheme);
        vof.marker_curvature        = get_bool(markers_block, "marker_curvature", vof.marker_curvature);
        vof.marker_normals_plic     = get_bool(markers_block, "marker_normals_plic", vof.marker_normals_plic);
        vof.marker_max_per_cell     = get_int(markers_block, "marker_max_per_cell", vof.marker_max_per_cell);
        vof.write_markers_vtk       = get_bool(markers_block, "write_markers_vtk", vof.write_markers_vtk);
    }
    // Cohérence stricte : le schéma algébrique TVD ne s'accompagne d'aucune reconstruction géométrique,
    // tandis que les schémas géométriques (WEYMOUTH_YUE, CIAM) n'utilisent pas de limiteur TVD.
    if (vof.advection_method == "VOF_TVD" || vof.advection_method == "TVD") {
        vof.reconstruction_method = "NONE";
        if (vof.tvd_limiter == "NONE" || vof.tvd_limiter.empty()) {
            vof.tvd_limiter = "SUPERBEE";
        }
    } else {
        if (vof.reconstruction_method == "NONE" || vof.reconstruction_method.empty()) {
            vof.reconstruction_method = "PLIC";
        }
        vof.tvd_limiter = "NONE";
    }

    // 9. Obstacles immergés (Pénalisation de Brinkman)
    obstacles.clear();
    // Déclaration de variable typée
    std::string obs_array = extract_value(json, "obstacles");
    // Évaluation de la condition de contrôle
    if (!obs_array.empty()) {
        // Déclaration de variable typée
        size_t pos = 0;
        // Boucle itérative conditionnelle
        while ((pos = obs_array.find('{', pos)) != std::string::npos) {
            // Déclaration de variable typée
            size_t end_pos = obs_array.find('}', pos);
            // Évaluation de la condition de contrôle
            if (end_pos == std::string::npos) break;
            // Déclaration de variable typée
            std::string obs_block = obs_array.substr(pos, end_pos - pos + 1);
            Obstacle obs;
            // Calcul et assignation numérique
            obs.type = get_string(obs_block, "type", "BOX");
            // Calcul et assignation numérique
            obs.x0 = get_double(obs_block, "x0", 0.0);
            // Calcul et assignation numérique
            obs.y0 = get_double(obs_block, "y0", 0.0);
            // Calcul et assignation numérique
            obs.x1 = get_double(obs_block, "x1", 0.0);
            // Calcul et assignation numérique
            obs.y1 = get_double(obs_block, "y1", 0.0);
            // Calcul et assignation numérique
            obs.xc = get_double(obs_block, "xc", 0.0);
            // Calcul et assignation numérique
            obs.yc = get_double(obs_block, "yc", 0.0);
            // Calcul et assignation numérique
            obs.radius = get_double(obs_block, "radius", 0.0);
            // Calcul et assignation numérique
            obs.permeability = get_double(obs_block, "permeability", 1.0e-14);
            if (obs.type == "ROUGH_BED_SINUS") {
                obs.amplitude  = get_double(obs_block, "amplitude", 0.05);
                obs.wavelength = get_double(obs_block, "wavelength", 0.2);
                obs.phase      = get_double(obs_block, "phase", 0.0);
                if (obs.x1 <= obs.x0) obs.x1 = lx;
                obstacles.push_back(obs);
            } else if (obs.type == "ROUGH_BED_PEBBLES") {
                const double x0_p = obs.x0;
                const double x1_p = (obs.x1 > obs.x0) ? obs.x1 : lx;
                const double y0_p = obs.y0;
                const double d50 = std::max(1.0e-9, get_double(obs_block, "d50", 0.10));
                double spacing = get_double(obs_block, "spacing", 0.0);
                if (spacing <= 0.0) spacing = 1.2 * d50;
                const double sigma_g = std::max(1.0, get_double(obs_block, "sigma_g", 1.0));
                long long rng_s = static_cast<long long>(get_int(obs_block, "seed", 42));
                if (rng_s <= 0) rng_s = 1;
                auto next_u = [&rng_s]() -> double {
                    rng_s = (rng_s * 16807LL) % 2147483647LL;
                    return static_cast<double>(rng_s) / 2147483647.0;
                };
                constexpr double kTwoPi = 6.283185307179586476925286766559;
                const double r50 = 0.5 * d50;
                const double ln_sg = std::log(sigma_g);
                for (double x_p = x0_p + 0.5 * spacing; x_p <= x1_p + 1.0e-9; x_p += spacing) {
                    double r_i = r50;
                    if (sigma_g > 1.0) {
                        const double u1 = std::max(1.0e-12, next_u());
                        const double u2 = next_u();
                        const double z_g = std::sqrt(-2.0 * std::log(u1)) * std::cos(kTwoPi * u2);
                        r_i = r50 * std::exp(ln_sg * z_g);
                        r_i = std::max(0.5 * r50, std::min(1.8 * r50, r_i));
                    }
                    Obstacle cyl;
                    cyl.type         = "CYLINDER";
                    cyl.xc           = x_p;
                    cyl.yc           = y0_p;
                    cyl.radius       = r_i;
                    cyl.x0           = x_p - r_i;
                    cyl.x1           = x_p + r_i;
                    cyl.y0           = y0_p - r_i;
                    cyl.y1           = y0_p + r_i;
                    cyl.permeability = obs.permeability;
                    obstacles.push_back(cyl);
                }
            } else {
                obstacles.push_back(obs);
            }
            // Calcul et assignation numérique
            pos = end_pos + 1;
        }
    }

    // 10. Transport scalaire VSM-CVI et benchmark rotation solide (Palier P1)
    std::string vsm_block = extract_value(json, "vsm");
    if (!vsm_block.empty()) {
        vsm.enabled             = get_bool(vsm_block, "enabled", vsm.enabled);
        vsm.ppdpc               = get_int(vsm_block, "ppdpc", vsm.ppdpc);
        vsm.advection_scheme    = get_string(vsm_block, "advection_scheme", vsm.advection_scheme);
        vsm.time_splitting      = get_string(vsm_block, "time_splitting", vsm.time_splitting);
        vsm.diffusion_time      = get_string(vsm_block, "diffusion_time", vsm.diffusion_time);
        vsm.reseeding_mode      = get_string(vsm_block, "reseeding_mode", vsm.reseeding_mode);
        vsm.max_per_quadrant    = get_int(vsm_block, "max_per_quadrant", vsm.max_per_quadrant);
        vsm.write_particles_vtk = get_bool(vsm_block, "write_particles_vtk", vsm.write_particles_vtk);
    }

    std::string srot_block = extract_value(json, "scalar_rotation");
    if (!srot_block.empty()) {
        scalar_rotation.omega         = get_double(srot_block, "omega", scalar_rotation.omega);
        scalar_rotation.rot_center_x  = get_double(srot_block, "rot_center_x", scalar_rotation.rot_center_x);
        scalar_rotation.rot_center_y  = get_double(srot_block, "rot_center_y", scalar_rotation.rot_center_y);
        scalar_rotation.peak_center_x = get_double(srot_block, "peak_center_x", scalar_rotation.peak_center_x);
        scalar_rotation.peak_center_y = get_double(srot_block, "peak_center_y", scalar_rotation.peak_center_y);
        scalar_rotation.peak_radius   = get_double(srot_block, "peak_radius", scalar_rotation.peak_radius);
        scalar_rotation.diffusivity   = get_double(srot_block, "diffusivity", scalar_rotation.diffusivity);
        scalar_rotation.dom_radius    = get_double(srot_block, "dom_radius", scalar_rotation.dom_radius);
        scalar_rotation.bessel_modes  = get_int(srot_block, "bessel_modes", scalar_rotation.bessel_modes);
        scalar_rotation.scheme        = get_string(srot_block, "scheme", scalar_rotation.scheme);
    }

    // 11. Transport scalaire générique couplé Navier-Stokes / VOF / Brinkman (Palier P2)
    std::string st_block = extract_value(json, "scalar_transport");
    if (!st_block.empty()) {
        scalar_transport.enabled                = get_bool(st_block, "enabled", scalar_transport.enabled);
        scalar_transport.field_name             = get_string(st_block, "field_name", scalar_transport.field_name);
        scalar_transport.scheme                 = get_string(st_block, "scheme", scalar_transport.scheme);
        scalar_transport.diffusivity            = get_double(st_block, "diffusivity", scalar_transport.diffusivity);
        scalar_transport.phase_confined         = get_bool(st_block, "phase_confined", scalar_transport.phase_confined);
        scalar_transport.water_threshold        = get_double(st_block, "water_threshold", scalar_transport.water_threshold);
        scalar_transport.mask_obstacles         = get_bool(st_block, "mask_obstacles", scalar_transport.mask_obstacles);
        scalar_transport.drop_outflow_particles = get_bool(st_block, "drop_outflow_particles", scalar_transport.drop_outflow_particles);
        scalar_transport.write_diagnostics      = get_bool(st_block, "write_diagnostics", scalar_transport.write_diagnostics);
        scalar_transport.ic_value               = get_double(st_block, "ic_value", scalar_transport.ic_value);
        scalar_transport.ic_type                = get_string(st_block, "ic_type", scalar_transport.ic_type);
        scalar_transport.ic_x0                  = get_double(st_block, "ic_x0", scalar_transport.ic_x0);
        scalar_transport.ic_y0                  = get_double(st_block, "ic_y0", scalar_transport.ic_y0);
        scalar_transport.ic_x1                  = get_double(st_block, "ic_x1", scalar_transport.ic_x1);
        scalar_transport.ic_y1                  = get_double(st_block, "ic_y1", scalar_transport.ic_y1);
        scalar_transport.ic_xc                  = get_double(st_block, "ic_xc", scalar_transport.ic_xc);
        scalar_transport.ic_yc                  = get_double(st_block, "ic_yc", scalar_transport.ic_yc);
        scalar_transport.ic_radius              = get_double(st_block, "ic_radius", scalar_transport.ic_radius);

        scalar_transport.station_x.clear();
        std::string stn_arr = extract_value(st_block, "station_x");
        if (!stn_arr.empty()) {
            std::string inner = stn_arr;
            std::replace(inner.begin(), inner.end(), '[', ' ');
            std::replace(inner.begin(), inner.end(), ']', ' ');
            std::replace(inner.begin(), inner.end(), ',', ' ');
            std::istringstream iss_st(inner);
            double xv = 0.0;
            while (iss_st >> xv) scalar_transport.station_x.push_back(xv);
        }

        scalar_transport.sources.clear();
        std::string src_arr = extract_value(st_block, "sources");
        if (!src_arr.empty()) {
            size_t pos = 0;
            while ((pos = src_arr.find('{', pos)) != std::string::npos) {
                size_t end_pos = src_arr.find('}', pos);
                if (end_pos == std::string::npos) break;
                std::string sb = src_arr.substr(pos, end_pos - pos + 1);
                ScalarSourceConfig sc_item;
                sc_item.type    = get_string(sb, "type", sc_item.type);
                sc_item.x0      = get_double(sb, "x0", sc_item.x0);
                sc_item.y0      = get_double(sb, "y0", sc_item.y0);
                sc_item.x1      = get_double(sb, "x1", sc_item.x1);
                sc_item.y1      = get_double(sb, "y1", sc_item.y1);
                sc_item.xc      = get_double(sb, "xc", sc_item.xc);
                sc_item.yc      = get_double(sb, "yc", sc_item.yc);
                sc_item.radius  = get_double(sb, "radius", sc_item.radius);
                sc_item.rate    = get_double(sb, "rate", sc_item.rate);
                sc_item.t_start = get_double(sb, "t_start", sc_item.t_start);
                sc_item.t_end   = get_double(sb, "t_end", sc_item.t_end);
                scalar_transport.sources.push_back(sc_item);
                pos = end_pos + 1;
            }
        }
    }

    // 12. Transport sédimentaire actif et courants de turbidité (Palier P3)
    std::string sed_block = extract_value(json, "sediment");
    if (!sed_block.empty()) {
        sediment.enabled                = get_bool(sed_block, "enabled", sediment.enabled);
        sediment.field_name             = get_string(sed_block, "field_name", sediment.field_name);
        sediment.scheme                 = get_string(sed_block, "scheme", sediment.scheme);
        sediment.buoyancy_mode          = get_string(sed_block, "buoyancy_mode", sediment.buoyancy_mode);
        sediment.settling_model         = get_string(sed_block, "settling_model", sediment.settling_model);
        sediment.settling_splitting     = get_string(sed_block, "settling_splitting", sediment.settling_splitting);
        sediment.viscosity_model        = get_string(sed_block, "viscosity_model", sediment.viscosity_model);
        sediment.rho_s                  = get_double(sed_block, "rho_s", sediment.rho_s);
        sediment.beta_s                 = get_double(sed_block, "beta_s", sediment.beta_s);
        sediment.S_ref                  = get_double(sed_block, "S_ref", sediment.S_ref);
        sediment.S_max                  = get_double(sed_block, "S_max", sediment.S_max);
        sediment.rz_exponent            = get_double(sed_block, "rz_exponent", sediment.rz_exponent);
        sediment.w_s0                   = get_double(sed_block, "w_s0", sediment.w_s0);
        sediment.diffusivity            = get_double(sed_block, "diffusivity", sediment.diffusivity);
        sediment.bed_flux_enabled       = get_bool(sed_block, "bed_flux_enabled", sediment.bed_flux_enabled);
        sediment.deposit_on_obstacles   = get_bool(sed_block, "deposit_on_obstacles", sediment.deposit_on_obstacles);
        sediment.tau_cd                 = get_double(sed_block, "tau_cd", sediment.tau_cd);
        sediment.tau_ce                 = get_double(sed_block, "tau_ce", sediment.tau_ce);
        sediment.M_e                    = get_double(sed_block, "M_e", sediment.M_e);
        sediment.erodible_infinite_bed  = get_bool(sed_block, "erodible_infinite_bed", sediment.erodible_infinite_bed);
        sediment.initial_bed_mass       = get_double(sed_block, "initial_bed_mass", sediment.initial_bed_mass);
        sediment.phase_confined         = get_bool(sed_block, "phase_confined", sediment.phase_confined);
        sediment.water_threshold        = get_double(sed_block, "water_threshold", sediment.water_threshold);
        sediment.mask_obstacles         = get_bool(sed_block, "mask_obstacles", sediment.mask_obstacles);
        sediment.drop_outflow_particles = get_bool(sed_block, "drop_outflow_particles", sediment.drop_outflow_particles);
        sediment.write_diagnostics      = get_bool(sed_block, "write_diagnostics", sediment.write_diagnostics);
        sediment.ic_type                = get_string(sed_block, "ic_type", sediment.ic_type);
        sediment.ic_value               = get_double(sed_block, "ic_value", sediment.ic_value);
        sediment.ic_x0                  = get_double(sed_block, "ic_x0", sediment.ic_x0);
        sediment.ic_y0                  = get_double(sed_block, "ic_y0", sediment.ic_y0);
        sediment.ic_x1                  = get_double(sed_block, "ic_x1", sediment.ic_x1);
        sediment.ic_y1                  = get_double(sed_block, "ic_y1", sediment.ic_y1);
        sediment.ic_xc                  = get_double(sed_block, "ic_xc", sediment.ic_xc);
        sediment.ic_yc                  = get_double(sed_block, "ic_yc", sediment.ic_yc);
        sediment.ic_radius              = get_double(sed_block, "ic_radius", sediment.ic_radius);

        sediment.station_x.clear();
        std::string stn_arr = extract_value(sed_block, "station_x");
        if (!stn_arr.empty()) {
            std::string inner = stn_arr;
            std::replace(inner.begin(), inner.end(), '[', ' ');
            std::replace(inner.begin(), inner.end(), ']', ' ');
            std::replace(inner.begin(), inner.end(), ',', ' ');
            std::istringstream iss_st(inner);
            double xv = 0.0;
            while (iss_st >> xv) sediment.station_x.push_back(xv);
        }

        sediment.sources.clear();
        std::string src_arr = extract_value(sed_block, "sources");
        if (!src_arr.empty()) {
            size_t pos = 0;
            while ((pos = src_arr.find('{', pos)) != std::string::npos) {
                size_t end_pos = src_arr.find('}', pos);
                if (end_pos == std::string::npos) break;
                std::string sb = src_arr.substr(pos, end_pos - pos + 1);
                ScalarSourceConfig sc_item;
                sc_item.type    = get_string(sb, "type", sc_item.type);
                sc_item.x0      = get_double(sb, "x0", sc_item.x0);
                sc_item.y0      = get_double(sb, "y0", sc_item.y0);
                sc_item.x1      = get_double(sb, "x1", sc_item.x1);
                sc_item.y1      = get_double(sb, "y1", sc_item.y1);
                sc_item.xc      = get_double(sb, "xc", sc_item.xc);
                sc_item.yc      = get_double(sb, "yc", sc_item.yc);
                sc_item.radius  = get_double(sb, "radius", sc_item.radius);
                sc_item.rate    = get_double(sb, "rate", sc_item.rate);
                sc_item.t_start = get_double(sb, "t_start", sc_item.t_start);
                sc_item.t_end   = get_double(sb, "t_end", sc_item.t_end);
                sediment.sources.push_back(sc_item);
                pos = end_pos + 1;
            }
        }
    }

    std::string turb_block = extract_value(json, "turbulence");
    if (!turb_block.empty()) {
        turbulence.enabled                     = get_bool(turb_block, "enabled", turbulence.enabled);
        turbulence.model                       = get_string(turb_block, "model", turbulence.model);
        turbulence.C_s                         = get_double(turb_block, "C_s", turbulence.C_s);
        turbulence.C_w                         = get_double(turb_block, "C_w", turbulence.C_w);
        turbulence.C_v                         = get_double(turb_block, "C_v", turbulence.C_v);
        turbulence.Pr_t                        = get_double(turb_block, "Pr_t", turbulence.Pr_t);
        turbulence.Sc_t_phi                    = get_double(turb_block, "Sc_t_phi", turbulence.Sc_t_phi);
        turbulence.Sc_t_S                      = get_double(turb_block, "Sc_t_S", turbulence.Sc_t_S);
        turbulence.wall_damping                = get_string(turb_block, "wall_damping", turbulence.wall_damping);
        turbulence.two_phase_water_only        = get_bool(turb_block, "two_phase_water_only", turbulence.two_phase_water_only);
        turbulence.buoyancy_damping            = get_bool(turb_block, "buoyancy_damping", turbulence.buoyancy_damping);
        turbulence.u_star                      = get_double(turb_block, "u_star", turbulence.u_star);
        turbulence.channel_height              = get_double(turb_block, "channel_height", turbulence.channel_height);
        turbulence.wall_stress_model           = get_string(turb_block, "wall_stress_model", turbulence.wall_stress_model);
        turbulence.bed_Cd                      = get_double(turb_block, "bed_Cd", turbulence.bed_Cd);
        turbulence.roughness_ks                = get_double(turb_block, "roughness_ks", turbulence.roughness_ks);
        turbulence.fix_thermal_boussinesq_sign = get_bool(turb_block, "fix_thermal_boussinesq_sign", turbulence.fix_thermal_boussinesq_sign);
    }

    // Biofilm poreux Darcy-Brinkman-Stokes (Palier B1)
    std::string bio_block = extract_value(json, "biofilm");
    if (!bio_block.empty()) {
        biofilm.enabled             = get_bool(bio_block, "enabled", biofilm.enabled);
        biofilm.perm_model          = get_string(bio_block, "perm_model", biofilm.perm_model);
        biofilm.K0_bio              = get_double(bio_block, "K0_bio", biofilm.K0_bio);
        biofilm.rho_bio             = get_double(bio_block, "rho_bio", biofilm.rho_bio);
        biofilm.eps_min             = get_double(bio_block, "eps_min", biofilm.eps_min);
        biofilm.les_damping_mode    = get_string(bio_block, "les_damping_mode", biofilm.les_damping_mode);
        biofilm.les_damping_exp     = get_double(bio_block, "les_damping_exp", biofilm.les_damping_exp);
        biofilm.eps_turb_thresh     = get_double(bio_block, "eps_turb_thresh", biofilm.eps_turb_thresh);
        biofilm.diffusivity_model   = get_string(bio_block, "diffusivity_model", biofilm.diffusivity_model);
        biofilm.diffusivity_ratio   = get_double(bio_block, "diffusivity_ratio", biofilm.diffusivity_ratio);
        biofilm.allow_scalar_inside = get_bool(bio_block, "allow_scalar_inside", biofilm.allow_scalar_inside);
        biofilm.write_diagnostics   = get_bool(bio_block, "write_diagnostics", biofilm.write_diagnostics);
        biofilm.ic_type             = get_string(bio_block, "ic_type", biofilm.ic_type);
        biofilm.ic_eps0             = get_double(bio_block, "ic_eps0", biofilm.ic_eps0);
        biofilm.ic_x0               = get_double(bio_block, "ic_x0", biofilm.ic_x0);
        biofilm.ic_y0               = get_double(bio_block, "ic_y0", biofilm.ic_y0);
        biofilm.ic_x1               = get_double(bio_block, "ic_x1", biofilm.ic_x1);
        biofilm.ic_y1               = get_double(bio_block, "ic_y1", biofilm.ic_y1);
        biofilm.ic_xc               = get_double(bio_block, "ic_xc", biofilm.ic_xc);
        biofilm.ic_yc               = get_double(bio_block, "ic_yc", biofilm.ic_yc);
        biofilm.ic_radius           = get_double(bio_block, "ic_radius", biofilm.ic_radius);
        biofilm.ic_smooth_delta     = get_double(bio_block, "ic_smooth_delta", biofilm.ic_smooth_delta);
        biofilm.ic_layer_thickness  = get_double(bio_block, "ic_layer_thickness", biofilm.ic_layer_thickness);
        biofilm.reaction_enabled    = get_bool(bio_block, "reaction_enabled", biofilm.reaction_enabled);
        biofilm.growth_enabled      = get_bool(bio_block, "growth_enabled", biofilm.growth_enabled);
        biofilm.kinetics_model      = get_string(bio_block, "kinetics_model", biofilm.kinetics_model);
        biofilm.mu_max              = get_double(bio_block, "mu_max", biofilm.mu_max);
        biofilm.yield_Y             = get_double(bio_block, "yield_Y", biofilm.yield_Y);
        biofilm.Ks                  = get_double(bio_block, "Ks", biofilm.Ks);
        biofilm.kd                  = get_double(bio_block, "kd", biofilm.kd);
        biofilm.tau_in              = get_double(bio_block, "tau_in", biofilm.tau_in);
        biofilm.k_det               = get_double(bio_block, "k_det", biofilm.k_det);
        biofilm.tau_ce_bio          = get_double(bio_block, "tau_ce_bio", biofilm.tau_ce_bio);
        biofilm.k_att               = get_double(bio_block, "k_att", biofilm.k_att);
        biofilm.couple_detachment_to_sediment = get_bool(bio_block, "couple_detachment_to_sediment", biofilm.couple_detachment_to_sediment);
        biofilm.time_accel          = get_double(bio_block, "time_accel", biofilm.time_accel);
        biofilm.update_interval     = std::max(1, get_int(bio_block, "update_interval", biofilm.update_interval));
        biofilm.fct_max_passes      = std::max(1, get_int(bio_block, "fct_max_passes", biofilm.fct_max_passes));
        biofilm.rheology_model      = get_string(bio_block, "rheology_model", biofilm.rheology_model);
        biofilm.eps_hb_K            = get_double(bio_block, "eps_hb_K", biofilm.eps_hb_K);
        biofilm.eps_hb_n            = get_double(bio_block, "eps_hb_n", biofilm.eps_hb_n);
        biofilm.eps_hb_tau_y        = get_double(bio_block, "eps_hb_tau_y", biofilm.eps_hb_tau_y);
        biofilm.eps_hb_m_reg        = get_double(bio_block, "eps_hb_m_reg", biofilm.eps_hb_m_reg);
        biofilm.eps_hb_gamma_min    = get_double(bio_block, "eps_hb_gamma_min", biofilm.eps_hb_gamma_min);
        biofilm.eps_hb_mu_max       = get_double(bio_block, "eps_hb_mu_max", biofilm.eps_hb_mu_max);
        biofilm.eps_cy_mu0          = get_double(bio_block, "eps_cy_mu0", biofilm.eps_cy_mu0);
        biofilm.eps_cy_mu_inf       = get_double(bio_block, "eps_cy_mu_inf", biofilm.eps_cy_mu_inf);
        biofilm.eps_cy_lambda       = get_double(bio_block, "eps_cy_lambda", biofilm.eps_cy_lambda);
        biofilm.eps_cy_n            = get_double(bio_block, "eps_cy_n", biofilm.eps_cy_n);
        biofilm.eps_cy_a            = get_double(bio_block, "eps_cy_a", biofilm.eps_cy_a);
        biofilm.sigma_vm_crit       = get_double(bio_block, "sigma_vm_crit", biofilm.sigma_vm_crit);
        biofilm.k_slough            = get_double(bio_block, "k_slough", biofilm.k_slough);
    }

    // Retour de fonction
    return true;
}

void Config::print() const {
    // Calcul et assignation numérique
    std::cout << "========================================================\n"
              << "       COVOF 2D PARALLELE - CONFIGURATION DU CAS         \n"
              // Calcul et assignation numérique
              << "========================================================\n"
              << " Mode calcul : " << mode << "\n"
              // Calcul et assignation numérique
              << " Maillage : " << nx << " x " << ny << " cellules (Lx = " << lx << " m, Ly = " << ly << " m)\n"
              // Calcul de la résolution géométrique de cellule
              << " dx = " << lx / nx << " m, dy = " << ly / ny << " m\n"
              << " Physique : " << (enable_two_phase ? "Diphasique" : "Monophasique")
              << " | Convection : " << (enable_convection ? "Oui" : "Non")
              << " | Tension de surface : " << (enable_surface_tension ? "Oui" : "Non") << "\n";
    // Évaluation de la condition de contrôle
    if (!obstacles.empty()) {
        std::cout << " Obstacles immerges : " << obstacles.size() << " defini(s) [Brinkman]\n";
        // Boucle d'itération algorithmique
        const size_t n_print = std::min<size_t>(obstacles.size(), 16);
        for (size_t i = 0; i < n_print; ++i) {
            if (obstacles[i].type == "ROUGH_BED_SINUS") {
                std::cout << "   - Obstacle " << i + 1 << " [SINUS] : [" << obstacles[i].x0 << ", " << obstacles[i].x1
                          << "], y0=" << obstacles[i].y0 << ", A=" << obstacles[i].amplitude
                          << ", lambda=" << obstacles[i].wavelength << ", K=" << obstacles[i].permeability << "\n";
            } else {
                std::cout << "   - Obstacle " << i + 1 << " : [" << obstacles[i].x0 << ", " << obstacles[i].x1
                          // Calcul et assignation numérique
                          << "] x [" << obstacles[i].y0 << ", " << obstacles[i].y1 << "], K=" << obstacles[i].permeability << "\n";
            }
        }
        if (obstacles.size() > n_print) {
            std::cout << "   ... (" << (obstacles.size() - n_print) << " autre(s) obstacle(s) masque(s))\n";
        }
    }
    // Calcul et assignation numérique
    std::cout << " Fluide 1 : rho=" << fluid1.rho << " kg/m3, mu=" << fluid1.mu << " Pa.s";
    if (compressible) {
        std::cout << " | EOS=" << fluid1.eos << ", chi_T=" << fluid1.chi_T << " Pa^-1, gamma=" << fluid1.gamma;
    }
    std::cout << "\n";
    // Évaluation de la condition de contrôle
    if (enable_two_phase) {
        // Calcul et assignation numérique
        std::cout << " Fluide 2 : rho=" << fluid2.rho << " kg/m3, mu=" << fluid2.mu << " Pa.s";
        if (compressible) {
            std::cout << " | EOS=" << fluid2.eos << ", chi_T=" << fluid2.chi_T << " Pa^-1, gamma=" << fluid2.gamma;
        }
        std::cout << "\n"
                  // Calcul et assignation numérique
                  << " Tension superficielle sigma = " << sigma << " N/m\n";
        if (vof.advection_method == "VOF_TVD" || vof.advection_method == "TVD") {
            std::cout << " VOF : Advection=" << vof.advection_method
                      << " (Algebrique, sans reconstruction) | Limiteur=" << vof.tvd_limiter << "\n";
        } else {
            std::cout << " VOF : Advection=" << vof.advection_method
                      << " | Reconstruction=" << vof.reconstruction_method;
            if (vof.use_markers) {
                std::cout << " | Marqueurs CVI=" << vof.marker_advection_scheme
                          << " (N_init=" << vof.markers_per_cell
                          << ", Courbure=" << (vof.marker_curvature ? "Oui" : "Non")
                          << ", NormalesPLIC=" << (vof.marker_normals_plic ? "Oui" : "Non") << ")";
            }
            std::cout << "\n";
        }
    }
    // Calcul et assignation numérique
    std::cout << " Gravite : g = (" << gx << ", " << gy << ") m/s^2\n"
              << "   Schema temporel : " << time_scheme << " | Linearisation convective : " << convective_linearization
              << " | Lissage SVOF : " << (enable_svof_smoothing ? ("Oui (k=" + std::to_string(svof_filter_width) + ")") : "Non") << "\n"
              // Calcul et assignation numérique
              << " Temps : dt = " << dt << " s, t_final = " << t_final << " s\n"
              // Calcul et assignation numérique
              << " Solveur : " << solver.type << " | " << solver.linear_solver
              << " (" << (solver.use_precond ? solver.precond_type : "NONE") << "), tol=" << solver.tol
              // Calcul et assignation numérique
              << ", max_iter=" << solver.max_iter << ", r_al=" << solver.r_al
              << (solver.adaptative_al ? (" (AAL adaptatif, K=" + std::to_string(solver.k_aal) + ")") : "")
              // Calcul et assignation numérique
              << ", uzawa_iter=" << solver.uzawa_iter << "\n";
    if (solver.linear_solver == "MINRES") {
        bool nonsym_op = (mode == "NAVIER_STOKES") &&
                         (enable_convection || compressible ||
                          solver.type == "MONOLITHIC" ||
                          solver.type == "STANDARD_PROJECTION" ||
                          solver.type == "AAL" || solver.type == "C-AAL");
        bool nonsym_prec = solver.use_precond &&
                           (solver.precond_type == "BLOCK_TRIANGULAR" ||
                            solver.precond_type == "ILU0" ||
                            solver.precond_type == "SSOR");
        if (nonsym_op || nonsym_prec) {
            std::cout << " [AVERTISSEMENT CRITIQUE] Solveur MINRES selectionne avec un "
                      << (nonsym_op ? "operateur" : "preconditionneur")
                      << " non symetrique (" << solver.type << " / "
                      << (solver.use_precond ? solver.precond_type : "NONE")
                      << ") : convergence non garantie, preferez BICGSTAB2 ou GMRES.\n";
            std::cerr << "[AVERTISSEMENT CRITIQUE] MINRES avec operateur/preconditionneur non symetrique ("
                      << solver.type << " / " << (solver.use_precond ? solver.precond_type : "NONE")
                      << ") : risque de saturation ou de divergence.\n";
        }
    }
    if (mode == "SCALAR_ROTATION" || vsm.enabled) {
        std::cout << " Transport Scalaire P1 : scheme=" << scalar_rotation.scheme
                  << ", Gamma=" << scalar_rotation.diffusivity << " m^2/s"
                  << " | VSM=" << (vsm.enabled ? "Oui" : "Non");
        if (vsm.enabled) {
            std::cout << " (ppdpc=" << vsm.ppdpc
                      << ", adv=" << vsm.advection_scheme
                      << ", split=" << vsm.time_splitting
                      << ", diff=" << vsm.diffusion_time
                      << ", reseed=" << vsm.reseeding_mode << ")";
        }
        std::cout << "\n";
    }
    if (scalar_transport.enabled) {
        std::cout << " Transport Polluant P2 : scheme=" << scalar_transport.scheme
                  << ", Gamma=" << scalar_transport.diffusivity << " m^2/s"
                  << ", phase_confined=" << (scalar_transport.phase_confined ? "Oui" : "Non")
                  << ", mask_obstacles=" << (scalar_transport.mask_obstacles ? "Oui" : "Non")
                  << ", sources=" << scalar_transport.sources.size() << "\n";
    }
    if (sediment.enabled) {
        std::cout << " Transport Sediments P3 : scheme=" << sediment.scheme
                  << ", buoyancy=" << sediment.buoyancy_mode
                  << ", w_s0=" << sediment.w_s0 << " m/s (" << sediment.settling_model << ")"
                  << ", Gamma_S=" << sediment.diffusivity << " m^2/s"
                  << ", bed_flux=" << (sediment.bed_flux_enabled ? "Oui" : "Non") << "\n";
    }
    if (turbulence.enabled) {
        std::cout << " Turbulence LES P4 : model=" << turbulence.model
                  << ", Sc_t_phi=" << turbulence.Sc_t_phi
                  << ", Sc_t_S=" << turbulence.Sc_t_S
                  << ", Pr_t=" << turbulence.Pr_t
                  << ", damping=" << turbulence.wall_damping
                  << ", bed_tau=" << turbulence.wall_stress_model << "\n";
    }
    if (biofilm.enabled) {
        std::cout << " Biofilm DBS B1/B3 : model=" << biofilm.perm_model
                  << ", K0=" << biofilm.K0_bio << " m^2"
                  << ", rho_bio=" << biofilm.rho_bio << " kg/m^3"
                  << ", eps_min=" << biofilm.eps_min
                  << ", ic=" << biofilm.ic_type << " (eps0=" << biofilm.ic_eps0 << ")"
                  << ", react=" << (biofilm.reaction_enabled ? "Oui" : "Non")
                  << ", growth=" << (biofilm.growth_enabled ? "Oui" : "Non")
                  << ", rheo=" << biofilm.rheology_model
                  << ", k_slough=" << biofilm.k_slough << "\n";
    }
    std::cout << " Sorties : Dossier '" << output.output_dir << "', intervalle VTK=" << output.vtk_interval << "\n"
              // Calcul et assignation numérique
              << "========================================================\n";
}

} // namespace covof
