#pragma once

#include "Types.hpp"
#include <string>
#include <cmath>
#include <algorithm>

namespace covof {

/**
 * @brief Modèle d'Équation d'État (EOS) pour les écoulements compressibles / All-Mach
 * Référence : Fluids 2024, 9, 90 (El Ouafa et al.) et Le Métayer & Saurel (2016)
 */
class EOS {
public:
    enum class Type {
        INCOMPRESSIBLE,
        LINEAR,
        IDEAL_GAS,
        NASG
    };

    static Type parse_type(const std::string& name) {
        if (name == "LINEAR" || name == "ACOUSTIC") return Type::LINEAR;
        if (name == "IDEAL_GAS" || name == "PERFECT_GAS") return Type::IDEAL_GAS;
        if (name == "NASG" || name == "STIFFENED_GAS") return Type::NASG;
        return Type::INCOMPRESSIBLE;
    }

    /**
     * @brief Calcule le coefficient de compressibilité isotherme chi_T = (1/rho)*(drho/dp)_T [1/Pa]
     */
    static double compute_chi_T(Type type, const FluidProperties& props, double p, double T, double rho) {
        switch (type) {
            case Type::INCOMPRESSIBLE:
                return 0.0;
            case Type::LINEAR:
                return props.chi_T;
            case Type::IDEAL_GAS: {
                double p_pos = std::max(1.0e-12, p);
                return 1.0 / p_pos;
            }
            case Type::NASG: {
                double p_total = std::max(1.0e-12, p + props.p_inf);
                double rho_pos = std::max(1.0e-12, rho);
                return std::max(0.0, 1.0 - rho_pos * props.b_nasg) / p_total;
            }
            default:
                return 0.0;
        }
    }

    /**
     * @brief Calcule la masse volumique rho(p, T) [kg/m^3]
     */
    static double compute_density(Type type, const FluidProperties& props, double p, double T, double p_ref = 1.01325e5) {
        switch (type) {
            case Type::INCOMPRESSIBLE:
                return props.rho;
            case Type::LINEAR:
                return props.rho * (1.0 + props.chi_T * (p - p_ref));
            case Type::IDEAL_GAS: {
                double T_pos = std::max(1.0e-12, T);
                double r = (props.r_gas > 0.0) ? props.r_gas : 287.05;
                return p / (r * T_pos);
            }
            case Type::NASG: {
                double p_inf = props.p_inf;
                double b = props.b_nasg;
                double gamma = (props.gamma > 1.0) ? props.gamma : 1.4;
                double r_eff = (props.cv > 0.0)
                                   ? ((gamma - 1.0) * props.cv)
                                   : ((props.r_gas > 0.0) ? props.r_gas : (gamma - 1.0) * 717.5);
                double T_pos = std::max(1.0e-12, T);
                double p_num = p + p_inf;
                double denom = r_eff * T_pos + b * p_num;
                if (denom > 1.0e-30 && p_num > 0.0) {
                    return p_num / denom;
                }
                return props.rho;
            }
            default:
                return props.rho;
        }
    }

    /**
     * @brief Calcule le coefficient de dilatation thermique EOS beta_EOS = (1/rho)*(drho/dT)_p [1/K]
     */
    static double compute_beta_thermal(Type type, const FluidProperties& props, double p, double T, double rho) {
        switch (type) {
            case Type::IDEAL_GAS: {
                double T_pos = std::max(1.0e-12, T);
                return -1.0 / T_pos;
            }
            case Type::NASG: {
                double p_total = std::max(1.0e-12, p + props.p_inf);
                double gamma = (props.gamma > 1.0) ? props.gamma : 1.4;
                double cv = (props.cv > 0.0) ? props.cv : ((props.r_gas > 0.0) ? props.r_gas / (gamma - 1.0) : 717.5);
                double rho_pos = std::max(1.0e-12, rho);
                return -rho_pos * (gamma - 1.0) * cv / p_total;
            }
            default:
                return 0.0;
        }
    }

    /**
     * @brief Calcule la température à partir de l'énergie totale e et de la vitesse v [K]
     * Éq. 11 de l'article : T = (gamma - 1)/r * (e - ||v||^2 / 2)
     */
    static double compute_temperature(Type type, const FluidProperties& props, double e, double v_sq, double rho = 0.0) {
        if (type == Type::INCOMPRESSIBLE || type == Type::LINEAR) {
            return 300.0; // Isotherme par défaut
        }
        double e_int = e - 0.5 * v_sq;
        double gamma = (props.gamma > 1.0) ? props.gamma : 1.4;
        if (type == Type::NASG) {
            double cv = (props.cv > 0.0) ? props.cv : ((props.r_gas > 0.0) ? props.r_gas / (gamma - 1.0) : 717.5);
            double covol = (rho > 1.0e-12) ? std::max(0.0, 1.0 / rho - props.b_nasg) : 0.0;
            return std::max(1.0e-12, (e_int - props.q_nasg - props.p_inf * covol) / cv);
        }
        double u = std::max(1.0e-12, e_int);
        double r = (props.r_gas > 0.0) ? props.r_gas : ((props.cv > 0.0) ? (gamma - 1.0) * props.cv : 287.05);
        return (gamma - 1.0) / r * u;
    }

    /**
     * @brief Vitesse du son c_s [m/s]
     */
    static double compute_sound_speed(Type type, const FluidProperties& props, double p, double rho, double T) {
        switch (type) {
            case Type::INCOMPRESSIBLE:
                return 1.0e5; // Vitesse acoustique quasi-infinie
            case Type::LINEAR: {
                if (props.chi_T > 0.0 && rho > 0.0) return 1.0 / std::sqrt(rho * props.chi_T);
                return 1500.0;
            }
            case Type::IDEAL_GAS: {
                double gamma = (props.gamma > 1.0) ? props.gamma : 1.4;
                double r = (props.r_gas > 0.0) ? props.r_gas : 287.05;
                return std::sqrt(gamma * r * std::max(1.0e-12, T));
            }
            case Type::NASG: {
                double gamma = (props.gamma > 1.0) ? props.gamma : 1.4;
                double rho_pos = std::max(1.0e-12, rho);
                double p_total = std::max(1.0e-12, p + props.p_inf);
                double denom = std::max(1.0e-12, rho_pos * std::max(1.0e-6, 1.0 - props.b_nasg * rho_pos));
                return std::sqrt(gamma * p_total / denom);
            }
            default:
                return 1500.0;
        }
    }
};

} // namespace covof
