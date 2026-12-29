#pragma once

#include "Mesh.hpp"
#include <vector>
#include <string>
#include <memory>
#include <functional>

namespace covof {
class NavierStokesSolver;
class FlowFields;

/**
 * @brief Classe de base abstraite pour tous les préconditionneurs (Standard CFD / COVOF 2D)
 * Permet l'extension et la création facile de nouveaux préconditionneurs par héritage.
 */
class PreconditionerBase {
public:
    // Calcul et assignation numérique
    virtual ~PreconditionerBase() = default;

    /**
     * @brief Initialise le préconditionneur avec l'opérateur Navier-Stokes
     */
    virtual void init(const NavierStokesSolver* solver) = 0;

    /**
     * @brief Met à jour les coefficients du préconditionneur si les propriétés ou le pas de temps changent
     */
    virtual void update(const FlowFields& fields, double dt) = 0;

    /**
     * @brief Applique l'action du préconditionneur : r = P^{-1} * z
     */
    virtual void apply(const std::vector<double>& z, std::vector<double>& r) const = 0;

    /**
     * @brief Renvoie le nom identifiant du préconditionneur
     */
    virtual std::string get_name() const = 0;
};

/**
 * @brief Préconditionneur Diagonal de Jacobi
 * P = Diag(A)
 * Idéal pour le parallélisme massif et les formulations par Lagrangien Augmenté.
 */
class JacobiPreconditioner : public PreconditionerBase {
public:
    // Calcul et assignation numérique
    const NavierStokesSolver* ns_solver = nullptr;

    void init(const NavierStokesSolver* solver) override;
    void update(const FlowFields& fields, double dt) override;
    void apply(const std::vector<double>& z, std::vector<double>& r) const override;
    // Déclaration de variable typée
    std::string get_name() const override { return "JACOBI"; }
};

/**
 * @brief Préconditionneur SSOR (Symmetric Successive Over-Relaxation)
 * P = 1/(2-w) * (D/w + L) * (D/w)^{-1} * (D/w + U)
 */
class SSORPreconditioner : public PreconditionerBase {
public:
    // Calcul et assignation numérique
    const NavierStokesSolver* ns_solver = nullptr;
    // Déclaration de variable typée
    double omega = 1.0; // Facteur de relaxation (defaut Gauss-Seidel symetrique)

    void init(const NavierStokesSolver* solver) override;
    void update(const FlowFields& fields, double dt) override;
    void apply(const std::vector<double>& z, std::vector<double>& r) const override;
    // Déclaration de variable typée
    std::string get_name() const override { return "SSOR"; }
};

struct CSRILU0 {
    int nrows = 0;
    std::vector<int> row_ptr;
    std::vector<int> col_idx;
    std::vector<int> diag_pos;
    std::vector<double> lu_vals;

    void factorize(const class CSRMatrix& mat);
    void solve(const std::vector<double>& rhs, int offset, std::vector<double>& sol) const;
};

/**
 * @brief Préconditionneur Red-Black SSOR à parité globale MPI
 */
class RBSSORPreconditioner : public PreconditionerBase {
public:
    const NavierStokesSolver* ns_solver = nullptr;
    double omega = 1.0;

    void init(const NavierStokesSolver* solver) override;
    void update(const FlowFields& fields, double dt) override;
    void apply(const std::vector<double>& z, std::vector<double>& r) const override;
    std::string get_name() const override { return "RB_SSOR"; }
};

/**
 * @brief Préconditionneur ILU(0) (Incomplete LU à remplissage nul)
 * Factorisation incomplète locale sur chaque sous-domaine Cartésien.
 */
class ILU0Preconditioner : public PreconditionerBase {
public:
    const NavierStokesSolver* ns_solver = nullptr;
    std::vector<double> ilu_diag;
    CSRILU0 ilu_u, ilu_v, ilu_p;
    bool use_csr_ilu = false;

    void init(const NavierStokesSolver* solver) override;
    void update(const FlowFields& fields, double dt) override;
    void apply(const std::vector<double>& z, std::vector<double>& r) const override;
    std::string get_name() const override { return "ILU0"; }
};

/**
 * @brief Préconditionneur par Blocs Triangulaires (Annexe E thèse M. El Ouafa / El Ouafa et al. 2023)
 * Dédié au système tout-couplé vitesse-pression avec approximation du complément de Schur.
 *   P = [ D_u   G ]
 *       [  0    S ]
 * où S = G^T D^{-1} G - C_p (Laplacien discret diphasique à densité variable).
 */
class BlockTriangularPreconditioner : public PreconditionerBase {
public:
    const NavierStokesSolver* ns_solver = nullptr;

    int nx = 0;
    int ny = 0;
    int u_nx = 0;
    int v_ny = 0;
    double dx = 0.0;
    double dy = 0.0;
    double dvol = 0.0;
    double r_al = 1000.0;
    int n_sweeps = 4;
    int n_schur_sweeps = 12;
    double ssor_omega = 1.25;

    mutable std::vector<double> r_p;
    mutable std::vector<double> rp_halo;
    mutable std::vector<double> rhs_u;
    mutable std::vector<double> rhs_v;
    mutable std::vector<double> r_u;
    mutable std::vector<double> ru_halo;
    mutable std::vector<double> r_v;
    mutable std::vector<double> rv_halo;
    mutable std::vector<double> pcd_tmp;
    mutable std::vector<double> pcd_rhs;
    mutable std::vector<double> rp_visc;
    mutable std::vector<double> b_mg_u;
    mutable std::vector<double> b_mg_v;
    const FlowFields* fields_ptr = nullptr;
    double last_dt = 1.0;

    void init(const NavierStokesSolver* solver) override;
    void update(const FlowFields& fields, double dt) override;
    void apply(const std::vector<double>& z, std::vector<double>& r) const override;
    std::string get_name() const override { return "BLOCK_TRIANGULAR"; }
};

/**
 * @brief Préconditionneur Personnalisé (Hook développeur)
 * Permet au développeur d'injecter une fonction lambda ou un foncteur C++ arbitraire sans modifier le code source.
 */
class CustomPreconditioner : public PreconditionerBase {
public:
    // Calcul et assignation numérique
    using ApplyFunc = std::function<void(const std::vector<double>&, std::vector<double>&)>;
    ApplyFunc custom_apply;
    // Déclaration de variable typée
    std::string custom_name = "CUSTOM";

    void init(const NavierStokesSolver* solver) override;
    void update(const FlowFields& fields, double dt) override;
    void apply(const std::vector<double>& z, std::vector<double>& r) const override;
    // Déclaration de variable typée
    std::string get_name() const override { return custom_name; }

    // Calcul et assignation numérique
    void set_custom_operator(ApplyFunc func, const std::string& name = "USER_DEFINED") {
        // Calcul et assignation numérique
        custom_apply = func;
        // Calcul et assignation numérique
        custom_name = name;
    }
};

/**
 * @brief Fabrique de préconditionneurs (Factory Pattern)
 */
class PreconditionerFactory {
public:
    static std::unique_ptr<PreconditionerBase> create(const std::string& type);
};

// Alias de rétrocompatibilité
using BlockPreconditioner = PreconditionerBase;

} // namespace covof
