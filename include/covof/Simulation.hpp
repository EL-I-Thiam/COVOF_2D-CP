#pragma once

#include "Config.hpp"
#include "Mesh.hpp"
#include "Field.hpp"
#include "InterfaceTracker.hpp"
#include "NavierStokesSolver.hpp"
#include "Preconditioner.hpp"
#include "LinearSolver.hpp"
#include "VTKWriter.hpp"
#include "ScalarVsmSolver.hpp"

namespace covof {
/**
 * @brief Orchestrateur principal de la simulation CFD diphasique tout-couplée 2D
 */
class Simulation {
public:
    Config config;
    Mesh2D mesh;
    FlowFields fields;
    InterfaceTracker tracker;
    NavierStokesSolver ns_solver;
    std::unique_ptr<PreconditionerBase> precond;
    std::unique_ptr<LinearSolverBase> linear_solver;
    VTKWriter vtk_writer;
    ScalarVsmSolver scalar_vsm_solver;
    ScalarVsmSolver sediment_vsm_solver;

    // Calcul et assignation numérique
    Simulation() = default;

    /**
     * @brief Configure et initialise l'ensemble des modules physiques et numériques
     */
    bool init(MPI_Comm comm, const std::string& config_file);

    /**
     * @brief Exécute la boucle temporelle jusqu'à t_final
     */
    void run();

    /**
     * @brief Résout le problème de vérification du Laplacien analytique (Cas 3.1 Référence Académique)
     */
    void run_laplacian();

    /**
     * @brief Résout le problème du Laplacien avec conditions de Neumann non homogènes
     */
    void run_laplacian_cas3_2();

    /**
     * @brief Exporte les résultats et calculs d'erreurs pour le cas de Poiseuille stationnaire
     */
    void export_poiseuille_results(int total_step, double final_time, double cpu_time);

    /**
     * @brief Exporte les résultats et calculs d'erreurs pour le cas de Poiseuille instationnaire
     */
    void export_poiseuille_unsteady_results(int total_step, double final_time, double cpu_time);

    /**
     * @brief Résout le problème d'advection d'une tâche dans un vortex avec cisaillement (Cas 3.19 Référence Académique)
     */
    void run_vortex_advection();

    /**
     * @brief Résout le benchmark P1 d'advection-diffusion scalaire : pic conique en rotation solide (Bessel-Struve)
     */
    void run_scalar_rotation();

    /**
     * @brief Calcule le pas de temps adaptatif selon les critères CFL, viscosité et tension superficielle
     */
    double compute_time_step() const;

    /**
     * @brief Exporte les diagnostics temporels du panache scalaire (Palier P2)
     */
    void write_scalar_plume_diagnostics(int step, double t, bool init_header);

    /**
     * @brief Exporte les diagnostics temporels du transport sédimentaire & turbidité (Palier P3)
     */
    void write_sediment_diagnostics(int step, double t, bool init_header);

    /**
     * @brief Exporte les diagnostics du biofilm poreux Kozeny-Carman (Palier B1)
     */
    void write_biofilm_diagnostics(int step, double t, bool init_header);
};

} // namespace covof
