#include "covof/MpiComm.hpp"
#include <algorithm>
#include <cmath>

namespace covof {
void MpiComm::sync_cell_scalar(const Mesh2D& mesh, std::vector<double>& field) {
    // Déclaration de variable typée
    int nx = mesh.nx_local;
    // Déclaration de variable typée
    int ny = mesh.ny_local;

    // Évaluation de la condition de contrôle
    if (mesh.num_procs == 1) {
        if (!mesh.is_boundary_left) {
            for (int j = 0; j <= ny + 1; ++j) {
                field[mesh.cell_idx(0, j)]      = field[mesh.cell_idx(nx, j)];
                field[mesh.cell_idx(nx + 1, j)] = field[mesh.cell_idx(1, j)];
            }
        }
        if (!mesh.is_boundary_bottom) {
            for (int i = 0; i <= nx + 1; ++i) {
                field[mesh.cell_idx(i, 0)]      = field[mesh.cell_idx(i, ny)];
                field[mesh.cell_idx(i, ny + 1)] = field[mesh.cell_idx(i, 1)];
            }
        }
        return;
    }

    // Déclaration de variable typée
    std::vector<double> send_left(ny), recv_left(ny);
    // Déclaration de variable typée
    std::vector<double> send_right(ny), recv_right(ny);
    // Déclaration de variable typée
    std::vector<double> send_bot(nx + 2), recv_bot(nx + 2);
    // Déclaration de variable typée
    std::vector<double> send_top(nx + 2), recv_top(nx + 2);

    // Préparation des buffers X
    for (int j = 1; j <= ny; ++j) {
        // Calcul et assignation numérique
        send_left[j - 1]  = field[mesh.cell_idx(1, j)];
        // Calcul et assignation numérique
        send_right[j - 1] = field[mesh.cell_idx(nx, j)];
    }

    // Appel de communication ou synchronisation parallèle OpenMPI
    MPI_Request reqs[8];
    // Déclaration de variable typée
    int n_reqs = 0;

    // Échanges Est-Ouest
    if (mesh.rank_left != MPI_PROC_NULL) {
        // Appel de communication ou synchronisation parallèle OpenMPI
        MPI_Irecv(recv_left.data(), ny, MPI_DOUBLE, mesh.rank_left, 10, mesh.comm, &reqs[n_reqs++]);
        // Appel de communication ou synchronisation parallèle OpenMPI
        MPI_Isend(send_left.data(), ny, MPI_DOUBLE, mesh.rank_left, 11, mesh.comm, &reqs[n_reqs++]);
    }
    // Évaluation de la condition de contrôle
    if (mesh.rank_right != MPI_PROC_NULL) {
        // Appel de communication ou synchronisation parallèle OpenMPI
        MPI_Irecv(recv_right.data(), ny, MPI_DOUBLE, mesh.rank_right, 11, mesh.comm, &reqs[n_reqs++]);
        // Appel de communication ou synchronisation parallèle OpenMPI
        MPI_Isend(send_right.data(), ny, MPI_DOUBLE, mesh.rank_right, 10, mesh.comm, &reqs[n_reqs++]);
    }

    // Appel de communication ou synchronisation parallèle OpenMPI
    MPI_Waitall(n_reqs, reqs, MPI_STATUSES_IGNORE);
    // Calcul et assignation numérique
    n_reqs = 0;

    // Évaluation de la condition de contrôle
    if (mesh.rank_left != MPI_PROC_NULL) {
        // Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
        for (int j = 1; j <= ny; ++j) field[mesh.cell_idx(0, j)] = recv_left[j - 1];
    }
    // Évaluation de la condition de contrôle
    if (mesh.rank_right != MPI_PROC_NULL) {
        // Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
        for (int j = 1; j <= ny; ++j) field[mesh.cell_idx(nx + 1, j)] = recv_right[j - 1];
    }

    // Préparation des buffers Y (incluant i = 0 et i = nx + 1 pour propager les 4 coins diagonaux)
    for (int i = 0; i <= nx + 1; ++i) {
        // Calcul et assignation numérique
        send_bot[i] = field[mesh.cell_idx(i, 1)];
        // Calcul et assignation numérique
        send_top[i] = field[mesh.cell_idx(i, ny)];
    }

    // Échanges Nord-Sud
    if (mesh.rank_bottom != MPI_PROC_NULL) {
        // Appel de communication ou synchronisation parallèle OpenMPI
        MPI_Irecv(recv_bot.data(), nx + 2, MPI_DOUBLE, mesh.rank_bottom, 20, mesh.comm, &reqs[n_reqs++]);
        // Appel de communication ou synchronisation parallèle OpenMPI
        MPI_Isend(send_bot.data(), nx + 2, MPI_DOUBLE, mesh.rank_bottom, 21, mesh.comm, &reqs[n_reqs++]);
    }
    // Évaluation de la condition de contrôle
    if (mesh.rank_top != MPI_PROC_NULL) {
        // Appel de communication ou synchronisation parallèle OpenMPI
        MPI_Irecv(recv_top.data(), nx + 2, MPI_DOUBLE, mesh.rank_top, 21, mesh.comm, &reqs[n_reqs++]);
        // Appel de communication ou synchronisation parallèle OpenMPI
        MPI_Isend(send_top.data(), nx + 2, MPI_DOUBLE, mesh.rank_top, 20, mesh.comm, &reqs[n_reqs++]);
    }

    // Appel de communication ou synchronisation parallèle OpenMPI
    MPI_Waitall(n_reqs, reqs, MPI_STATUSES_IGNORE);

    // Évaluation de la condition de contrôle
    if (mesh.rank_bottom != MPI_PROC_NULL) {
        // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
        for (int i = 0; i <= nx + 1; ++i) field[mesh.cell_idx(i, 0)] = recv_bot[i];
    }
    // Évaluation de la condition de contrôle
    if (mesh.rank_top != MPI_PROC_NULL) {
        // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
        for (int i = 0; i <= nx + 1; ++i) field[mesh.cell_idx(i, ny + 1)] = recv_top[i];
    }
}

void MpiComm::accumulate_cell_halo(const Mesh2D& mesh, std::vector<double>& field) {
    const int nx = mesh.nx_local;
    const int ny = mesh.ny_local;

    if (mesh.num_procs == 1) {
        if (!mesh.is_boundary_bottom) {
            for (int i = 0; i <= nx + 1; ++i) {
                field[mesh.cell_idx(i, ny)]     += field[mesh.cell_idx(i, 0)];
                field[mesh.cell_idx(i, 1)]      += field[mesh.cell_idx(i, ny + 1)];
                field[mesh.cell_idx(i, 0)]       = 0.0;
                field[mesh.cell_idx(i, ny + 1)]  = 0.0;
            }
        }
        if (!mesh.is_boundary_left) {
            for (int j = 1; j <= ny; ++j) {
                field[mesh.cell_idx(nx, j)]     += field[mesh.cell_idx(0, j)];
                field[mesh.cell_idx(1, j)]      += field[mesh.cell_idx(nx + 1, j)];
                field[mesh.cell_idx(0, j)]       = 0.0;
                field[mesh.cell_idx(nx + 1, j)]  = 0.0;
            }
        }
        return;
    }

    // Passe 1 (Y) : réduction additive des lignes fantômes j=0 et j=ny+1 (incluant i=0 et i=nx+1)
    std::vector<double> send_bot(nx + 2, 0.0), recv_top(nx + 2, 0.0);
    std::vector<double> send_top(nx + 2, 0.0), recv_bot(nx + 2, 0.0);
    for (int i = 0; i <= nx + 1; ++i) {
        send_bot[i] = field[mesh.cell_idx(i, 0)];
        send_top[i] = field[mesh.cell_idx(i, ny + 1)];
    }

    MPI_Request reqs[8];
    int n_reqs = 0;
    if (mesh.rank_top != MPI_PROC_NULL) {
        MPI_Irecv(recv_top.data(), nx + 2, MPI_DOUBLE, mesh.rank_top, 30, mesh.comm, &reqs[n_reqs++]);
    }
    if (mesh.rank_bottom != MPI_PROC_NULL) {
        MPI_Isend(send_bot.data(), nx + 2, MPI_DOUBLE, mesh.rank_bottom, 30, mesh.comm, &reqs[n_reqs++]);
    }
    if (mesh.rank_bottom != MPI_PROC_NULL) {
        MPI_Irecv(recv_bot.data(), nx + 2, MPI_DOUBLE, mesh.rank_bottom, 31, mesh.comm, &reqs[n_reqs++]);
    }
    if (mesh.rank_top != MPI_PROC_NULL) {
        MPI_Isend(send_top.data(), nx + 2, MPI_DOUBLE, mesh.rank_top, 31, mesh.comm, &reqs[n_reqs++]);
    }
    MPI_Waitall(n_reqs, reqs, MPI_STATUSES_IGNORE);

    if (mesh.rank_top != MPI_PROC_NULL) {
        for (int i = 0; i <= nx + 1; ++i) {
            field[mesh.cell_idx(i, ny)] += recv_top[i];
            field[mesh.cell_idx(i, ny + 1)] = 0.0;
        }
    }
    if (mesh.rank_bottom != MPI_PROC_NULL) {
        for (int i = 0; i <= nx + 1; ++i) {
            field[mesh.cell_idx(i, 1)] += recv_bot[i];
            field[mesh.cell_idx(i, 0)] = 0.0;
        }
    }

    // Passe 2 (X) : réduction additive des colonnes fantômes i=0 et i=nx+1 (pour j=1..ny)
    std::vector<double> send_left(ny, 0.0), recv_right(ny, 0.0);
    std::vector<double> send_right(ny, 0.0), recv_left(ny, 0.0);
    for (int j = 1; j <= ny; ++j) {
        send_left[j - 1]  = field[mesh.cell_idx(0, j)];
        send_right[j - 1] = field[mesh.cell_idx(nx + 1, j)];
    }

    n_reqs = 0;
    if (mesh.rank_right != MPI_PROC_NULL) {
        MPI_Irecv(recv_right.data(), ny, MPI_DOUBLE, mesh.rank_right, 32, mesh.comm, &reqs[n_reqs++]);
    }
    if (mesh.rank_left != MPI_PROC_NULL) {
        MPI_Isend(send_left.data(), ny, MPI_DOUBLE, mesh.rank_left, 32, mesh.comm, &reqs[n_reqs++]);
    }
    if (mesh.rank_left != MPI_PROC_NULL) {
        MPI_Irecv(recv_left.data(), ny, MPI_DOUBLE, mesh.rank_left, 33, mesh.comm, &reqs[n_reqs++]);
    }
    if (mesh.rank_right != MPI_PROC_NULL) {
        MPI_Isend(send_right.data(), ny, MPI_DOUBLE, mesh.rank_right, 33, mesh.comm, &reqs[n_reqs++]);
    }
    MPI_Waitall(n_reqs, reqs, MPI_STATUSES_IGNORE);

    if (mesh.rank_right != MPI_PROC_NULL) {
        for (int j = 1; j <= ny; ++j) {
            field[mesh.cell_idx(nx, j)] += recv_right[j - 1];
            field[mesh.cell_idx(nx + 1, j)] = 0.0;
        }
    }
    if (mesh.rank_left != MPI_PROC_NULL) {
        for (int j = 1; j <= ny; ++j) {
            field[mesh.cell_idx(1, j)] += recv_left[j - 1];
            field[mesh.cell_idx(0, j)] = 0.0;
        }
    }
}

void MpiComm::sync_u(const Mesh2D& mesh, std::vector<double>& u) {
    int nx = mesh.nx_local;
    int ny = mesh.ny_local;

    // Traitement séquentiel avec périodicité
    if (mesh.num_procs == 1) {
        if (!mesh.is_boundary_left) {
            for (int j = 1; j <= ny; ++j) {
                u[mesh.u_idx(0, j)]      = u[mesh.u_idx(nx, j)];
                u[mesh.u_idx(nx + 1, j)] = u[mesh.u_idx(1, j)];
            }
        }
        if (!mesh.is_boundary_bottom) {
            for (int i = 0; i <= nx + 1; ++i) {
                u[mesh.u_idx(i, 0)]      = u[mesh.u_idx(i, ny)];
                u[mesh.u_idx(i, ny + 1)] = u[mesh.u_idx(i, 1)];
            }
        }
        return;
    }

    // u est défini sur les faces verticales i de 1 à nx+1 pour l'intérieur
    std::vector<double> send_left(ny), recv_left(ny);
    // Déclaration de variable typée
    std::vector<double> send_right(ny), recv_right(ny);
    // Déclaration de variable typée
    std::vector<double> send_bot(nx + 2), recv_bot(nx + 2);
    // Déclaration de variable typée
    std::vector<double> send_top(nx + 2), recv_top(nx + 2);

    // Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
    for (int j = 1; j <= ny; ++j) {
        // Calcul et assignation numérique
        send_left[j - 1]  = u[mesh.u_idx(1, j)];
        // Calcul et assignation numérique
        send_right[j - 1] = u[mesh.u_idx(nx, j)];
    }

    // Appel de communication ou synchronisation parallèle OpenMPI
    MPI_Request reqs[8];
    // Déclaration de variable typée
    int n_reqs = 0;

    // Évaluation de la condition de contrôle
    if (mesh.rank_left != MPI_PROC_NULL) {
        // Appel de communication ou synchronisation parallèle OpenMPI
        MPI_Irecv(recv_left.data(), ny, MPI_DOUBLE, mesh.rank_left, 30, mesh.comm, &reqs[n_reqs++]);
        // Appel de communication ou synchronisation parallèle OpenMPI
        MPI_Isend(send_left.data(), ny, MPI_DOUBLE, mesh.rank_left, 31, mesh.comm, &reqs[n_reqs++]);
    }
    // Évaluation de la condition de contrôle
    if (mesh.rank_right != MPI_PROC_NULL) {
        // Appel de communication ou synchronisation parallèle OpenMPI
        MPI_Irecv(recv_right.data(), ny, MPI_DOUBLE, mesh.rank_right, 31, mesh.comm, &reqs[n_reqs++]);
        // Appel de communication ou synchronisation parallèle OpenMPI
        MPI_Isend(send_right.data(), ny, MPI_DOUBLE, mesh.rank_right, 30, mesh.comm, &reqs[n_reqs++]);
    }

    // Appel de communication ou synchronisation parallèle OpenMPI
    MPI_Waitall(n_reqs, reqs, MPI_STATUSES_IGNORE);
    // Calcul et assignation numérique
    n_reqs = 0;

    // Évaluation de la condition de contrôle
    if (mesh.rank_left != MPI_PROC_NULL) {
        // Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
        for (int j = 1; j <= ny; ++j) u[mesh.u_idx(0, j)] = recv_left[j - 1];
    }
    // Évaluation de la condition de contrôle
    if (mesh.rank_right != MPI_PROC_NULL) {
        // Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
        for (int j = 1; j <= ny; ++j) u[mesh.u_idx(nx + 1, j)] = recv_right[j - 1];
    }

    // Échange selon Y
    for (int i = 0; i <= nx + 1; ++i) {
        // Calcul et assignation numérique
        send_bot[i] = u[mesh.u_idx(i, 1)];
        // Calcul et assignation numérique
        send_top[i] = u[mesh.u_idx(i, ny)];
    }

    // Évaluation de la condition de contrôle
    if (mesh.rank_bottom != MPI_PROC_NULL) {
        // Appel de communication ou synchronisation parallèle OpenMPI
        MPI_Irecv(recv_bot.data(), nx + 2, MPI_DOUBLE, mesh.rank_bottom, 40, mesh.comm, &reqs[n_reqs++]);
        // Appel de communication ou synchronisation parallèle OpenMPI
        MPI_Isend(send_bot.data(), nx + 2, MPI_DOUBLE, mesh.rank_bottom, 41, mesh.comm, &reqs[n_reqs++]);
    }
    // Évaluation de la condition de contrôle
    if (mesh.rank_top != MPI_PROC_NULL) {
        // Appel de communication ou synchronisation parallèle OpenMPI
        MPI_Irecv(recv_top.data(), nx + 2, MPI_DOUBLE, mesh.rank_top, 41, mesh.comm, &reqs[n_reqs++]);
        // Appel de communication ou synchronisation parallèle OpenMPI
        MPI_Isend(send_top.data(), nx + 2, MPI_DOUBLE, mesh.rank_top, 40, mesh.comm, &reqs[n_reqs++]);
    }

    // Appel de communication ou synchronisation parallèle OpenMPI
    MPI_Waitall(n_reqs, reqs, MPI_STATUSES_IGNORE);

    // Évaluation de la condition de contrôle
    if (mesh.rank_bottom != MPI_PROC_NULL) {
        // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
        for (int i = 0; i <= nx + 1; ++i) u[mesh.u_idx(i, 0)] = recv_bot[i];
    }
    // Évaluation de la condition de contrôle
    if (mesh.rank_top != MPI_PROC_NULL) {
        // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
        for (int i = 0; i <= nx + 1; ++i) u[mesh.u_idx(i, ny + 1)] = recv_top[i];
    }
}

void MpiComm::sync_v(const Mesh2D& mesh, std::vector<double>& v) {
    int nx = mesh.nx_local;
    int ny = mesh.ny_local;

    // Traitement séquentiel avec périodicité : Y d'abord sur 1..nx, puis X sur 0..ny+1 pour propager les coins
    if (mesh.num_procs == 1) {
        if (!mesh.is_boundary_bottom) {
            for (int i = 1; i <= nx; ++i) {
                v[mesh.v_idx(i, 0)]      = v[mesh.v_idx(i, ny)];
                v[mesh.v_idx(i, ny + 1)] = v[mesh.v_idx(i, 1)];
            }
        }
        if (!mesh.is_boundary_left) {
            for (int j = 0; j <= ny + 1; ++j) {
                v[mesh.v_idx(0, j)]      = v[mesh.v_idx(nx, j)];
                v[mesh.v_idx(nx + 1, j)] = v[mesh.v_idx(1, j)];
            }
        }
        return;
    }

    // v est défini sur les faces horizontales j de 1 à ny+1 pour l'intérieur
    std::vector<double> send_left(ny + 2), recv_left(ny + 2);
    // Déclaration de variable typée
    std::vector<double> send_right(ny + 2), recv_right(ny + 2);
    // Déclaration de variable typée
    std::vector<double> send_bot(nx), recv_bot(nx);
    // Déclaration de variable typée
    std::vector<double> send_top(nx), recv_top(nx);

    MPI_Request reqs[8];
    int n_reqs = 0;

    // 1. Échange selon Y d'abord (pour remplir j=0 et j=ny+1 sur 1..nx avant l'échange X)
    for (int i = 1; i <= nx; ++i) {
        send_bot[i - 1] = v[mesh.v_idx(i, 1)];
        send_top[i - 1] = v[mesh.v_idx(i, ny)];
    }

    if (mesh.rank_bottom != MPI_PROC_NULL) {
        MPI_Irecv(recv_bot.data(), nx, MPI_DOUBLE, mesh.rank_bottom, 60, mesh.comm, &reqs[n_reqs++]);
        MPI_Isend(send_bot.data(), nx, MPI_DOUBLE, mesh.rank_bottom, 61, mesh.comm, &reqs[n_reqs++]);
    }
    if (mesh.rank_top != MPI_PROC_NULL) {
        MPI_Irecv(recv_top.data(), nx, MPI_DOUBLE, mesh.rank_top, 61, mesh.comm, &reqs[n_reqs++]);
        MPI_Isend(send_top.data(), nx, MPI_DOUBLE, mesh.rank_top, 60, mesh.comm, &reqs[n_reqs++]);
    }

    MPI_Waitall(n_reqs, reqs, MPI_STATUSES_IGNORE);
    n_reqs = 0;

    if (mesh.rank_bottom != MPI_PROC_NULL) {
        for (int i = 1; i <= nx; ++i) v[mesh.v_idx(i, 0)] = recv_bot[i - 1];
    }
    if (mesh.rank_top != MPI_PROC_NULL) {
        for (int i = 1; i <= nx; ++i) v[mesh.v_idx(i, ny + 1)] = recv_top[i - 1];
    }

    // 2. Échange selon X ensuite (sur j = 0 .. ny + 1, propageant aussi les coins Nord/Sud)
    for (int j = 0; j <= ny + 1; ++j) {
        send_left[j]  = v[mesh.v_idx(1, j)];
        send_right[j] = v[mesh.v_idx(nx, j)];
    }

    if (mesh.rank_left != MPI_PROC_NULL) {
        MPI_Irecv(recv_left.data(), ny + 2, MPI_DOUBLE, mesh.rank_left, 50, mesh.comm, &reqs[n_reqs++]);
        MPI_Isend(send_left.data(), ny + 2, MPI_DOUBLE, mesh.rank_left, 51, mesh.comm, &reqs[n_reqs++]);
    }
    if (mesh.rank_right != MPI_PROC_NULL) {
        MPI_Irecv(recv_right.data(), ny + 2, MPI_DOUBLE, mesh.rank_right, 51, mesh.comm, &reqs[n_reqs++]);
        MPI_Isend(send_right.data(), ny + 2, MPI_DOUBLE, mesh.rank_right, 50, mesh.comm, &reqs[n_reqs++]);
    }

    MPI_Waitall(n_reqs, reqs, MPI_STATUSES_IGNORE);

    if (mesh.rank_left != MPI_PROC_NULL) {
        for (int j = 0; j <= ny + 1; ++j) v[mesh.v_idx(0, j)] = recv_left[j];
    }
    if (mesh.rank_right != MPI_PROC_NULL) {
        for (int j = 0; j <= ny + 1; ++j) v[mesh.v_idx(nx + 1, j)] = recv_right[j];
    }
}

void MpiComm::apply_boundary_conditions(const Mesh2D& mesh, const DomainBC& bc, FlowFields& f, bool homogeneous) {
    // Déclaration de variable typée
    int nx = mesh.nx_local;
    // Déclaration de variable typée
    int ny = mesh.ny_local;

    // Déclaration de variable typée
    double u_left_val   = homogeneous ? 0.0 : bc.left.u_val;
    // Déclaration de variable typée
    double v_left_val   = homogeneous ? 0.0 : bc.left.v_val;
    // Déclaration de variable typée
    double u_right_val  = homogeneous ? 0.0 : bc.right.u_val;
    // Déclaration de variable typée
    double v_right_val  = homogeneous ? 0.0 : bc.right.v_val;
    // Déclaration de variable typée
    double u_bottom_val = homogeneous ? 0.0 : bc.bottom.u_val;
    // Déclaration de variable typée
    double v_bottom_val = homogeneous ? 0.0 : bc.bottom.v_val;
    // Déclaration de variable typée
    double u_top_val    = homogeneous ? 0.0 : bc.top.u_val;
    // Déclaration de variable typée
    double v_top_val    = homogeneous ? 0.0 : bc.top.v_val;

    // 0. Traitement de la périodicité si non gérée par MPI (ex: 1 seul processeur dans la direction)
    if (bc.left.type == BCType::PERIODIC && mesh.dims[0] == 1) {
        // Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
        for (int j = 1; j <= ny; ++j) {
            // Calcul de la résolution géométrique de cellule
            f.u[mesh.u_idx(0, j)]      = f.u[mesh.u_idx(nx, j)];
            // Calcul de la résolution géométrique de cellule
            f.u[mesh.u_idx(nx + 1, j)] = f.u[mesh.u_idx(1, j)];
            // Calcul de la résolution géométrique de cellule
            f.v[mesh.v_idx(0, j)]      = f.v[mesh.v_idx(nx, j)];
            // Calcul de la résolution géométrique de cellule
            f.v[mesh.v_idx(nx + 1, j)] = f.v[mesh.v_idx(1, j)];
            // Calcul de la résolution géométrique de cellule
            f.p[mesh.cell_idx(0, j)]      = f.p[mesh.cell_idx(nx, j)];
            // Calcul de la résolution géométrique de cellule
            f.p[mesh.cell_idx(nx + 1, j)] = f.p[mesh.cell_idx(1, j)];
            // Calcul de la résolution géométrique de cellule
            f.C[mesh.cell_idx(0, j)]      = f.C[mesh.cell_idx(nx, j)];
            // Calcul de la résolution géométrique de cellule
            f.C[mesh.cell_idx(nx + 1, j)] = f.C[mesh.cell_idx(1, j)];
        }
    }

    // Évaluation de la condition de contrôle
    if (bc.bottom.type == BCType::PERIODIC && mesh.dims[1] == 1) {
        // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
        for (int i = 1; i <= nx; ++i) {
            // Calcul de la résolution géométrique de cellule
            f.v[mesh.v_idx(i, 0)]      = f.v[mesh.v_idx(i, ny)];
            // Calcul de la résolution géométrique de cellule
            f.v[mesh.v_idx(i, ny + 1)] = f.v[mesh.v_idx(i, 1)];
            // Calcul de la résolution géométrique de cellule
            f.u[mesh.u_idx(i, 0)]      = f.u[mesh.u_idx(i, ny)];
            // Calcul de la résolution géométrique de cellule
            f.u[mesh.u_idx(i, ny + 1)] = f.u[mesh.u_idx(i, 1)];
            // Calcul de la résolution géométrique de cellule
            f.p[mesh.cell_idx(i, 0)]      = f.p[mesh.cell_idx(i, ny)];
            // Calcul de la résolution géométrique de cellule
            f.p[mesh.cell_idx(i, ny + 1)] = f.p[mesh.cell_idx(i, 1)];
            // Calcul de la résolution géométrique de cellule
            f.C[mesh.cell_idx(i, 0)]      = f.C[mesh.cell_idx(i, ny)];
            // Calcul de la résolution géométrique de cellule
            f.C[mesh.cell_idx(i, ny + 1)] = f.C[mesh.cell_idx(i, 1)];
        }
    }

    // 1. Bord gauche physique (x = 0)
    if (mesh.is_boundary_left) {
        const int j_lo = !mesh.is_boundary_bottom ? 0 : 1;
        const int j_hi = !mesh.is_boundary_top ? (ny + 1) : ny;
        for (int j = j_lo; j <= j_hi; ++j) {
            const bool in_interior_j = (j >= 1 && j <= ny);
            if (bc.left.type == BCType::DIRICHLET) {
                double u_inlet = u_left_val;
                if (!homogeneous && in_interior_j) {
                    if (bc.left.profile == "POISEUILLE_STEP") {
                        double y = mesh.yc(j);
                        if (y < bc.left.y_step) {
                            u_inlet = 0.0;
                        } else {
                            double h = mesh.ly - bc.left.y_step;
                            u_inlet = 6.0 * bc.left.u_mean * (y - bc.left.y_step) * (mesh.ly - y) / (h * h);
                        }
                    } else if (bc.left.profile == "PARABOLIC") {
                        double y = mesh.yc(j);
                        double h = mesh.ly;
                        u_inlet = 6.0 * bc.left.u_mean * y * (h - y) / (h * h);
                    } else if (bc.left.profile == "JET_INLET") {
                        double yc_j = (bc.left.jet_center > 0.0) ? bc.left.jet_center : 0.5 * mesh.ly;
                        double half_w = (bc.left.jet_width > 0.0) ? 0.5 * bc.left.jet_width : 0.04;
                        u_inlet = (std::abs(mesh.yc(j) - yc_j) <= half_w) ? u_left_val : 0.0;
                    }
                    f.u[mesh.u_idx(1, j)] = u_inlet;
                } else if (!homogeneous) {
                    u_inlet = f.u[mesh.u_idx(1, j)];
                }
                f.u[mesh.u_idx(0, j)] = u_inlet;
                f.v[mesh.v_idx(0, j)] = 2.0 * v_left_val - f.v[mesh.v_idx(1, j)];
            } else if (bc.left.type == BCType::FREE_SLIP) {
                if (!homogeneous && in_interior_j) f.u[mesh.u_idx(1, j)] = 0.0;
                f.u[mesh.u_idx(0, j)] = 0.0;
                f.v[mesh.v_idx(0, j)] = f.v[mesh.v_idx(1, j)];
            } else if (bc.left.type == BCType::NEUMANN) {
                f.u[mesh.u_idx(0, j)] = f.u[mesh.u_idx(1, j)];
                f.v[mesh.v_idx(0, j)] = f.v[mesh.v_idx(1, j)];
            }
            f.p[mesh.cell_idx(0, j)] = f.p[mesh.cell_idx(1, j)];
            if (bc.left.water_height >= 0.0) {
                double y0 = mesh.yv(j);
                double frac = std::clamp((bc.left.water_height - y0) / mesh.dy, 0.0, 1.0);
                f.C[mesh.cell_idx(0, j)] = frac;
            } else {
                f.C[mesh.cell_idx(0, j)] = f.C[mesh.cell_idx(1, j)];
            }
        }
    }

    // 2. Bord droit physique (x = Lx)
    if (mesh.is_boundary_right) {
        const int j_lo = !mesh.is_boundary_bottom ? 0 : 1;
        const int j_hi = !mesh.is_boundary_top ? (ny + 1) : ny;
        for (int j = j_lo; j <= j_hi; ++j) {
            const bool in_interior_j = (j >= 1 && j <= ny);
            if (bc.right.type == BCType::DIRICHLET) {
                if (!homogeneous && in_interior_j) f.u[mesh.u_idx(nx + 1, j)] = u_right_val;
                f.u[mesh.u_idx(nx + 2, j)] = u_right_val;
                f.v[mesh.v_idx(nx + 1, j)] = 2.0 * v_right_val - f.v[mesh.v_idx(nx, j)];
            } else if (bc.right.type == BCType::FREE_SLIP) {
                if (!homogeneous && in_interior_j) f.u[mesh.u_idx(nx + 1, j)] = 0.0;
                f.u[mesh.u_idx(nx + 2, j)] = 0.0;
                f.v[mesh.v_idx(nx + 1, j)] = f.v[mesh.v_idx(nx, j)];
            } else if (bc.right.type == BCType::NEUMANN) {
                f.u[mesh.u_idx(nx + 2, j)] = f.u[mesh.u_idx(nx + 1, j)];
                f.v[mesh.v_idx(nx + 1, j)] = f.v[mesh.v_idx(nx, j)];
            }
            f.p[mesh.cell_idx(nx + 1, j)] = f.p[mesh.cell_idx(nx, j)];
            f.C[mesh.cell_idx(nx + 1, j)] = f.C[mesh.cell_idx(nx, j)];
        }
    }

    // 3. Bord inférieur physique (y = 0)
    if (mesh.is_boundary_bottom) {
        const int i_lo = !mesh.is_boundary_left ? 0 : 1;
        const int i_hi = !mesh.is_boundary_right ? (nx + 1) : nx;
        for (int i = i_lo; i <= i_hi; ++i) {
            const bool in_interior_i = (i >= 1 && i <= nx);
            if (bc.bottom.type == BCType::DIRICHLET) {
                double v_bot_use = v_bottom_val;
                if (in_interior_i && bc.bottom.profile == "JET_INLET") {
                    double xc_b = (bc.bottom.jet_center > 0.0) ? bc.bottom.jet_center : 0.5 * mesh.lx;
                    double hw_b = (bc.bottom.jet_width > 0.0) ? 0.5 * bc.bottom.jet_width : 0.04;
                    v_bot_use = (std::abs(mesh.xc(i) - xc_b) <= hw_b) ? v_bottom_val : 0.0;
                }
                if (!homogeneous && in_interior_i) f.v[mesh.v_idx(i, 1)] = v_bot_use;
                f.v[mesh.v_idx(i, 0)] = v_bot_use;
                if (ny >= 2) {
                    f.u[mesh.u_idx(i, 0)] = (8.0 * u_bottom_val - 6.0 * f.u[mesh.u_idx(i, 1)] + f.u[mesh.u_idx(i, 2)]) / 3.0;
                } else {
                    f.u[mesh.u_idx(i, 0)] = 2.0 * u_bottom_val - f.u[mesh.u_idx(i, 1)];
                }
            } else if (bc.bottom.type == BCType::FREE_SLIP) {
                if (!homogeneous && in_interior_i) f.v[mesh.v_idx(i, 1)] = 0.0;
                f.v[mesh.v_idx(i, 0)] = 0.0;
                f.u[mesh.u_idx(i, 0)] = f.u[mesh.u_idx(i, 1)];
            } else if (bc.bottom.type == BCType::NEUMANN) {
                f.u[mesh.u_idx(i, 0)] = f.u[mesh.u_idx(i, 1)];
                f.v[mesh.v_idx(i, 0)] = f.v[mesh.v_idx(i, 1)];
            }
            f.p[mesh.cell_idx(i, 0)] = f.p[mesh.cell_idx(i, 1)];
            if (in_interior_i && bc.bottom.profile == "JET_INLET") {
                double xc_b = (bc.bottom.jet_center > 0.0) ? bc.bottom.jet_center : 0.5 * mesh.lx;
                double hw_b = (bc.bottom.jet_width > 0.0) ? 0.5 * bc.bottom.jet_width : 0.04;
                f.C[mesh.cell_idx(i, 0)] = (std::abs(mesh.xc(i) - xc_b) <= hw_b) ? 1.0 : f.C[mesh.cell_idx(i, 1)];
            } else {
                f.C[mesh.cell_idx(i, 0)] = f.C[mesh.cell_idx(i, 1)];
            }
        }
    }

    // 4. Bord supérieur physique (y = Ly)
    if (mesh.is_boundary_top) {
        const int i_lo = !mesh.is_boundary_left ? 0 : 1;
        const int i_hi = !mesh.is_boundary_right ? (nx + 1) : nx;
        for (int i = i_lo; i <= i_hi; ++i) {
            const bool in_interior_i = (i >= 1 && i <= nx);
            double x_c = mesh.xc(i);
            if (bc.top.profile == "JET_INLET") {
                double xc = (bc.top.jet_center > 0.0) ? bc.top.jet_center : 0.5 * mesh.lx;
                double half_w = (bc.top.jet_width > 0.0) ? 0.5 * bc.top.jet_width : 0.04;
                double d_disc = 0.0;
                for (int ig = 1; ig <= mesh.nx_global; ++ig) {
                    double xg = (ig - 0.5) * mesh.dx;
                    if (std::abs(xg - xc) <= half_w) d_disc += mesh.dx;
                }
                if (d_disc < 1.0e-12) d_disc = 2.0 * half_w;
                double v_in_eff = v_top_val * (2.0 * half_w) / d_disc;
                if (std::abs(x_c - xc) <= half_w) {
                    if (!homogeneous && in_interior_i) f.v[mesh.v_idx(i, ny + 1)] = v_in_eff;
                    f.v[mesh.v_idx(i, ny + 2)] = homogeneous ? 0.0 : v_in_eff;
                    f.C[mesh.cell_idx(i, ny + 1)] = 0.0;
                } else {
                    double v_out = -v_top_val * (2.0 * half_w) / (mesh.lx - d_disc);
                    if (!homogeneous && in_interior_i) f.v[mesh.v_idx(i, ny + 1)] = v_out;
                    f.v[mesh.v_idx(i, ny + 2)] = homogeneous ? 0.0 : v_out;
                    f.C[mesh.cell_idx(i, ny + 1)] = f.C[mesh.cell_idx(i, ny)];
                }
                f.u[mesh.u_idx(i, ny + 1)] = (std::abs(mesh.xu(i) - xc) <= half_w) ? 0.0 : f.u[mesh.u_idx(i, ny)];
                if (i == nx && mesh.is_boundary_right) f.u[mesh.u_idx(nx + 1, ny + 1)] = f.u[mesh.u_idx(nx + 1, ny)];
            } else if (bc.top.type == BCType::DIRICHLET) {
                if (!homogeneous && in_interior_i) f.v[mesh.v_idx(i, ny + 1)] = v_top_val;
                f.v[mesh.v_idx(i, ny + 2)] = v_top_val;
                if (ny >= 2) {
                    f.u[mesh.u_idx(i, ny + 1)] = (8.0 * u_top_val - 6.0 * f.u[mesh.u_idx(i, ny)] + f.u[mesh.u_idx(i, ny - 1)]) / 3.0;
                } else {
                    f.u[mesh.u_idx(i, ny + 1)] = 2.0 * u_top_val - f.u[mesh.u_idx(i, ny)];
                }
                f.C[mesh.cell_idx(i, ny + 1)] = f.C[mesh.cell_idx(i, ny)];
            } else if (bc.top.type == BCType::FREE_SLIP) {
                if (!homogeneous && in_interior_i) f.v[mesh.v_idx(i, ny + 1)] = 0.0;
                f.v[mesh.v_idx(i, ny + 2)] = 0.0;
                f.u[mesh.u_idx(i, ny + 1)] = f.u[mesh.u_idx(i, ny)];
                f.C[mesh.cell_idx(i, ny + 1)] = f.C[mesh.cell_idx(i, ny)];
            } else if (bc.top.type == BCType::NEUMANN) {
                f.u[mesh.u_idx(i, ny + 1)] = f.u[mesh.u_idx(i, ny)];
                f.v[mesh.v_idx(i, ny + 2)] = f.v[mesh.v_idx(i, ny + 1)];
                f.C[mesh.cell_idx(i, ny + 1)] = f.C[mesh.cell_idx(i, ny)];
            }
            f.p[mesh.cell_idx(i, ny + 1)] = f.p[mesh.cell_idx(i, ny)];
        }
    }

    // Raccordement des vitesses fantômes aux coins physiques pour l'interpolation CVI
    if (!homogeneous) {
        if (mesh.is_boundary_right && mesh.is_boundary_bottom) {
            f.u[mesh.u_idx(nx + 1, 0)] = f.u[mesh.u_idx(nx + 1, 1)];
            f.v[mesh.v_idx(nx + 1, 0)] = f.v[mesh.v_idx(nx, 0)];
        }
        if (mesh.is_boundary_right && mesh.is_boundary_top) {
            f.u[mesh.u_idx(nx + 1, ny + 1)] = f.u[mesh.u_idx(nx + 1, ny)];
            f.v[mesh.v_idx(nx + 1, ny + 1)] = f.v[mesh.v_idx(nx, ny + 1)];
        }
        if (mesh.is_boundary_left && mesh.is_boundary_top) {
            f.v[mesh.v_idx(0, ny + 1)] = f.v[mesh.v_idx(1, ny + 1)];
        }
    }
}

void MpiComm::apply_thermal_boundary_conditions(const Mesh2D& mesh, const DomainBC& bc, FlowFields& f) {
    // Déclaration de variable typée
    int nx = mesh.nx_local;
    // Déclaration de variable typée
    int ny = mesh.ny_local;

    // Périodicité si 1 seul processeur dans la direction
    if (bc.left.T_type == BCType::PERIODIC && mesh.dims[0] == 1) {
        // Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
        for (int j = 1; j <= ny; ++j) {
            // Calcul de la résolution géométrique de cellule
            f.T[mesh.cell_idx(0, j)]      = f.T[mesh.cell_idx(nx, j)];
            // Calcul de la résolution géométrique de cellule
            f.T[mesh.cell_idx(nx + 1, j)] = f.T[mesh.cell_idx(1, j)];
        }
    }
    // Évaluation de la condition de contrôle
    if (bc.bottom.T_type == BCType::PERIODIC && mesh.dims[1] == 1) {
        // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
        for (int i = 1; i <= nx; ++i) {
            // Calcul de la résolution géométrique de cellule
            f.T[mesh.cell_idx(i, 0)]      = f.T[mesh.cell_idx(i, ny)];
            // Calcul de la résolution géométrique de cellule
            f.T[mesh.cell_idx(i, ny + 1)] = f.T[mesh.cell_idx(i, 1)];
        }
    }

    // Bord gauche physique (x = 0)
    if (mesh.is_boundary_left) {
        // Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
        for (int j = 1; j <= ny; ++j) {
            // Évaluation de la condition de contrôle
            if (bc.left.T_type == BCType::DIRICHLET) {
                // Calcul de la résolution géométrique de cellule
                f.T[mesh.cell_idx(0, j)] = 2.0 * bc.left.T_val - f.T[mesh.cell_idx(1, j)];
            } else { // NEUMANN / Adiabatique
                // Calcul de la résolution géométrique de cellule
                f.T[mesh.cell_idx(0, j)] = f.T[mesh.cell_idx(1, j)];
            }
        }
    }

    // Bord droit physique (x = Lx)
    if (mesh.is_boundary_right) {
        // Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
        for (int j = 1; j <= ny; ++j) {
            // Évaluation de la condition de contrôle
            if (bc.right.T_type == BCType::DIRICHLET) {
                // Calcul de la résolution géométrique de cellule
                f.T[mesh.cell_idx(nx + 1, j)] = 2.0 * bc.right.T_val - f.T[mesh.cell_idx(nx, j)];
            } else { // NEUMANN
                // Calcul de la résolution géométrique de cellule
                f.T[mesh.cell_idx(nx + 1, j)] = f.T[mesh.cell_idx(nx, j)];
            }
        }
    }

    // Bord inférieur physique (y = 0)
    if (mesh.is_boundary_bottom) {
        // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
        for (int i = 1; i <= nx; ++i) {
            // Évaluation de la condition de contrôle
            if (bc.bottom.T_type == BCType::DIRICHLET) {
                // Calcul de la résolution géométrique de cellule
                f.T[mesh.cell_idx(i, 0)] = 2.0 * bc.bottom.T_val - f.T[mesh.cell_idx(i, 1)];
            } else { // NEUMANN / Adiabatique
                // Calcul de la résolution géométrique de cellule
                f.T[mesh.cell_idx(i, 0)] = f.T[mesh.cell_idx(i, 1)];
            }
        }
    }

    // Bord supérieur physique (y = Ly)
    if (mesh.is_boundary_top) {
        // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
        for (int i = 1; i <= nx; ++i) {
            // Évaluation de la condition de contrôle
            if (bc.top.T_type == BCType::DIRICHLET) {
                // Calcul de la résolution géométrique de cellule
                f.T[mesh.cell_idx(i, ny + 1)] = 2.0 * bc.top.T_val - f.T[mesh.cell_idx(i, ny)];
            } else { // NEUMANN / Adiabatique
                // Calcul de la résolution géométrique de cellule
                f.T[mesh.cell_idx(i, ny + 1)] = f.T[mesh.cell_idx(i, ny)];
            }
        }
    }
}

// Déclaration de variable typée
double MpiComm::global_dot_product(const Mesh2D& mesh, const std::vector<double>& a, const std::vector<double>& b, int size) {
    // Déclaration de variable typée
    double local_sum = 0.0;
    // Boucle spatiale sur les cellules locales selon l'axe horizontal X (abscisses)
    for (int i = 0; i < size; ++i) {
        // Calcul et assignation numérique
        local_sum += a[i] * b[i];
    }
    // Déclaration de variable typée
    double global_sum = 0.0;
    // Appel de communication ou synchronisation parallèle OpenMPI
    MPI_Allreduce(&local_sum, &global_sum, 1, MPI_DOUBLE, MPI_SUM, mesh.comm);
    // Retour de fonction
    return global_sum;
}

// Déclaration de variable typée
double MpiComm::global_norm2(const Mesh2D& mesh, const std::vector<double>& v, int size) {
    // Retour de fonction
    return std::sqrt(global_dot_product(mesh, v, v, size));
}

// Déclaration de variable typée
double MpiComm::global_max(const Mesh2D& mesh, double local_val) {
    // Déclaration de variable typée
    double global_val = 0.0;
    // Appel de communication ou synchronisation parallèle OpenMPI
    MPI_Allreduce(&local_val, &global_val, 1, MPI_DOUBLE, MPI_MAX, mesh.comm);
    // Retour de fonction
    return global_val;
}

// Déclaration de variable typée
double MpiComm::global_sum(const Mesh2D& mesh, double local_val) {
    // Déclaration de variable typée
    double global_val = 0.0;
    // Appel de communication ou synchronisation parallèle OpenMPI
    MPI_Allreduce(&local_val, &global_val, 1, MPI_DOUBLE, MPI_SUM, mesh.comm);
    // Retour de fonction
    return global_val;
}

bool MpiComm::global_all_bool(const Mesh2D& mesh, bool local_val) {
    if (mesh.num_procs <= 1) return local_val;
    int loc_i = local_val ? 1 : 0;
    int glob_i = 0;
    MPI_Allreduce(&loc_i, &glob_i, 1, MPI_INT, MPI_LAND, mesh.comm);
    return (glob_i != 0);
}

} // namespace covof
