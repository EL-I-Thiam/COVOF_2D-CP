# Rapport de Régression COVOF-2D (`mode=full`)

- **Date (UTC)** : 2026-12-21T00:30:02Z
- **Moteurs** : `cpp, fortran`
- **Durée totale** : **482.0 s (8.03 min)** / plafond 30.00 min

| ID | Groupe | Statut | Durée (s) | Détails C++ / Math | Détails Fortran | Parité / Baseline |
| :--- | :--- | :---: | :---: | :--- | :--- | :--- |
| `R00_cvi_math_solenoidality` | `G0_CVI_Math` | **PASS** | 0.16 | max|div(CVI)|=3.55e-11, max|div(Q1)|=8.07e+01 | - | OK |
| `R01a_laplacian_dirichlet_cg` | `G1_Mono_NS` | **PASS** | 0.40 | L2=2.483e-05 | L2=2.483e-05 | Parité err_l2: diff=1.00e-11 |
| `R01b_laplacian_dirichlet_bicg_direct` | `G1_Mono_NS` | **PASS** | 0.69 | bicg:L2=2.48e-05 ; direct:L2=2.48e-05 | bicg:L2=2.48e-05 ; direct:L2=2.48e-05 | OK |
| `R02_laplacian_neumann` | `G1_Mono_NS` | **PASS** | 0.36 | L2=6.087e-14 | L2=1.119e-13 | Parité err_l2: diff=5.11e-14 |
| `R03_poiseuille_steady_mono_al_direct` | `G1_Mono_NS` | **PASS** | 1.21 | mono:L2=0.00e+00 ; al:L2=0.00e+00 ; direct:L2=1.28e-18 | mono:L2=0.00e+00 ; al:L2=0.00e+00 ; direct:L2=1.06e-18 | OK |
| `R04_poiseuille_unsteady_euler_gear_periodic` | `G1_Mono_NS` | **PASS** | 2.41 | euler:L2=4.79e-06 ; gear:L2=2.74e-06 | euler:L2=4.79e-06 ; gear:L2=2.74e-06 | OK |
| `R05_poiseuille_var_visc_aal_mpi` | `G1_Mono_NS` | **PASS** | 4.63 | u_max=0.3434, div=7.04e-11 | u_max=0.3434, div=1.12e-10 | Parité u_max: diff=2.32e-11 |
| `R06_lid_cavity_ab2_picard_tvd` | `G1_Mono_NS` | **PASS** | 13.99 | ab2:um=0.754 ; tvd:um=0.754 | ab2:um=0.754 ; tvd:um=0.754 | OK |
| `R07_step_solvers_preconds` | `G1_Mono_NS` | **PASS** | 45.43 | gmres_upw:um=1.484 ; ilu0:um=1.505 ; ssor:um=1.505 | gmres_upw:um=1.484 ; ilu0:um=1.505 ; ssor:um=1.505 | OK |
| `R08_cylinder_wake_brinkman` | `G1_Mono_NS` | **PASS** | 9.02 | u_max=0.988, u_cyl=0.00e+00 | u_max=0.988, u_cyl=0.00e+00 | Parité u_max: diff=3.44e-10 |
| `R09_thermal_cavity_boussinesq` | `G1_Mono_NS` | **PASS** | 25.67 | u_max=27.666, T=[-0.491,0.491] | u_max=27.666, T=[-0.491,0.491] | Parité u_max: diff=1.10e-09 |
| `R10_porous_darcy_brinkman_mpi` | `G1_Mono_NS` | **PASS** | 0.94 | u_max=0.000, T=[-0.484,0.484] | u_max=0.000, T=[-0.484,0.484] | Parité T_l2: diff=3.18e-11 |
| `R11a_young_laplace_vof_schemes` | `G2_VOF_CVI` | **PASS** | 4.12 | ciam_plic:dP=4.027 ; tvd_sup:dP=4.027 ; proj_wy:dP=3.926 | ciam_plic:dP=4.027 ; tvd_sup:dP=4.027 ; proj_wy:dP=3.926 | OK |
| `R11b_young_laplace_cvi_markers_svof` | `G2_VOF_CVI` | **PASS** | 2.76 | dP=4.066, kap=4.062, u_sp=3.59e-05 | dP=4.066, kap=4.062, u_sp=3.59e-05 | Parité dp: diff=7.37e-11 |
| `R12a_vortex_reconstructions_limiters` | `G2_VOF_CVI` | **PASS** | 72.32 | wy_slic:E1=0.0103 ; wy_elvira:E1=0.0049 ; ciam_lvira:E1=0.0151 ; tvd_hric:E1=0.0500 ; tvd_muscl:E1=0.0680 ; tvd_vanleer:E1=0.0698 | wy_slic:E1=0.0103 ; wy_elvira:E1=0.0049 ; ciam_lvira:E1=0.0152 ; tvd_hric:E1=0.0500 ; tvd_muscl:E1=0.0680 ; tvd_vanleer:E1=0.0698 | OK |
| `R12b_vortex_cvi_markers_mpi_ablation` | `G2_VOF_CVI` | **PASS** | 14.20 | cvi_seq:E1=0.0067 ; cvi_mpi4:E1=0.0067 ; bil_seq:E1=0.0067 ; MPI_diff=2.4e-11 | cvi_seq:E1=0.0067 ; cvi_mpi4:E1=0.0067 ; bil_seq:E1=0.0067 ; MPI_diff=1.0e-12 | OK |
| `R13_vsm_scalar_rotation_ablation_mpi` | `G3_VSM_Sediment_LES` | **PASS** | 14.86 | L2_CVI=1.48e-03<TVD=3.33e-02 | L2_CVI=1.48e-03<TVD=3.33e-02 | OK |
| `R14_fluvial_pollutant_vof_brinkman_jet` | `G3_VSM_Sediment_LES` | **PASS** | 77.32 | weir_vsm_mpi4:M=0.0312,leak=0 ; jet_vsm:M=0.0138,leak=0 | weir_vsm_mpi4:M=0.0312,leak=0 ; jet_vsm:M=0.0139,leak=0 | OK |
| `R15_sediment_rouse_krone_partheniades` | `G3_VSM_Sediment_LES` | **PASS** | 11.81 | rouse_vsm:drift=0.0e+00 ; rouse_tvd:drift=0.0e+00 ; rouse_comb:drift=1.3e-08 ; drop_rz:drift=0.0e+00 ; erosion_kp:drift=1.3e-01 | rouse_vsm:drift=0.0e+00 ; rouse_tvd:drift=0.0e+00 ; rouse_comb:drift=1.3e-08 ; drop_rz:drift=0.0e+00 ; erosion_kp:drift=1.3e-01 | OK |
| `R16_turbidity_lock_exchange_bouss_full_kd` | `G3_VSM_Sediment_LES` | **PASS** | 88.89 | bouss:dx_front=0.55m ; full_kd:dx_front=1.55m ; ws_settling:dx_front=0.35m ; ws_settling_comb:dx_front=0.35m | bouss:dx_front=0.55m ; full_kd:dx_front=1.55m ; ws_settling:dx_front=0.35m ; ws_settling_comb:dx_front=0.35m | OK |
| `R17_turbidity_weir_vof_mpi` | `G3_VSM_Sediment_LES` | **PASS** | 11.29 | main:drift=2.52e-11,dep=0.0301 ; comb:drift=2.88e-08,dep=0.0301 | main:drift=2.52e-11,dep=0.0301 ; comb:drift=2.89e-08,dep=0.0301 | OK |
| `R18_turbulence_les_models_and_river` | `G3_VSM_Sediment_LES` | **PASS** | 28.51 | pois_wale:mut_max=1.68e-37 ; pois_smag_vd:mut_max=1.07e-06 ; pois_smag_none:mut_max=3.28e-04 ; pois_vreman:mut_max=6.69e-16 ; river_wale_mpi4:mut_max=7.83e-01 | pois_wale:mut_max=1.69e-37 ; pois_smag_vd:mut_max=1.07e-06 ; pois_smag_none:mut_max=3.28e-04 ; pois_vreman:mut_max=6.69e-16 ; river_wale_mpi4:mut_max=7.83e-01 | OK |
| `R19_compressible_allmach_piston_bubble` | `G4_AllMach_Compressible` | **PASS** | 51.04 | piston_mono_lin:errP=0.26% ; piston_caal_lin:errP=0.26% ; piston_mono_nasg:errP=0.26% ; bubble_mono_cvi:errP=0.01% | piston_mono_lin:errP=0.26% ; piston_caal_lin:errP=0.26% ; piston_mono_nasg:errP=0.26% ; bubble_mono_cvi:errP=0.01% | OK |
