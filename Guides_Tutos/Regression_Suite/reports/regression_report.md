# Rapport de Régression COVOF-2D (`mode=full`)

- **Date (UTC)** : 2026-12-26T15:33:15Z
- **Moteurs** : `cpp, fortran`
- **Durée totale** : **512.4 s (8.54 min)** / plafond 30.00 min

| ID | Groupe | Statut | Durée (s) | Détails C++ / Math | Détails Fortran | Parité / Baseline |
| :--- | :--- | :---: | :---: | :--- | :--- | :--- |
| `R00_cvi_math_solenoidality` | `G0_CVI_Math` | **PASS** | 0.18 | max|div(CVI)|=2.84e-11, max|div(Q1)|=8.00e+01 | - | OK |
| `R01a_laplacian_dirichlet_cg` | `G1_Mono_NS` | **PASS** | 0.36 | L2=2.483e-05 | L2=2.483e-05 | Parité err_l2: diff=1.00e-11 |
| `R01b_laplacian_dirichlet_bicg_direct` | `G1_Mono_NS` | **PASS** | 0.68 | bicg:L2=2.48e-05 ; direct:L2=2.48e-05 | bicg:L2=2.48e-05 ; direct:L2=2.48e-05 | OK |
| `R02_laplacian_neumann` | `G1_Mono_NS` | **PASS** | 0.35 | L2=6.087e-14 | L2=1.119e-13 | Parité err_l2: diff=5.11e-14 |
| `R03_poiseuille_steady_mono_al_direct` | `G1_Mono_NS` | **PASS** | 1.21 | mono:L2=0.00e+00 ; al:L2=0.00e+00 ; direct:L2=1.28e-18 | mono:L2=0.00e+00 ; al:L2=0.00e+00 ; direct:L2=1.06e-18 | OK |
| `R04_poiseuille_unsteady_euler_gear_periodic` | `G1_Mono_NS` | **PASS** | 2.65 | euler:L2=4.79e-06 ; gear:L2=2.74e-06 | euler:L2=4.79e-06 ; gear:L2=2.74e-06 | OK |
| `R05_poiseuille_var_visc_aal_mpi` | `G1_Mono_NS` | **PASS** | 5.89 | u_max=0.3434, div=7.04e-11 | u_max=0.3434, div=4.88e-11 | Parité u_max: diff=2.32e-11 |
| `R06_lid_cavity_ab2_picard_tvd` | `G1_Mono_NS` | **PASS** | 14.61 | ab2:um=0.754 ; tvd:um=0.754 | ab2:um=0.754 ; tvd:um=0.754 | OK |
| `R07_step_solvers_preconds` | `G1_Mono_NS` | **PASS** | 46.80 | gmres_upw:um=1.484 ; ilu0:um=1.505 ; ssor:um=1.505 | gmres_upw:um=1.484 ; ilu0:um=1.505 ; ssor:um=1.505 | OK |
| `R08_cylinder_wake_brinkman` | `G1_Mono_NS` | **PASS** | 8.87 | u_max=0.988, u_cyl=0.00e+00 | u_max=0.988, u_cyl=0.00e+00 | Parité u_max: diff=3.44e-10 |
| `R09_thermal_cavity_boussinesq` | `G1_Mono_NS` | **PASS** | 26.01 | u_max=27.666, T=[-0.491,0.491] | u_max=27.666, T=[-0.491,0.491] | Parité u_max: diff=1.10e-09 |
| `R10_porous_darcy_brinkman_mpi` | `G1_Mono_NS` | **PASS** | 1.39 | u_max=0.000, T=[-0.484,0.484] | u_max=0.000, T=[-0.484,0.484] | Parité T_l2: diff=3.04e-11 |
| `R11a_young_laplace_vof_schemes` | `G2_VOF_CVI` | **PASS** | 4.78 | ciam_plic:dP=4.027 ; tvd_sup:dP=4.027 ; proj_wy:dP=3.926 | ciam_plic:dP=4.027 ; tvd_sup:dP=4.027 ; proj_wy:dP=3.926 | OK |
| `R11b_young_laplace_cvi_markers_svof` | `G2_VOF_CVI` | **PASS** | 3.79 | dP=4.066, kap=4.062, u_sp=3.59e-05 | dP=4.066, kap=4.062, u_sp=3.59e-05 | Parité dp: diff=7.37e-11 |
| `R12a_vortex_reconstructions_limiters` | `G2_VOF_CVI` | **PASS** | 75.00 | wy_slic:E1=0.0103 ; wy_elvira:E1=0.0049 ; ciam_lvira:E1=0.0151 ; tvd_hric:E1=0.0500 ; tvd_muscl:E1=0.0680 ; tvd_vanleer:E1=0.0698 | wy_slic:E1=0.0103 ; wy_elvira:E1=0.0049 ; ciam_lvira:E1=0.0152 ; tvd_hric:E1=0.0500 ; tvd_muscl:E1=0.0680 ; tvd_vanleer:E1=0.0698 | OK |
| `R12b_vortex_cvi_markers_mpi_ablation` | `G2_VOF_CVI` | **PASS** | 14.04 | cvi_seq:E1=0.0067 ; cvi_mpi4:E1=0.0067 ; bil_seq:E1=0.0067 ; MPI_diff=2.4e-11 | cvi_seq:E1=0.0067 ; cvi_mpi4:E1=0.0067 ; bil_seq:E1=0.0067 ; MPI_diff=1.0e-12 | OK |
| `R13_vsm_scalar_rotation_ablation_mpi` | `G3_VSM_Sediment_LES` | **PASS** | 15.68 | L2_CVI=1.48e-03<TVD=3.33e-02 | L2_CVI=1.48e-03<TVD=3.33e-02 | OK |
| `R14_fluvial_pollutant_vof_brinkman_jet` | `G3_VSM_Sediment_LES` | **PASS** | 80.67 | weir_vsm_mpi4:M=0.0312,leak=0 ; jet_vsm:M=0.0138,leak=0 | weir_vsm_mpi4:M=0.0312,leak=0 ; jet_vsm:M=0.0139,leak=0 | OK |
| `R15_sediment_rouse_krone_partheniades` | `G3_VSM_Sediment_LES` | **PASS** | 11.92 | rouse_vsm:drift=0.0e+00 ; rouse_tvd:drift=0.0e+00 ; rouse_comb:drift=1.3e-08 ; drop_rz:drift=0.0e+00 ; erosion_kp:drift=1.3e-01 | rouse_vsm:drift=0.0e+00 ; rouse_tvd:drift=0.0e+00 ; rouse_comb:drift=1.3e-08 ; drop_rz:drift=0.0e+00 ; erosion_kp:drift=1.3e-01 | OK |
| `R16_turbidity_lock_exchange_bouss_full_kd` | `G3_VSM_Sediment_LES` | **PASS** | 90.85 | bouss:dx_front=0.55m ; full_kd:dx_front=1.55m ; ws_settling:dx_front=0.35m ; ws_settling_comb:dx_front=0.35m | bouss:dx_front=0.55m ; full_kd:dx_front=1.55m ; ws_settling:dx_front=0.35m ; ws_settling_comb:dx_front=0.35m | OK |
| `R17_turbidity_weir_vof_mpi` | `G3_VSM_Sediment_LES` | **PASS** | 10.35 | main:drift=2.52e-11,dep=0.0301 ; comb:drift=2.88e-08,dep=0.0301 | main:drift=2.52e-11,dep=0.0301 ; comb:drift=2.89e-08,dep=0.0301 | OK |
| `R18_turbulence_les_models_and_river` | `G3_VSM_Sediment_LES` | **PASS** | 26.34 | pois_wale:mut_max=1.68e-37 ; pois_smag_vd:mut_max=1.07e-06 ; pois_smag_none:mut_max=3.28e-04 ; pois_vreman:mut_max=6.69e-16 ; river_wale_mpi4:mut_max=7.83e-01 | pois_wale:mut_max=1.69e-37 ; pois_smag_vd:mut_max=1.07e-06 ; pois_smag_none:mut_max=3.28e-04 ; pois_vreman:mut_max=6.69e-16 ; river_wale_mpi4:mut_max=7.83e-01 | OK |
| `R20_rough_bed_sinus_pebbles_mpi` | `G3_VSM_Sediment_LES` | **PASS** | 1.47 | sinus:u_sol=0.0e+00 ; pebbles:masked=82 | sinus:u_sol=0.0e+00 ; pebbles:masked=82 | Parité pebbles_masked_cells: diff=0.00e+00 |
| `R21_nikuradse_log_law_sediment` | `G3_VSM_Sediment_LES` | **PASS** | 15.14 | ks_rough02_mpi4:errTau=7.45e-08,u1=0.2334 ; ks_smooth0005:errTau=2.40e-08,u1=0.6225 | ks_rough02_mpi4:errTau=7.23e-08,u1=0.2334 ; ks_smooth0005:errTau=2.55e-08,u1=0.6225 | Parité ks_rough02_mpi4_u1: diff=2.64e-10 |
| `R19_compressible_allmach_piston_bubble` | `G4_AllMach_Compressible` | **PASS** | 53.37 | piston_mono_lin:errP=0.26% ; piston_caal_lin:errP=0.26% ; piston_mono_nasg:errP=0.26% ; bubble_mono_cvi:errP=0.01% | piston_mono_lin:errP=0.26% ; piston_caal_lin:errP=0.26% ; piston_mono_nasg:errP=0.26% ; bubble_mono_cvi:errP=0.01% | OK |
