# Rapport de Régression COVOF-2D (`mode=quick`)

- **Date (UTC)** : 2026-12-29T22:31:27Z
- **Moteurs** : `cpp, fortran`
- **Durée totale** : **308.0 s (5.13 min)** / plafond 30.00 min

| ID | Groupe | Statut | Durée (s) | Détails C++ / Math | Détails Fortran | Parité / Baseline |
| :--- | :--- | :---: | :---: | :--- | :--- | :--- |
| `R00_cvi_math_solenoidality` | `G0_CVI_Math` | **PASS** | 0.16 | max|div(CVI)|=3.20e-11, max|div(Q1)|=8.37e+01 | - | OK |
| `R01a_laplacian_dirichlet_cg` | `G1_Mono_NS` | **PASS** | 0.45 | L2=2.483e-05 | L2=2.483e-05 | Parité err_l2: diff=1.00e-11 |
| `R02_laplacian_neumann` | `G1_Mono_NS` | **PASS** | 0.37 | L2=6.087e-14 | L2=1.119e-13 | Parité err_l2: diff=5.11e-14 |
| `R03_poiseuille_steady_mono_al_direct` | `G1_Mono_NS` | **PASS** | 1.28 | mono:L2=0.00e+00 ; al:L2=0.00e+00 ; direct:L2=1.28e-18 | mono:L2=0.00e+00 ; al:L2=0.00e+00 ; direct:L2=1.06e-18 | OK |
| `R08_cylinder_wake_brinkman` | `G1_Mono_NS` | **PASS** | 9.21 | u_max=0.988, u_cyl=0.00e+00 | u_max=0.988, u_cyl=0.00e+00 | Parité u_max: diff=3.44e-10 |
| `R09_thermal_cavity_boussinesq` | `G1_Mono_NS` | **PASS** | 27.05 | u_max=27.666, T=[-0.491,0.491] | u_max=27.666, T=[-0.491,0.491] | Parité u_max: diff=1.10e-09 |
| `R11b_young_laplace_cvi_markers_svof` | `G2_VOF_CVI` | **PASS** | 2.80 | dP=4.066, kap=4.062, u_sp=3.59e-05 | dP=4.066, kap=4.062, u_sp=3.59e-05 | Parité dp: diff=7.30e-11 |
| `R12b_vortex_cvi_markers_mpi_ablation` | `G2_VOF_CVI` | **PASS** | 14.47 | cvi_seq:E1=0.0067 ; cvi_mpi4:E1=0.0067 ; bil_seq:E1=0.0067 ; MPI_diff=2.4e-11 | cvi_seq:E1=0.0067 ; cvi_mpi4:E1=0.0067 ; bil_seq:E1=0.0067 ; MPI_diff=1.0e-12 | OK |
| `R13_vsm_scalar_rotation_ablation_mpi` | `G3_VSM_Sediment_LES` | **PASS** | 14.80 | L2_CVI=1.48e-03<TVD=3.33e-02 | L2_CVI=1.48e-03<TVD=3.33e-02 | OK |
| `R14_fluvial_pollutant_vof_brinkman_jet` | `G3_VSM_Sediment_LES` | **PASS** | 81.65 | weir_vsm_mpi4:M=0.0312,leak=0 ; jet_vsm:M=0.0139,leak=0 | weir_vsm_mpi4:M=0.0312,leak=0 ; jet_vsm:M=0.0139,leak=0 | OK |
| `R15_sediment_rouse_krone_partheniades` | `G3_VSM_Sediment_LES` | **PASS** | 12.08 | rouse_vsm:drift=0.0e+00 ; rouse_tvd:drift=0.0e+00 ; rouse_comb:drift=1.3e-08 ; drop_rz:drift=0.0e+00 ; erosion_kp:drift=1.3e-01 | rouse_vsm:drift=0.0e+00 ; rouse_tvd:drift=0.0e+00 ; rouse_comb:drift=1.3e-08 ; drop_rz:drift=0.0e+00 ; erosion_kp:drift=1.3e-01 | OK |
| `R18_turbulence_les_models_and_river` | `G3_VSM_Sediment_LES` | **PASS** | 29.91 | pois_wale:mut_max=1.69e-37 ; pois_smag_vd:mut_max=1.07e-06 ; pois_smag_none:mut_max=3.28e-04 ; pois_vreman:mut_max=6.69e-16 ; river_wale_mpi4:mut_max=7.83e-01 | pois_wale:mut_max=1.69e-37 ; pois_smag_vd:mut_max=1.07e-06 ; pois_smag_none:mut_max=3.28e-04 ; pois_vreman:mut_max=6.69e-16 ; river_wale_mpi4:mut_max=7.83e-01 | OK |
| `R20_rough_bed_sinus_pebbles_mpi` | `G3_VSM_Sediment_LES` | **PASS** | 1.74 | sinus:u_sol=0.0e+00 ; pebbles:masked=82 | sinus:u_sol=0.0e+00 ; pebbles:masked=82 | Parité pebbles_masked_cells: diff=0.00e+00 |
| `R21_nikuradse_log_law_sediment` | `G3_VSM_Sediment_LES` | **PASS** | 15.88 | ks_rough02_mpi4:errTau=7.45e-08,u1=0.2334 ; ks_smooth0005:errTau=2.40e-08,u1=0.6225 | ks_rough02_mpi4:errTau=7.23e-08,u1=0.2334 ; ks_smooth0005:errTau=2.55e-08,u1=0.6225 | Parité ks_rough02_mpi4_u1: diff=2.64e-10 |
| `R22_biofilm_dbs_kozeny_carman` | `G3_VSM_Sediment_LES` | **PASS** | 10.39 | pdb:L2=3.26e-03 ; vof_bio:phi=0.999 | pdb:L2=3.26e-03 ; vof_bio:phi=0.999 | Parité pdb_kc_u_mean: diff=5.33e-11 |
| `R23_biofilm_monod_thiele_growth` | `G3_VSM_Sediment_LES` | **PASS** | 2.11 | thiele:L2=3.71e-04 ; bump:x1.28,Bmax=1.000000,Smax=8.00e-03 | thiele:L2=3.71e-04 ; bump:x1.28,Bmax=1.000000,Smax=8.00e-03 | Parité bump_biovolume: diff=0.00e+00 |
| `R24_rheology_hb_von_mises_sloughing` | `G3_VSM_Sediment_LES` | **PASS** | 13.56 | hb:L2=3.44e-03 ; slough:vm=2.65,Smax=7.97e-01 | hb:L2=3.44e-03 ; slough:vm=2.65,Smax=7.97e-01 | Parité slough_biovolume: diff=0.00e+00 |
| `R25_biofilm_full_river_coupling` | `G3_VSM_Sediment_LES` | **PASS** | 2.77 | river:biovol=0.0710,Ms=5.73e-03,ReK=81990.72 | river:biovol=0.0710,Ms=5.75e-03,ReK=81990.73 | Parité full_river_biovolume: diff=6.59e-07 |
| `R19_compressible_allmach_piston_bubble` | `G4_AllMach_Compressible` | **PASS** | 62.33 | piston_mono_lin:errP=0.26% ; piston_caal_lin:errP=0.26% ; piston_mono_nasg:errP=0.26% ; bubble_mono_cvi:errP=0.01% | piston_mono_lin:errP=0.26% ; piston_caal_lin:errP=0.26% ; piston_mono_nasg:errP=0.26% ; bubble_mono_cvi:errP=0.01% | OK |
| `R26_elouafa_incomp_bt_pcd_2d` | `G5_Conformite_3D_2D` | **PASS** | 1.15 | div=1.27e-12, mpi_diff=2.22e-16 | div=1.27e-12, mpi_diff=0.00e+00 | Parité cav_pcd_gmg_seq_u_max: diff=3.05e-10 |
| `R27_elouafa_comp_sod_2d` | `G5_Conformite_3D_2D` | **PASS** | 0.46 | u_max=0.969, p=[0.100,1.000], T_min=0.662 | u_max=0.969, p=[0.100,1.000], T_min=0.662 | Parité u_max: diff=4.44e-10 |
| `R28_vincent_tensorial_svp_2d` | `G5_Conformite_3D_2D` | **PASS** | 1.89 | equiv=2.2e-16, D_sol/D_flu=1.46%, om_z=-0.453 | equiv=0.0e+00, D_sol/D_flu=1.46%, om_z=-0.453 | Parité couette_omega_z: diff=4.59e-09 |
| `R29_vincent_aal_3al_2d` | `G5_Conformite_3D_2D` | **PASS** | 1.52 | aal_phys:div=5.95e-08 ; 3al_proj:div=3.79e-10 | aal_phys:div=3.35e-08 ; 3al_proj:div=3.79e-10 | Parité 3al_proj_u_max: diff=3.69e-11 |
