# Suite de Régression COVOF-2D (`< 30 min`)

Cette suite vérifie en moins de 30 minutes la validité de **toutes les méthodes implémentées** dans `COVOF_2D-C++` et `COVOF_2D-FORTRAN` à partir des cas de référence du dossier `Validation_totale` (`Run_Valide-CASES`, `RUN_FC-WY-CVI-Marker`, `RUN_VSM-CVI-Transport-Turbidite` et spécifications compressibles `Run_CASES`).

## Structure
- `regression_cases.py` : catalogue des cas de régression dérivés des cas validés de `Validation_totale`.
- `templates/` : ensemble minimal des JSON de référence embarqués pour rendre la suite autonome dans `Guides_Tutos/Regression_Suite`.
- `run_regression.py` / `run_regression.sh` : exécuteur automatisé dual-code (C++17 + Fortran 2018), séquentiel + MPI (`-np 4`), vérification des critères analytiques/physiques, contrôle de parité et détection de dérive par rapport à `baseline_metrics.json`.
- `baseline_metrics.json` : métriques de référence mesurées sur la version saine.
- `reports/regression_report.md` et `reports/regression_results.json` : bilans générés à chaque exécution.

## Commandes usuelles
```bash
cd Guides_Tutos/Regression_Suite

# Suite complète (< 30 min) sur C++17 et Fortran 2018
./run_regression.sh

# Suite rapide après une modification mineure
./run_regression.sh --quick

# Recompiler C++ et Fortran puis lancer la suite complète
./run_regression.sh --build --mode full

# Tester uniquement un moteur ou un sous-ensemble de cas
./run_regression.sh --engine cpp --cases R00,R13,R14,R18

# Mettre à jour la baseline après une amélioration volontaire validée
./run_regression.sh --mode full --update-baseline
```

## Couverture des méthodes
- **Elliptique & NS monophasique (`G1`)** : `LAPLACIAN` (Dirichlet/Neumann), `CG`, `BICGSTAB2`, `GMRES`, `FGMRES`, `DIRECT`, `JACOBI`, `BLOCK_TRIANGULAR`, `ILU0`, `SSOR`, `MONOLITHIC`, `AL`, `AAL`, `EULER`, `GEAR`, `PERIODIC`, `POISEUILLE_STEP`, `EXPONENTIAL`, Brinkman `BOX`/`CYLINDER`, `enable_energy` Boussinesq, `MPI -np 4`.
- **Diphasique VOF & CVI-Markers (`G0`, `G2`)** : solénoïdalité CVI analytique, `CIAM`, `WEYMOUTH_YUE`, `VOF_TVD` (`SUPERBEE`, `HRIC`, `MUSCL`, `VAN_LEER`), `SLIC`, `PLIC`, `ELVIRA`, `LVIRA`, `STANDARD_PROJECTION`, lissage diffusion & SVOF, `CVI_RK2` vs `BILINEAR_RK2`, `marker_curvature`, `prune_and_reseed`, parité `MPI np=1` vs `np=4`.
- **Transport VSM-CVI, Polluant, Sédiments, Fonds Rugueux & LES (`G3`)** : `SCALAR_ROTATION`, `VSM_CVI`, `VSM_BILINEAR`, `EULERIAN_TVD`, `EULERIAN_UPWIND`, `COMBINED`, `SOS`/`LIE`, `SUBQUADRANT_2X2`, `phase_confined`, `JET_INLET`, `DISK`, `PARABOLIC_ROUSE`, `RICHARDSON_ZAKI`, `KRONE_PARTHENIADES`, `BOUSSINESQ` vs `FULL_DENSITY`, `KRIEGER_DOUGHERTY`, `WALE`, `SMAGORINSKY` (`NONE` / `VAN_DRIEST`), `VREMAN`, `buoyancy_damping`, `QUADRATIC_CD`, `LOG_LAW` + `roughness_ks` (Nikuradse), `ROUGH_BED_SINUS`, `ROUGH_BED_PEBBLES` (Park–Miller), `two_phase_water_only`.
- **Compressible All-Mach (`G4`)** : `ALL_MACH`, `SSP_RK3`, `LINEAR`, `IDEAL_GAS`, `NASG`, `MONOLITHIC`, `C-AAL`, piston et bulle capillaire CVI.
- **Biofilm poreux B0–B4 (`R20`–`R25`)** : fonds rugueux sinusoïdaux/galets, loi de Nikuradse, Darcy-Brinkman-Stokes (Kozeny-Carman), cinétique de Monod/Thiele, rhéologie Herschel-Bulkley / Carreau-Yasuda, détachement von Mises et couplage complet rivière/sédiments.
- **Conformité El Ouafa 2023/2024 & Vincent 2004/2014 (`G5`, `R26`–`R29`)** : `BT_PCD_GMG` / `BT_SBP_GMG` / `RB_SSOR` / `ILU0` réel + Block Gauss-Seidel `apply_Fuv` + Multigrille 2D Red-Black, tube de Sod 2D adimensionnel (plancher EOS `1e-12`), décomposition tensorielle en 4 viscosités (`VISCOUS_TENSORIAL`, `NVL1`–`NVL4`, grille duale $C_\mu$, SVP cylindre en Couette), `AAL` physique localisé & `3AL` algébrique + étape 3 `aal_projection_corrector`.
