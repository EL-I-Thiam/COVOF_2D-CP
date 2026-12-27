# Vérification, Validation (V&V), Parité Dual-Code et Assurance Qualité

Le développement d'un solveur bi-fluide à suivi d'interface (FC-WY-CVI-Marker + VSM-CVI + Sédiments/LES + Biofilm/Fonds rugueux + Pénalisation de Brinkman) exige une discipline de **Vérification et Validation (V&V)** stricte et reproductible. Dans l'architecture **COVOF 2D**, la vérification repose sur trois piliers complémentaires : l'exécution automatisée du protocole à trois paliers `verify_cvi_markers.py` (Noyau mathématique, Physique capillaire/cinématique, Parité MPI), la suite de régression unifiée `< 30 min` **`Guides_Tutos/Regression_Suite/`** (29 cas `R00`–`R25` couvrant toutes les méthodes des deux solveurs, y compris les paliers B0–B4), et les campagnes lourdes orchestrées sous `VALIDATION_TOTALE/`. L'architecture étant strictement **dual-code** (`COVOF_2D-C++` en C++17 et `COVOF_2D-FORTRAN` en Fortran 2018), toute évolution d'algorithme doit préserver la parité numérique entre les deux implémentations.

---

## 6.1 Stratégie V&V en Trois Niveaux

L'architecture de vérification de COVOF 2D sépare la vérification mathématique pure (solveurs elliptiques, divergence discrète des marqueurs) de la validation physique multi-fluides et de la reproductibilité parallèle MPI :

| Niveau | Objet vérifié | Outils & Cibles réelles | Critère de succès |
| :--- | :--- | :--- | :--- |
| **Niveau 1 : Noyaux & Analytique** | Divergence CVI analytique & DF, opérateurs elliptiques, écoulements exacts | `verify_cvi_markers.py` (Palier 1), modes internes `"LAPLACIAN"`, `"CAS_3_7"`, `"CAS_3_8"`, `"VORTEX_ADVECTION"` | $\|\nabla\cdot\mathbf{u}\|_{\text{ana}} < 10^{-13}$, $\|\nabla\cdot\mathbf{u}\|_{\text{DF}} < 10^{-10}$, convergence $L^2 / L^\infty$ d'ordre 2 |
| **Niveau 2 : Régression Unifiée & Parité Dual-Code/MPI** | Parité C++17 / Fortran 2018, MPI `-np 4`, invariance capillaire/VSM/LES/biofilm/compressible | `Guides_Tutos/Regression_Suite/run_regression.sh` (`R00`–`R25`, $< 30\,\text{min}$), `verify_cvi_markers.py` (Paliers 2 & 3) | 29/29 cas **PASS**, dérive nulle vs `baseline_metrics.json`, $\Delta\kappa_{\text{MPI}} < 10^{-5}$ |
| **Niveau 3 : Campagnes V&V** | 12 cas rapides (`Run_Valide-CASES`) + 9 cas avancés (`Run_CASES`) + 8 campagnes CVI-Marqueurs | `VALIDATION_TOTALE/Run_Valide-CASES/run_all_validations.sh`, `Run_CASES/`, `RUN_FC-WY-CVI-Marker/` | Accord avec solutions analytiques / benchmarks (Ghia, Armaly, De Vahl Davis, Faxén, Lamb, Hinze) |

> **Note sur l'infrastructure de test du dépôt :** COVOF 2D n'utilise pas de framework de test externe (ni Catch2, ni GoogleTest, ni pFUnit) et ne dispose pas de pipeline GitHub Actions sur le dépôt. Un binaire utilitaire compilé `COVOF_2D-C++/bin/test_solver` existe en complément, mais l'intégration continue locale repose sur la suite unifiée `Guides_Tutos/Regression_Suite/`, `verify_cvi_markers.py` et les scripts de `VALIDATION_TOTALE/`.

---

## 6.2 Niveau 1 : Vérification Mathématique du Noyau CVI et Modes Analytiques Internes

### 6.2.1 Palier 1 de `verify_cvi_markers.py` : Invariance sans divergence sur boîtes MAC

Le script `Guides_Tutos/Run_FC-WY-CVI-Marker/verify_cvi_markers.py` implémente dans `test_palier_1_cvi_divergence()` une batterie stochastique de **5 000 blocs MAC $3 \times 3$ aléatoires à divergence nulle** (avec $\Delta x = 0{,}03125$ et $\Delta y = 0{,}025$) afin de comparer mathématiquement trois schémas d'interpolation de vitesse aux marqueurs :

1. **Interpolation bilinéaire standard (`BILINEAR`) :** ne satisfait pas $\nabla \cdot \mathbf{u} = 0$ en tout point continu d'une cellule.
2. **Interpolation CVI Variante A :** interpolation quadratique à divergence analytique nulle dans la boîte centrale, mais susceptible de présenter des sauts de composante normale aux bords.
3. **Interpolation CVI Variante B (Wang et al. 2015 / Pusok et al. 2017) :** interpolation utilisée par COVOF 2D (`marker_advection_scheme = "CVI_RK2"`), combinant continuité $C^0$ des composantes normales aux faces et exactitude sans divergence.

Pour chaque tirage aléatoire et chaque coordonnée locale $(\tilde{x}, \tilde{y})$ dans le domaine d'interpolation, le test vérifie simultanément :
$$\left|\frac{\partial u_{\text{CVI}}}{\partial x} + \frac{\partial v_{\text{CVI}}}{\partial y}\right|_{\text{analytique}} < 10^{-13}, \qquad \left|\frac{u_{\text{CVI}}(x+\delta,y)-u_{\text{CVI}}(x-\delta,y)}{2\delta} + \frac{v_{\text{CVI}}(x,y+\delta)-v_{\text{CVI}}(x,y-\delta)}{2\delta}\right| < 10^{-10}$$
où $\delta$ désigne le pas de différenciation centrée utilisé dans `test_palier_1_cvi_divergence()`. L'échec sur un seul des 5 000 blocs interrompt la suite dès le Palier 1.

### 6.2.2 Modes analytiques intégrés à `Simulation` et `module_simulation`

Plusieurs configurations d'étude (`simulation_mode` ou `case_name` dédiés dans le JSON) déclenchent une comparaison directe contre une solution exacte et exportent automatiquement des fichiers CSV métrologiques en fin de calcul :

* **Mode `"LAPLACIAN"` (`CAS_3_1` Dirichlet et `CAS_3_2_NEUMANN` Neumann) :** résout $-\Delta p = f$ sur maillage cartésien avec les solveurs et préconditionneurs du code (`PCG` / `BICGSTAB`, préconditionneurs `DIAG`, `ILU0`, `SSOR`, `AMG`), puis génère :
  * `laplacian_error.csv` : normes d'erreur discrète $L^2$ et $L^\infty$ par rapport à la solution manufacturée.
  * `solver_history.csv` : historique itératif du résidu relatif $\|r_k\|_2 / \|r_0\|_2$ à chaque itération Krylov.
* **Poiseuille stationnaire (`"CAS_3_7"`) et instationnaire (`"CAS_3_8"`) :** compare le profil de vitesse axiale $u(y)$ et le gradient de pression $\partial p / \partial x$ aux solutions analytiques de Poiseuille (régime établi parabolique et développement transitoire par série de Fourier). Exporte :
  * `poiseuille_error.csv` et `poiseuille_unsteady_error.csv` ;
  * `profile_u_y.csv`, `profile_p_x.csv`, `profile_x_mid.csv`, `profile_y_mid.csv` ;
  * `solution_field_2d.csv` et `solution_field.vtk`.
* **Advection tourbillonnaire (`"VORTEX_ADVECTION"`) :** évalue l'erreur géométrique $E_1$ et la conservation de masse $\Delta M / M_0$ de l'interface dans un champ de vitesse cinématique prescrit, en écrivant `vortex_error.csv`.

```bash
# Exécution directe d'un test analytique intégré en C++ et en Fortran
./COVOF_2D-C++/bin/covof2d_cpp VALIDATION_TOTALE/Run_Valide-CASES/validation_cas_1_laplacian/case/cpp/cas_1_g32_bicgstab2.json
./COVOF_2D-FORTRAN/bin/covof2d_fortran VALIDATION_TOTALE/Run_Valide-CASES/validation_cas_1_laplacian/case/fortran/cas_1_g32_bicgstab2.json
```

---

## 6.3 Niveau 2 : Parité Dual-Code et Invariance Parallèle MPI (`verify_cvi_markers.py`)

Les Paliers 2 et 3 de `verify_cvi_markers.py` pilotent simultanément les exécutables `COVOF_2D-FORTRAN/bin/covof2d_fortran` et `COVOF_2D-C++/bin/covof2d_cpp` sur des configurations générées dynamiquement.

### 6.3.1 Palier 2 : Goutte statique de Young-Laplace ($R = 0{,}25$, $\sigma = 1{,}0$)

Sur un domaine unitaire $[0,1]^2$ discrétisé en $32 \times 32$ puis $64 \times 64$, une goutte circulaire de rayon $R = 0{,}25$ (courbure théorique $\kappa_{\text{ex}} = 1/R = 4{,}0$, saut de pression théorique $\Delta P_{\text{ex}} = \sigma \kappa_{\text{ex}} = 4{,}0$) est simulée selon quatre variantes algorithmiques pour les deux langages :

1. **CSF brut** (`vof.use_markers = false`, lissage désactivé) ;
2. **CSF + SVOF** (`enable_svof_smoothing = true`, largeur de filtre $k = 0{,}5$) ;
3. **CVI + Marqueurs** (`vof.use_markers = true`, `marker_advection_scheme = "CVI_RK2"`, `marker_curvature = true`) ;
4. **CVI + Marqueurs + SVOF** (couplage complet).

Le script parse les sorties console et les fichiers `<case_name>_history.csv` (9 colonnes en C++, 11 colonnes en Fortran) pour vérifier quantitativement la réduction de l'erreur de courbure `k_l2_err` et des courants parasites `u_max` par rapport au CSF brut.

### 6.3.2 Palier 3 : Vortex de Rider-Kothe et invariance MPI (`np=1` vs `mpirun -np 4`)

Le Palier 3 teste d'une part l'advection non-linéaire réversible du vortex de cisaillement de Rider-Kothe ($64 \times 64$, $T = 1{,}0\text{ s}$) et d'autre part la cohérence parallèle stricte sur une grille $2 \times 2$ de sous-domaines MPI (`np=1` contre `mpirun -np 4`) sur Young-Laplace $32 \times 32$. Les assertions d'acceptation suivantes sont imposées :

```python
assert abs(yl_np1["k_mean"] - yl_np4["k_mean"]) < 1e-5
assert yl_np1["n_markers"] == yl_np4["n_markers"]
```

Cette double condition garantit que :
1. L'échange des marqueurs fantômes dans la bande $2{,}5 h$ (`exchange_ghost_markers`) produit rigoureusement le même ajustement parabolique local $(\tau, \eta)$ aux frontières entre rangs MPI.
2. Le protocole d'élagage/ré-ensemencement local et la migration MPI en 2 passes (`migrate_markers`) ne perdent ni ne dupliquent aucun marqueur lors des traversées d'interfaces inter-processeurs.

---

## 6.4 Niveau 3 : Campagnes `VALIDATION_TOTALE/`

### 6.4.1 Les 12 cas de validation rapides (`Run_Valide-CASES/run_all_validations.sh`)

Le script `VALIDATION_TOTALE/Run_Valide-CASES/run_all_validations.sh` exécute de façon systématique **12 cas de validation rapides** couvrant les opérateurs elliptiques, écoulements internes/externes, immersion Brinkman, thermique Boussinesq/poreux et suivi d'interface :

| Dossier dans `Run_Valide-CASES/` | Physique / Benchmark vérifié | Grandeurs mesurées |
| :--- | :--- | :--- |
| `validation_cas_1_laplacian` | Poisson avec conditions de Dirichlet (`CAS_1_DIRICHLET`) | Normes $L^1, L^2, L^\infty$ dans `laplacian_error.csv` |
| `validation_cas_2_neumann` | Laplace avec conditions de Neumann (`CAS_3_2_NEUMANN`) | Compatibilité noyau et jauge de pression |
| `validation_cas_3_poiseuille` | Écoulement de Poiseuille établi | Profil $u(y)$ (`profile_u_y.csv`), $\partial p/\partial x$ |
| `validation_cas_4_poiseuille_instat` | Poiseuille transitoire impulsionnel | Convergence vers série temporelle (`poiseuille_unsteady_error.csv`) |
| `validation_cas_5_poiseuille_visc_variable` | Écoulement de Poiseuille stratifié à viscosité variable | Convergence ordre 2 sur $\mu(z)$ |
| `validation_cas_6_laplace_droplet` | Goutte statique de Young-Laplace | Saut $\Delta P = \sigma / R$ et courants parasites $u_{\max}$ |
| `validation_cas_7_vortex_shear` | Vortex de cisaillement réversible (Rider-Kothe) | Conservation de masse et erreur de forme $E_1$ |
| `validation_cas_8_cavite_entrainee` | Cavité carrée entraînée 2D ($Re = 1000$) | Extrema $\psi, \omega_z$ et profils médians (Ghia / Botella-Peyret) |
| `validation_cas_9_marche_descendante` | Marche descendante laminaire ($Re = 100$ à $1000$, Brinkman `BOX`) | Longueurs de recollement $X_r/H, X_s/H, X_{rs}/H$ |
| `validation_cas_10_sillage_cylindre` | Écoulement autour d'un cylindre rigide ($Re = 20$, Brinkman `CYLINDER`) | $C_d$, $|C_l|$, angle $\theta_s$, longueur de recirculation $L_r/D$ |
| `validation_cas_11_cavite_chauffage_differentiel` | Convection naturelle de Boussinesq ($Pr = 0.71, Ra = 10^3\text{--}10^6$) | Nombre de Nusselt moyen $\overline{Nu}$ et centro-symétrie |
| `validation_cas_12_convection_poreux_darcy_brinkman` | Convection naturelle en milieu poreux Darcy-Brinkman ($Ra_f = 10^7, Da = 10^{-6}$) | Convergence ordre 2 sur $\overline{Nu}$ et transition $Da$ |

### 6.4.2 Cas avancés (`Run_CASES/`) et suite dédiée `RUN_FC-WY-CVI-Marker/`

Les cas coûteux en temps de calcul sont regroupés et ordonnés par complexité croissante dans `VALIDATION_TOTALE/Run_CASES/` :
* `validation_cas_1_obstacle_fin` (écoulement laminaire autour d'un obstacle rectangulaire mince en canal, $Re = 82.5$) ;
* `validation_cas_2_cylindre_dense_newton_aal` (campagne dual-code Newton/AB2/Picard, AAL et SVOF sur cylindre dense $50\times 100$) ;
* `validation_cas_3_dense_cylinder` (chute libre galiléenne d'un cylindre dense, $r_\rho \approx 85\,000$, `MONOLITHIC`/`AL`/`AAL`/`SP` sur $100\times 200$ et $200\times 400$) ;
* `validation_cas_4_sedimentation_faxen` (sédimentation confinée & correction de paroi de Faxén) ;
* `validation_cas_5_rupture_barrage` (rupture de barrage diphasique sur fond sec, solution de Saint-Venant / Ritter) ;
* `validation_cas_6_oscillation_bulle_capillaire` (oscillation capillaire amortie d'une bulle elliptique, fréquence de Lamb) ;
* `validation_cas_7_instabilite_interface_gravitaire` (instabilité gravitaire de Rayleigh-Taylor diphasique) ;
* `validation_cas_8_piston_compressible` (piston compressible 1D Bas-Mach `C-AAL`) ;
* `validation_cas_9_compression_bulle` (compression isotrope 2D d'une bulle compressible `C-AAL`).

Les études dédiées aux marqueurs lagrangiens sont centralisées dans `VALIDATION_TOTALE/Run_CASES/RUN_FC-WY-CVI-Marker/` (`01_cas_goutte_statique_young_laplace_cvi_markers.md` à `08_cas_flambement_jet_visqueux_cvi_markers.md`, avec miroir documentaire et script `verify_cvi_markers.py` dans `Guides_Tutos/Run_FC-WY-CVI-Marker/`).

Les campagnes dédiées au **transport scalaire environnemental VSM-CVI, sédiments, courants de turbidité et turbulence LES** sont regroupées dans `VALIDATION_TOTALE/Run_CASES/RUN_VSM-CVI-Transport-Turbidite/` (6 campagnes totalisant **226 simulations** C++17 & Fortran 2018) :
* `01_cas_pic_conique_rotation_solide_vsm_cvi` (62 runs — pic conique analytique Bessel–Struve, $Pe_h \gg 2$, FCT + FLIP) ;
* `02_cas_polluant_fluvial_vof_brinkman_jet` (24 runs — buse `JET_INLET` & seuil Brinkman sous VOF-CVI, `air_leak == 0`, `sol_leak == 0`) ;
* `03_cas_sedimentation_rouse_1d_krone_partheniades` (38 runs — chute $w_s$, Richardson–Zaki, Rouse 1D, Krone/Parthéniades) ;
* `04_cas_courant_turbidite_lock_exchange` (36 runs — `BOUSSINESQ` vs `FULL_DENSITY`, `KRIEGER_DOUGHERTY`, dépôt au lit) ;
* `05_cas_courant_turbidite_seuil_vof_mpi` (32 runs — couplage complet VOF-CVI + seuil Brinkman + sédiments en MPI `np=4`) ;
* `06_cas_turbulence_les_wale_seuil_vof_transport` (34 runs — invariants `WALE`/`VREMAN`/`VAN_DRIEST`, Rouse turbulent, cylindre $Re=2000$ et seuil $Re=3.25\times 10^5$).

### 6.4.3 Suite de Régression Unifiée `< 30 min` (`Guides_Tutos/Regression_Suite/`)

Pour éviter de relancer les campagnes complètes multi-heures à chaque commit tout en couvrant **100 % des briques numériques implémentées**, `Guides_Tutos/Regression_Suite/` fournit une suite autonome, rapide et dual-code (`covof2d_cpp` + `covof2d_fortran`) contrôlant automatiquement la précision physique, la parité inter-langages, l'invariance MPI (`-np 4`) et la non-dérive par rapport à une référence enregistrée :

* **Organisation des fichiers :**
  * `run_regression.sh` / `run_regression.py` : orchestrateur principal générant les JSON isolés dans `cases/`, exécutant les solveurs dans `output/`, validant les assertions et produisant `reports/regression_report.md` et `reports/regression_results.json`.
  * `regression_cases.py` et `templates/` : catalogue des **29 cas de test (`R00` à `R25`)** dérivés de `VALIDATION_TOTALE/` et autonomes grâce aux modèles JSON embarqués dans `templates/`.
  * `baseline_metrics.json` : empreinte de référence des métriques saines pour détection automatique des dérives.

* **Couverture fonctionnelle des 29 cas (`R00`–`R25`) :**

| Groupe | Cas inclus | Profils | Méthodes & Modules Vérifiés |
| :--- | :--- | :--- | :--- |
| **`G0_CVI_Math`** | `R00_cvi_math_solenoidality` | `quick` | Solénoïdalité analytique et DF de `CVI_RK2` vs `BILINEAR_Q1` |
| **`G1_Mono_NS`** | `R01a`, `R01b`, `R02`, `R03`, `R04`, `R05`, `R06`, `R07`, `R08`, `R09`, `R10` | `quick` / `full` | Laplacien (`CG`, `BICGSTAB2`, `DIRECT`), Poiseuille (`MONOLITHIC`, `AL`, `AAL`, `PERIODIC`, `EULER`, `GEAR`, `EXPONENTIAL`), `GMRES`/`ILU0`/`SSOR`, Brinkman `BOX`/`CYLINDER`, thermique Boussinesq (`fix_thermal_boussinesq_sign`), MPI `-np 4` |
| **`G2_VOF_CVI`** | `R11a`, `R11b`, `R12a`, `R12b` | `quick` / `full` | `CIAM`, `WEYMOUTH_YUE`, `VOF_TVD` (`SUPERBEE`, `HRIC`, `MUSCL`, `VAN_LEER`), `SLIC`/`PLIC`/`ELVIRA`/`LVIRA`, `STANDARD_PROJECTION`, SVOF, `CVI_RK2`, `marker_curvature`, `prune_and_reseed`, MPI `-np 4` |
| **`G3_VSM_Sediment_LES`** | `R13`, `R14`, `R15`, `R16`, `R17`, `R18` | `quick` / `full` | `SCALAR_ROTATION`, `VSM_CVI`/`BILINEAR`, `EULERIAN_TVD`/`UPWIND`, `SOS`/`LIE`, `SUBQUADRANT_2X2`, confinement VOF/`JET_INLET`/`DISK`, `PARABOLIC_ROUSE`, `RICHARDSON_ZAKI`, `KRONE_PARTHENIADES`, `STRANG_VERTICAL`/`COMBINED_CVI`, `BOUSSINESQ`/`FULL_DENSITY`/`KRIEGER_DOUGHERTY`, `WALE`/`VREMAN`/`SMAGORINSKY` (`VAN_DRIEST`), `buoyancy_damping`, `QUADRATIC_CD`, MPI `-np 4` |
| **`G4_AllMach_Compressible`** | `R19_compressible_allmach_piston_bubble` | `quick` | `ALL_MACH`, `SSP_RK3_MOMENTUM`, `LINEAR`/`IDEAL_GAS`/`NASG`, `C-AAL`, `MONOLITHIC`, bulle CVI |
| **`G5_Biofilm_RoughBed`** | `R20_rough_bed_sinus_pebbles_mpi`, `R21_nikuradse_log_law_sediment`, `R22_biofilm_dbs_kozeny_carman`, `R23_biofilm_monod_thiele_growth`, `R24_rheology_hb_von_mises_sloughing`, `R25_biofilm_full_river_coupling` | `quick` / `full` | `ROUGH_BED_SINUS`/`PEBBLES`, loi log de Nikuradse $k_s$, biofilm DBS (`KOZENY_CARMAN`, `MILLINGTON_QUIRK`), Monod + FCT $1/8$, `HERSCHEL_BULKLEY` + von Mises *sloughing*, couplage fluvial bidirectionnel complet `VSM_CVI` + $Re_K / C_f / n_{\text{eff}}$, MPI `-np 4` |

* **Commandes d'utilisation usuelles :**

```bash
cd Guides_Tutos/Regression_Suite

# Suite complète (< 30 min) sur C++17 et Fortran 2018
./run_regression.sh

# Suite rapide (cas marqués "quick", idéale après édition mineure)
./run_regression.sh --quick

# Recompiler C++17 et Fortran 2018 puis exécuter la suite complète
./run_regression.sh --build --mode full

# Filtrer par moteur, cas, timeout ou budget temps ; afficher le catalogue
./run_regression.sh --engine cpp --cases R00,R13,R14,R18 --timeout 240 --max-minutes 30
./run_regression.sh --list

# Mettre à jour baseline_metrics.json après amélioration volontaire validée
./run_regression.sh --mode full --update-baseline
```

* **Bilan observé (`mode=full`) :** **29 / 29 cas `PASS`** en **536.5 s (8.94 min)** sur le plafond de 30.00 min (incluant `JET_INLET` sous `VSM_CVI` dans `R14`, `COMBINED_CVI` dans `R15`–`R17` jusqu'à `2.89e-08` en MPI `np=4`, et l'ensemble des Paliers B0–B4 dans `R20`–`R25` avec parité `full_river_biovolume` à `6.59e-07` et `full_river_re_k = 81990.73`), avec zéro dérive par rapport à `baseline_metrics.json`.

---

## 6.5 Protocole de Convergence de Maillage (MMS) et Vérification de Parité VTR

Lors de l'ajout d'un nouvel opérateur discret, le développeur applique la **Méthode des Solutions Manufacturées (MMS)** sur une séquence de maillages raffinés par facteur 2 ($N \in \{32, 64, 128, 256\}$). L'ordre de convergence observé est calculé entre deux maillages consécutifs de pas $2h$ et $h$ par :

$$p_{\text{obs}} = \frac{\ln\left( \|e_{2h}\|_{L^2} / \|e_h\|_{L^2} \right)}{\ln 2}$$

Un schéma centré MAC d'ordre 2 doit exhiber $p_{\text{obs}} \in [1{,}90 ; 2{,}05]$ en norme $L^2$ pour des champs lisses.

Pour valider la **parité stricte C++17 $\leftrightarrow$ Fortran 2018** sur un cas diphasique complet, on compare en post-traitement :
1. Les fichiers `<case_name>_history.csv` sur les 9 colonnes communes (`step`, `time`, `dt`, `center_of_mass_y`, `rise_velocity`, `bubble_volume`, `kinetic_energy`, `max_u`, `max_div`).
2. Les tableaux CellData (`PhaseIndicator`, `PhaseIndicator_Smoothed`, `Pressure`, `Density`, `Viscosity`, `Divergence`, `Temperature`, `Curvature`, `Velocity`, ainsi que `Scalar_Phi`, `Scalar_S`, `TurbulentViscosity` lorsque activés) des fichiers `<case_name>_p<rank>_<step:06d>.vtr` à l'aide de `pyvista` ou `vtk` en Python.

---

## 6.6 Audits Mémoire, Sanitizers CMake et Pré-validation Locale

Avant tout commit ou fusion sur le code principal, la vérification de la robustesse mémoire et de l'absence de comportements indéfinis (dépassements de halo `0..nx+1`, fuites de tampons MPI, divisions par zéro dans `InterfaceMarkers`) s'effectue via des configurations CMake dédiées en mode Debug :

### 6.6.1 Build C++17 avec AddressSanitizer et UndefinedBehaviorSanitizer

```bash
cmake -S COVOF_2D-C++ -B build_asan \
  -DCMAKE_BUILD_TYPE=Debug \
  -DCMAKE_CXX_FLAGS="-O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -Wall -Wextra"
cmake --build build_asan -j4

# Exécution sous MPI pur (OpenMPI)
mpirun -np 2 ./build_asan/covof2d_cpp VALIDATION_TOTALE/Run_Valide-CASES/validation_cas_6_laplace_droplet/case/cpp/cas_6_axeA_wy_plic_n64.json
```

### 6.6.2 Build Fortran 2018 avec vérifications de bornes et IEEE

```bash
cmake -S COVOF_2D-FORTRAN -B build_fdebug \
  -DCMAKE_BUILD_TYPE=Debug \
  -DCMAKE_Fortran_FLAGS="-O0 -g -fcheck=all -fbacktrace -ffpe-trap=invalid,zero,overflow -Wall -Wextra"
cmake --build build_fdebug -j4

mpirun -np 2 ./build_fdebug/covof2d_fortran VALIDATION_TOTALE/Run_Valide-CASES/validation_cas_6_laplace_droplet/case/fortran/cas_6_axeA_wy_plic_n64.json
```

### 6.6.3 Audit Valgrind et checklist avant commit

Pour inspecter d'éventuelles lectures hors-limites dans les routines d'échange de halos ou les allocations de marqueurs :

```bash
mpirun -np 2 valgrind --leak-check=full --track-origins=yes \
  ./build_asan/covof2d_cpp VALIDATION_TOTALE/Run_Valide-CASES/validation_cas_1_laplacian/case/cpp/cas_1_g32_bicgstab2.json
```

**Checklist minimale avant validation d'une modification :**
1. Compilation sans avertissement bloquant des deux cibles `covof2d_cpp` (C++17, `-Wall -Wextra -Wno-unused-parameter`) et `covof2d_fortran` (Fortran 2018).
2. Passage intégral de la suite rapide `./Guides_Tutos/Regression_Suite/run_regression.sh --quick` (ou `--build --mode full` avant commit majeur : **29/29 cas PASS**).
3. Passage de `python3 Guides_Tutos/Run_FC-WY-CVI-Marker/verify_cvi_markers.py` (Paliers 1, 2 et 3) lors de modifications du noyau VOF-CVI.
4. Vérification de non-fuite mémoire sous `mpirun -np 4` en mode Debug (`-fsanitize=address` / `-fcheck=all`) sur au moins un cas avec `vof.use_markers = true` ou `vsm.enabled = true`.
