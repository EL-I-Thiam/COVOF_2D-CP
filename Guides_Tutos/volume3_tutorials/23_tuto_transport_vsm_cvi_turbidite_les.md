# Tutoriel 23 : Transport Scalaire VSM-CVI, Courants de Turbidité et Turbulence LES (`RUN_VSM-CVI-Transport-Turbidite`)

> **Référence dépôt :** `VALIDATION_TOTALE/Run_CASES/RUN_VSM-CVI-Transport-Turbidite/` *(6 campagnes couvrant les Paliers P1 à P4, soit 226 exécutions C++17 & Fortran 2018 en séquentiel et MPI `np=4`)*.

Ce tutoriel transverse présente la mise en œuvre pratique des nouveaux modules environnementaux de COVOF 2D :
1. le transport scalaire lagrangien-eulérien **VSM-CVI** à grand nombre de Péclet (`vsm` + `scalar_rotation` + `scalar_transport`) ;
2. le transport actif de **sédiments $S$** avec vitesse de chute $w_s$, lois au lit Krone/Parthéniades et flottabilité (`sediment`) ;
3. les fermetures sous-maille **LES** (`WALE`, `VREMAN`, `SMAGORINSKY` + `VAN_DRIEST`, `PARABOLIC_ROUSE`) couplées aux scalaires $\Phi, S$ et à l'énergie $T$ (`turbulence`).

---

## 1. Objectifs Pédagogiques et Choix Méthodologiques

À l'issue de ce tutoriel, l'utilisateur saura :
- Configurer un cas de transport scalaire pur (`mode: "SCALAR_ROTATION"`) et évaluer la précision face à la solution analytique de Bessel–Struve (`scalar_rotation_error.csv`).
- Activer conjointement la surface libre VOF-CVI, la pénalisation Brinkman multi-obstacles et le confinement liquide sans fuite (`phase_confined: true`, `mask_obstacles: true`) pour un panache fluvial $\Phi$.
- Simuler un courant de gravité/turbidité avec flottabilité `BOUSSINESQ` ou `FULL_DENSITY`, rhéologie `KRIEGER_DOUGHERTY`, chute $w_s$ (`CONSTANT` ou `RICHARDSON_ZAKI`) et bilan dépôt/érosion au lit.
- Sélectionner la fermeture LES adaptée (`WALE` / `VREMAN` pour préserver les régimes laminaires ; `PARABOLIC_ROUSE` pour le profil d'équilibre turbulent).
- Choisir rationnellement entre **`VSM_CVI` (`STRANG_VERTICAL`)** (recommandé à grand Péclet et sur les profils stationnaires diffusifs) et **`EULERIAN_TVD`** (plus rapide sur advection-diffusion scalaire pure à champ figé).

---

## 2. Inventaire des Six Campagnes de Validation (`Cas 01` à `Cas 06`)

| Cas | Dossier dans `RUN_VSM-CVI-Transport-Turbidite/` | Physique & Méthodes Testées | Runs | Points Clés à Retenir |
| :---: | :--- | :--- | :---: | :--- |
| **01** | `01_cas_pic_conique_rotation_solide_vsm_cvi` | Rotation solide à grand Péclet ($\Gamma \in [10^{-6}, 10^{-4}]$), FCT $1/8$ & FLIP conservatif | 62 | $E_2$ réduite d'un facteur $17\times$–$55\times$ devant `EULERIAN_TVD` ; dérive masse $\sim 10^{-14}$ (`SUBQUADRANT_2X2`) |
| **02** | `02_cas_polluant_fluvial_vof_brinkman_jet` | Canal VOF-CVI, buse `JET_INLET`, source `DISK` et seuil Brinkman $K \in \{10^{-14}, 10^{-10}\}$ | 24 | Fuites `mass_air_leak == 0` et `mass_solid_leak == 0` ; flux exact `JET_INLET` (`0.044827` vs `0.044927` TVD) et parité MPI `np=4` exacte |
| **03** | `03_cas_sedimentation_rouse_1d_krone_partheniades` | Décantation $w_s$ (`CONSTANT` / `RICHARDSON_ZAKI`), équilibre de Rouse et Krone/Parthéniades | 38 | `STRANG_VERTICAL` optimal sur Rouse ($L_2 = 7.82\times 10^{-7}$, `0.00e+00`) ; `COMBINED_CVI` corrigé à `2.64e-05` (`1.79e-09` en chute) |
| **04** | `04_cas_courant_turbidite_lock_exchange` | *Lock-exchange* `BOUSSINESQ` vs `FULL_DENSITY`, `KRIEGER_DOUGHERTY` et dépôt au lit | 36 | $Fr \in [0.497, 0.505]$ ; effets non-Boussinesq et visqueux à $S_0=0.15$ ; conservation **`0.00e+00`** (`STRANG_VERTICAL` & `COMBINED_CVI`) |
| **05** | `05_cas_courant_turbidite_seuil_vof_mpi` | Courant de turbidité sous surface libre VOF-CVI franchissant un seuil Brinkman (`np=1` vs `np=4`) | 32 | `MONOLITHIC`/`FGMRES`/`BLOCK_TRIANGULAR` + `TVD_SUPERBEE` + `GEAR` ; conservation **`0.00e+00`** (`STRANG`) et **`4.15e-08`** (`COMBINED_CVI`, `np=4`) |
| **06** | `06_cas_turbulence_les_wale_seuil_vof_transport` | Invariants Poiseuille (`WALE`/`VREMAN`/`VAN_DRIEST`), Rouse turbulent, cylindre $Re=2000$ et canal fluvial $Re=3.25\times 10^5$ | 34 | $\mu_t < 10^{-15}$ en laminaire (`WALE`/`VREMAN`), $\mu_t \equiv 0$ dans l'air et les obstacles Brinkman, $Z_{\text{fit}} = 0.9998$ |

---

## 3. Recettes JSON Prêtes à l'Emploi

### 3.1 Recette A — Advection-Diffusion VSM-CVI à Grand Péclet (`SCALAR_ROTATION`)

```json
{
  "mode": "SCALAR_ROTATION",
  "mesh": { "nx": 128, "ny": 128, "lx": 1.0, "ly": 1.0 },
  "scalar_rotation": {
    "scheme": "VSM_CVI",
    "diffusivity": 1.0e-6,
    "omega": 1.5707963267948966,
    "rot_center_x": 0.5, "rot_center_y": 0.5,
    "peak_center_x": 0.5, "peak_center_y": 0.75,
    "peak_radius": 0.1, "dom_radius": 0.5, "bessel_modes": 200
  },
  "vsm": {
    "enabled": true,
    "ppdpc": 4,
    "advection_scheme": "CVI_RK2",
    "time_splitting": "SOS",
    "diffusion_time": "CRANK_NICOLSON",
    "reseeding_mode": "SUBQUADRANT_2X2",
    "max_per_quadrant": 8,
    "write_particles_vtk": false
  },
  "time": { "dt": 0.0025, "t_final": 4.0, "adaptive_dt": false },
  "boundary_conditions": {
    "left":   { "type": "DIRICHLET", "u": 0.0, "v": 0.0, "T_type": "DIRICHLET", "T": 0.0 },
    "right":  { "type": "DIRICHLET", "u": 0.0, "v": 0.0, "T_type": "DIRICHLET", "T": 0.0 },
    "bottom": { "type": "DIRICHLET", "u": 0.0, "v": 0.0, "T_type": "DIRICHLET", "T": 0.0 },
    "top":    { "type": "DIRICHLET", "u": 0.0, "v": 0.0, "T_type": "DIRICHLET", "T": 0.0 }
  }
}
```

### 3.2 Recette B — Blocs `scalar_transport`, `sediment` et `turbulence` en Canal VOF-CVI + Seuil

À insérer dans un cas `mode: "NAVIER_STOKES"` configuré en `MONOLITHIC` / `GMRES` (ou `BICGSTAB2`) / `BLOCK_TRIANGULAR` avec `convective_scheme: "TVD_SUPERBEE"` et `time_scheme: "GEAR"` :

```json
  "vsm": {
    "enabled": true,
    "ppdpc": 4,
    "advection_scheme": "CVI_RK2",
    "time_splitting": "SOS",
    "diffusion_time": "CRANK_NICOLSON",
    "reseeding_mode": "SUBQUADRANT_2X2",
    "max_per_quadrant": 8
  },
  "scalar_transport": {
    "enabled": true,
    "scheme": "VSM_CVI",
    "diffusivity": 1.0e-6,
    "phase_confined": true,
    "water_threshold": 0.5,
    "mask_obstacles": true,
    "sources": [
      { "type": "DISK", "xc": 0.55, "yc": 0.28, "radius": 0.07, "rate": 2.0, "t_start": 0.0, "t_end": 1.0 }
    ],
    "station_x": [1.5, 2.2, 2.7]
  },
  "sediment": {
    "enabled": true,
    "scheme": "VSM_CVI",
    "buoyancy_mode": "BOUSSINESQ",
    "settling_model": "CONSTANT",
    "settling_splitting": "STRANG_VERTICAL",
    "viscosity_model": "CONSTANT",
    "rho_s": 2650.0,
    "w_s0": 0.005,
    "diffusivity": 1.0e-5,
    "bed_flux_enabled": true,
    "deposit_on_obstacles": true,
    "tau_cd": 0.5,
    "tau_ce": 0.15,
    "M_e": 5.0e-4,
    "erodible_infinite_bed": false,
    "initial_bed_mass": 0.01,
    "phase_confined": true,
    "mask_obstacles": true,
    "ic_type": "LOCK_EXCHANGE_LEFT",
    "ic_value": 0.02,
    "ic_x1": 1.1, "ic_y1": 0.65
  },
  "turbulence": {
    "enabled": true,
    "model": "WALE",
    "C_w": 0.325,
    "Sc_t_phi": 0.7,
    "Sc_t_S": 0.7,
    "two_phase_water_only": true,
    "buoyancy_damping": true,
    "wall_stress_model": "QUADRATIC_CD",
    "bed_Cd": 0.0025
  }
```

---

## 4. Exécution, Visualisation ParaView et Bonnes Pratiques

### Lancement d'une campagne complète (C++17, Fortran 2018 & MPI)

```bash
BASE=VALIDATION_TOTALE/Run_CASES/RUN_VSM-CVI-Transport-Turbidite
python3 "$BASE/05_cas_courant_turbidite_seuil_vof_mpi/scripts/run_all_simulations.py"
python3 "$BASE/05_cas_courant_turbidite_seuil_vof_mpi/scripts/postprocess_analysis.py"
```

### Exploitation sous ParaView et critères de choix

1. **Champs multi-physiques :** charger la série `.pvtr`, tracer l'isocontour `PhaseIndicator = 0.5` pour la surface libre, et afficher conjointement `Scalar_Phi` (polluant), `Scalar_S` (courant de turbidité) et `TurbulentViscosity` ($\mu_t$, nulle dans l'air et les obstacles).
2. **Choix du schéma scalaire selon le régime :**
   - Utiliser `VSM_CVI` avec `reseeding_mode: "SUBQUADRANT_2X2"` (`ppdpc >= 4`) et `settling_splitting: "STRANG_VERTICAL"` pour préserver les pics raides à grand nombre de Péclet tout en garantissant la conservation exacte de la masse.
   - Éviter `CELL_R1_R2` (oscillations résiduelles) et réserver `COMBINED_CVI` aux cas convectifs 2D avec dépôt au lit (`Cas 04`–`Cas 05`, conservation $\le 4.15\times 10^{-8}$) plutôt qu'aux équilibres diffusifs stationnaires 1D de Rouse.
   - Pour les études purement paramétriques ou à faible Péclet où le temps CPU prime sans champs de vitesse couplés VOF, `EULERIAN_TVD` reste $\sim 20\times$ plus rapide en transport pur, mais au prix d'une diffusion numérique marquée sur les gradients raides.
