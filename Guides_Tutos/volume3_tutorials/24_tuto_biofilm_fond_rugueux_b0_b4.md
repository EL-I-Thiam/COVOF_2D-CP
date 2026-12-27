# Tutoriel 24 : Biofilm sur Fond Rugueux, Rhéologie EPS et Couplage Fluvial Complet (`Paliers B0–B4`)

> **Référence dépôt :** `VALIDATION_TOTALE/Run_CASES/RUN_Biofilm_Fond_Rugueux/` *(campagnes `00` à `08` couvrant les Paliers B0 à B4 : fonds rugueux Nikuradse, milieu poreux Darcy-Brinkman-Stokes, cinétique de Monod, rhéologie non-newtonienne / von Mises et couplage bidirectionnel VSM-CVI)*.

Ce tutoriel détaille la mise en œuvre progressive du module `biofilm` et des générateurs de fonds rugueux (`ROUGH_BED_SINUS`, `ROUGH_BED_PEBBLES`, loi logarithmique de Nikuradse $k_s$) en couplage avec VOF-PLIC-CVI, la turbulence sous-maille `WALE` et le transport particulaire `VSM_CVI`.

---

## 1. Objectifs Pédagogiques

À l'issue de ce tutoriel, l'utilisateur saura :
- Générer un fond rugueux déterministe (`ROUGH_BED_SINUS` ou lit de galets log-normal `ROUGH_BED_PEBBLES`) et paramétrer la rugosité sous-maille de Nikuradse (`turbulence.roughness_ks`).
- Modéliser un biofilm hétérogène par l'approche **Darcy-Brinkman-Stokes** (`perm_model = "KOZENY_CARMAN"`, atténuation LES `POROSITY_POWER`, diffusion entravée `MILLINGTON_QUIRK`).
- Activer la croissance biologique couplée au substrat $\Phi$ (`reaction_enabled`, `growth_enabled`, cinétique `"MONOD"`) avec redistribution conservative FCT $1/8$ (`B <= B_max`).
- Simuler une matrice polymérique EPS viscoplastique (`"HERSCHEL_BULKLEY"` ou `"CARREAU_YASUDA"`) et la rupture cohésive de **von Mises** (`sigma_vm_crit`, `k_slough`).
- Coupler bidirectionnellement la biomasse arrachée/réattachée au transport sédimentaire lagrangien `VSM_CVI` (`couple_detachment_to_sediment: true`, `k_att > 0`) et exploiter `biofilm_diagnostics.csv` ($Re_K$, $C_f$, $n_{\text{eff}}$).

---

## 2. Inventaire des Campagnes de Validation (`RUN_Biofilm_Fond_Rugueux/`)

| Cas | Dossier dans `RUN_Biofilm_Fond_Rugueux/` | Palier & Physique Testés | Points Clés Validés |
| :---: | :--- | :--- | :--- |
| **B0** | `04_cas_palier_b0_nikuradse_fonds_rugueux` | `ROUGH_BED_SINUS` / `PEBBLES` + `nikuradse_log_coeff` | Loi log rugueuse $C_{\log}(z_1, k_s)$ et frottement turbulent sur lit de galets (`np=4`) |
| **B1** | `05_cas_palier_b1_biofilm_darcy_brinkman_kozeny_carman` | Biofilm DBS statique, Kozeny-Carman & Millington-Quirk | Déviation d'écoulement dans le lit poreux, amortissement LES et parité C++/F90 |
| **B2** | `06_cas_palier_b2_biofilm_monod_growth_fct` | Réaction de Monod sur $\Phi$, croissance $B(t)$ & FCT $1/8$ | Borne stricte $0 \le B \le (1-\varepsilon_{\min})\rho_{\text{bio}}$ et couplage érosion-substrat |
| **B3** | `07_cas_palier_b3_biofilm_rheologie_von_mises` | `HERSCHEL_BULKLEY` / `CARREAU_YASUDA` + *sloughing* von Mises | Accord Poiseuille HB/CY et seuil d'arrachement cohésif $\sigma_{\text{vM}} > \sigma_{\text{vM,crit}}$ |
| **B4** | `08_cas_palier_b4_couplage_fluvial_complet` | **Cas B7 complet** : VOF-CVI + `PEBBLES` + `WALE` + HB + `VSM_CVI` bidirectionnel | Zéro fuite air/galets, synchro particulaire `apply_eulerian_delta_to_particles`, transition $Re_K$ (`0.8` $\to$ `150.2`) & $n_{\text{eff}}$ |

---

## 3. Recette JSON Complète : Canal Fluvial VOF-CVI avec Galets, Biofilm Réactif et Sédiments (`Cas B7`)

À placer dans un cas `mode: "NAVIER_STOKES"` (`MONOLITHIC`, `BICGSTAB2` ou `GMRES`, `BLOCK_TRIANGULAR`, `TVD_SUPERBEE`, `GEAR`) avec surface libre VOF-CVI et maillage cartésien :

```json
  "obstacles": [
    {
      "type": "ROUGH_BED_PEBBLES",
      "x0": 0.25, "x1": 1.85, "y0": 0.0,
      "d50": 0.06, "spacing": 0.11, "sigma_g": 1.25, "seed": 42,
      "permeability": 1.0e-14
    }
  ],
  "turbulence": {
    "enabled": true,
    "model": "WALE",
    "C_w": 0.325,
    "Sc_t_phi": 0.7,
    "Sc_t_S": 0.7,
    "two_phase_water_only": true,
    "wall_stress_model": "LOG_LAW",
    "roughness_ks": 0.015
  },
  "biofilm": {
    "enabled": true,
    "perm_model": "KOZENY_CARMAN",
    "K0_bio": 1.0e-6,
    "rho_bio": 1040.0,
    "eps_min": 0.10,
    "les_damping_mode": "POROSITY_POWER",
    "les_damping_exp": 2.0,
    "diffusivity_model": "MILLINGTON_QUIRK",
    "allow_scalar_inside": true,
    "write_diagnostics": true,
    "ic_type": "CONFORMAL_BED",
    "ic_eps0": 0.25,
    "ic_x0": 0.10, "ic_x1": 1.90,
    "ic_layer_thickness": 0.04,
    "reaction_enabled": true,
    "growth_enabled": true,
    "kinetics_model": "MONOD",
    "mu_max": 1.5e-4,
    "yield_Y": 0.45,
    "Ks": 0.05,
    "kd": 1.0e-5,
    "k_det": 0.05,
    "tau_ce_bio": 0.20,
    "k_att": 0.25,
    "couple_detachment_to_sediment": true,
    "time_accel": 500.0,
    "rheology_model": "HERSCHEL_BULKLEY",
    "eps_hb_K": 0.5,
    "eps_hb_n": 0.7,
    "eps_hb_tau_y": 0.05,
    "eps_hb_m_reg": 200.0,
    "sigma_vm_crit": 0.35,
    "k_slough": 0.25
  },
  "sediment": {
    "enabled": true,
    "scheme": "VSM_CVI",
    "buoyancy_mode": "FULL_DENSITY",
    "settling_model": "RICHARDSON_ZAKI",
    "settling_splitting": "STRANG_VERTICAL",
    "viscosity_model": "KRIEGER_DOUGHERTY",
    "rho_s": 1040.0,
    "w_s0": 0.002,
    "diffusivity": 1.0e-5,
    "bed_flux_enabled": true,
    "phase_confined": true,
    "mask_obstacles": true,
    "ic_type": "ZERO"
  }
```

---

## 4. Exécution, Contrôle de Régression et Exploitation des Résultats

### Lancement du benchmark complet Palier B4 (`Cas B7`)

```bash
BASE=VALIDATION_TOTALE/Run_CASES/RUN_Biofilm_Fond_Rugueux/08_cas_palier_b4_couplage_fluvial_complet
python3 "$BASE/scripts/create_cases.py"
python3 "$BASE/scripts/run_all_simulations.py"
python3 "$BASE/scripts/postprocess_analysis.py"
```

### Vérification rapide dans `Regression_Suite`

```bash
cd Guides_Tutos/Regression_Suite
./run_regression.sh --cases R20,R21,R22,R23,R24,R25
```

### Analyse des champs VTK et diagnostics CSV

1. **`biofilm_diagnostics.csv` :** Suivre simultanément le biovolume total, la masse érodée/réattachée et les trois indicateurs hydrauliques exportés à chaque pas de diagnostic : `re_k_max`, `cf_eff` et `n_manning_eff`.
2. **ParaView :** Superposer l'isocontour `PhaseIndicator = 0.5` (surface libre), la géométrie des galets (`solid_mask`), `Biomass_B` ($B$), `Scalar_Phi` (consommation réactive de nutriments), `Scalar_S` (flocs et biomasse arrachée sur particules `VSM_CVI`) et `Velocity`.
