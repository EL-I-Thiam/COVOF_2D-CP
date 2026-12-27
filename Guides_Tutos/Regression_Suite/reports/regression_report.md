# Rapport de Régression COVOF-2D (`mode=full`)

- **Date (UTC)** : 2026-12-27T01:37:51Z
- **Moteurs** : `cpp, fortran`
- **Durée totale** : **2.5 s (0.04 min)** / plafond 30.00 min

| ID | Groupe | Statut | Durée (s) | Détails C++ / Math | Détails Fortran | Parité / Baseline |
| :--- | :--- | :---: | :---: | :--- | :--- | :--- |
| `R25_biofilm_full_river_coupling` | `G3_VSM_Sediment_LES` | **PASS** | 2.55 | river:biovol=0.0710,Ms=5.73e-03,ReK=81990.72 | river:biovol=0.0710,Ms=5.75e-03,ReK=81990.73 | Parité full_river_biovolume: diff=6.59e-07 |
