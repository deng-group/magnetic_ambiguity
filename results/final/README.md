# Final tables

Ambiguity = T8 with frame-gauge-fixed signed moments (`T8_gauge`); for the nonmetals N C P O S Se F Cl Br I
the T8 of the bonded d/f atoms (`T8_hop1`).  Query sites in frames with max |F_DFT| > 20 eV/A excluded.
Force errors are component MAE in meV/A; `I_F = 100 (1 - MAE_mMACE / MAE_MACE)`.

| file | content |
|---|---|
| `matpes_pbe_elements.csv`, `matpes_r2scan_elements.csv` | per element (>= 1000 atoms): n, MAE_MACE, MAE_mMACE, I_F, T8_gauge, T8_hop1, group, x = ambiguity used in the figures |
| `matpes_all_elements_MAE_IF_T8.csv` | both functionals side by side, all 89 elements |
| `matpes_*_threshold_fit.json` | hinge fit of I_F against the ambiguity (threshold T*, baseline, slope, correlations) |
| `matpes_*_gauge_T8.csv` | per element: T3..T50 with raw signed and gauge-fixed moments, share of sites flipped |
| `matpes_*_nonmetal_bonded_T8.csv` | per element: share of sites bonded to a d/f atom, T8_gauge, T8_hop1 |
| `inhouse_gauge_T8.csv` | 29 in-house populations: T5..T20 raw signed and gauge-fixed (all sites, no force filter) |
| `inhouse_mace_mmace_force_mae.csv` | five in-house datasets: MACE and mMACE force MAE, dMAE, I_F (central element and all atoms) |
| `figures/` | periodic table (T8 and I_F, PBE / r2SCAN) and the two T8-vs-I_F figures |

Models behind the force errors (evaluated in float32 on every atom; mMACE with the DFT
moments, no magnetic SCF):

| data | MACE | mMACE |
|---|---|---|
| MatPES-PBE 2025.2 | MACE 0.3.17, 300 epochs | mMACE, 300 epochs |
| MatPES-r2SCAN 2025.2 | MACE 0.3.17, 300 epochs | mMACE, 300 epochs |
| in-house | per-dataset MACE (the `MACE_force` array of `data/inhouse`) | fine-tune of the MatPES-PBE mMACE above |

