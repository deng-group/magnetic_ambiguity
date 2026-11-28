# Reference tables (check values)

T8 computed with the raw signed moments (no frame gauge, no nonmetal rule).  A rerun of the package
reproduces them in the column `T8_signed_muB` of `summary.csv` (or with `--moments signed`).
The current results are in `../final/`.

| file | content |
|---|---|
| `inhouse_static_T3_T100_a6afa070e5c40baa.csv` | 5 in-house static populations: n_sites, A, median, C, T3..T100 |
| `inhouse_temperature_series_T8_a6afa070e5c40baa.csv` | Co3O4 and N2VP temperature series: T8, T20, A, median, top-8 % count / threshold, k_eff |
| `matpes_T8_frameforce20_6cf4308f08ed0600.csv` | 14 elements x MatPES PBE / r2SCAN: n_sites, T8, T20 |
| `mpmm_T8_14_elements_6cf4308f08ed0600.csv` | the same 14 elements in MP-MM: sites, T8, T20, A, median, P, k_eff |

The 16-character tags in the file names are settings hashes of the runs that produced the tables.

## Selected values

| population | n sites | T8 (muB) | settings |
|---|---:|---:|---|
| in-house CrO2 +U (Cr) | 5,760 | 0.231 | no force filter |
| in-house Li0.5CoO2 +U (Co) | 4,528 | 1.713 | no force filter |
| in-house LiCoO2 +U (Co) | 3,648 | 1.420 | no force filter |
| in-house NVP no U (V) | 20,496 | 0.601 | no force filter |
| in-house NVP +U (V) | 20,680 | 0.856 | no force filter |
| in-house Co3O4 900 K (Co) | 1,920 | 1.486 | no force filter |
| MatPES-PBE Fe | 101,637 | 3.939 | fmax 20 |
| MatPES-r2SCAN Cr | 31,679 | 5.595 | fmax 20 |
| MP-MM Mn | 126,398 | 8.396 | fmax 20 |

The in-house values were computed with a global 7-species SOAP basis, no |m| filter and no
frame-force filter (`--species inhouse --fmax none`); the MatPES and MP-MM values with the per-structure
basis, the whole-frame |m| > 8 muB drop and the 20 eV/A frame-force filter (`--max-abs-moment 8`,
default `--fmax 20`).  Both bases give identical descriptors after L2 normalisation.

Spot check:

```bash
python -m magnetic_ambiguity run --input data/inhouse/Co3O4_900_MACE_atomic_forces.extxyz \
    --element Co --out results/check/co3o4_900K --species inhouse --fmax none
```
and compare `T8_signed_muB` in `summary.csv` with 1.48618.  On Co3O4 50 K and N2VP 50 K the package
reproduces the stored site tables (neighbour lists, distances, k_eff, a_i, T8) bit for bit.
