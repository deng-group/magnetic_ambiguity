# magnetic_ambiguity

How much of a DFT dataset's magnetism is **not determined by its geometry**?

For every atom of an element we find its geometric twins (nearest neighbours in SOAP space) and ask how
far their DFT magnetic moments disagree.  The dataset ambiguity is the mean disagreement of the most
ambiguous sites.  It needs DFT data only (no model, no training) and indicates where a magnetic
interatomic potential (mMACE) improves forces over a geometry-only one (MACE).

```
a_i = median over the twins j of site i of | m_i - m_j |       site ambiguity     [muB]
T_p = mean of the largest p % of the a_i                        dataset ambiguity  [muB]
```

- **Moment sign.**  Each frame is flipped so that the element's summed moment is positive, which removes
  the arbitrary global spin sign of a frame.
- **Nonmetals** (N C P O S Se F Cl Br I) take the ambiguity of the d/f atoms they are bonded to.
- **Tail fraction p** is adjustable (`--tail`).  All results here use p = 8 % (**T8**) as a demonstration.

## Quick start

```bash
pip install -r requirements.txt
python -m magnetic_ambiguity run --input data/inhouse/LiCoO2_all_U_MACE_atomic_forces.extxyz \
    --element Co --out results/licoo2_u --species inhouse --fmax none
```

Input: extxyz frames with per-atom collinear moments and DFT forces.  Output: a per-site table and a
one-row summary with T8.  All options, the other subcommands and the full definition:
[magnetic_ambiguity/README.md](magnetic_ambiguity/README.md).

## Contents

| folder | content |
|---|---|
| [`magnetic_ambiguity/`](magnetic_ambiguity/README.md) | the code; usage and the full algorithm |
| [`data/inhouse/`](data/inhouse/README.md) | 29 in-house DFT datasets (extxyz: moments, DFT forces, MACE forces) |
| [`data/matpes/`](data/matpes/README.md) | how to rebuild the MatPES element pools (not stored) |
| [`results/final/`](results/final/README.md) | T8 and MACE / mMACE force errors: every MatPES element (PBE, r2SCAN) and the in-house datasets; figures |
| [`results/reference/`](results/reference/README.md) | earlier T8 tables kept as check values |
