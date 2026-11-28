"""Nonmetal rule (bonded d/f atoms).

The moment on a nonmetal atom (N C P O S Se F Cl Br I) is small and induced; its own a_i says little
about the magnetic states a geometry-only model cannot separate.  Its ambiguity is taken from the
magnetic atoms it is bonded to:

    hop1_i = mean of the gauge-fixed a_j over the d-/f-block atoms j bonded to atom i
             (atoms without a bonded d/f atom keep their own gauge-fixed a_i)
    T8 of a nonmetal element = T8 of {hop1_i}   (frame-force filter on query sites as usual)

Bond graph: ase.neighborlist.neighbor_list('ij') with natural_cutoffs(mult = 1.2), periodic images
included (a d/f atom bonded through two images counts twice).
d/f atoms by atomic number: d block Z 21-30, 39-48, 72-80; f block Z 57-71, 89-103.
"""

from __future__ import annotations

import numpy as np

NONMETALS = ("N", "C", "P", "O", "S", "Se", "F", "Cl", "Br", "I")
DF_Z = frozenset(range(21, 31)) | frozenset(range(39, 49)) | frozenset(range(72, 81)) \
    | frozenset(range(57, 72)) | frozenset(range(89, 104))
BOND_CUTOFF_MULT = 1.2


def is_df(numbers) -> np.ndarray:
    """True for d-/f-block atoms (see DF_Z)."""
    return np.isin(np.asarray(numbers), list(DF_Z))


def bonded_df_mean(atoms, a_atom: np.ndarray, mult: float = BOND_CUTOFF_MULT) -> tuple[np.ndarray, np.ndarray]:
    """Per atom of one frame: (hop1, has_bonded_df).

    a_atom: gauge-fixed a of every atom of the frame (0 where no value exists).
    hop1 = mean a over the bonded d/f atoms; atoms without one keep a_atom.
    """
    from ase.neighborlist import natural_cutoffs, neighbor_list

    a_atom = np.asarray(a_atom, float)
    n = len(atoms)
    if a_atom.shape != (n,):
        raise ValueError("a_atom must have one value per atom")
    hop = a_atom.copy()
    has = np.zeros(n, bool)
    df = is_df(atoms.numbers)
    if df.any():
        i, j = neighbor_list("ij", atoms, natural_cutoffs(atoms, mult=mult))
        m = df[j]
        if m.any():
            count = np.bincount(i[m], minlength=n)
            total = np.bincount(i[m], weights=a_atom[j[m]], minlength=n)
            has = count > 0
            hop[has] = total[has] / count[has]
    return hop, has
