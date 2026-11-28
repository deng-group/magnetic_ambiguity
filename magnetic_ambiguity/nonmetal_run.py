#!/usr/bin/env python3
"""T8 of a nonmetal element from its bonded d/f atoms (nonmetal rule, magnetic_ambiguity/nonmetal.py).

Needs finished `python -m magnetic_ambiguity run` outputs of the same dataset:
  * the nonmetal element itself (its sites.parquet gives the query sites, the frame-force filter and
    the own gauge-fixed a_i used for atoms without a bonded d/f atom);
  * every d-/f-block element present in the frames (their sites.parquet give the gauge-fixed a_j).
Site tables are joined on (frame_label, atom_index); frame_label is the frame's matpes_id / path_name / name
and must be unique per frame.  d/f atoms whose element has no site table stop the run unless
--missing-zero is given (then they count with a = 0).

    python -m magnetic_ambiguity nonmetal --pool data/matpes/pools/pbe/O.extxyz --element O \
        --runs results/matpes_pbe --out results/matpes_pbe/O/nonmetal_bonded_T8.csv
where results/matpes_pbe/<El>/sites.parquet exist for O and for the d/f elements.
Writes one CSV row: n_sites, share of sites with a bonded d/f atom, T8 of the own gauge-fixed a_i, T8_hop1.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from ase.data import atomic_numbers
from ase.io import iread

from .dataset_ambiguity import frame_force_mask, tail_mean
from .nonmetal import BOND_CUTOFF_MULT, DF_Z, NONMETALS, bonded_df_mean


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pool", type=Path, required=True, help="extxyz pool of the nonmetal element (whole frames)")
    ap.add_argument("--element", required=True)
    ap.add_argument("--runs", type=Path, required=True, help="directory with <El>/sites.parquet of the same dataset")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--tail", type=float, default=0.08)
    ap.add_argument("--fmax", type=lambda t: None if t.lower() == "none" else float(t), default=20.0)
    ap.add_argument("--mult", type=float, default=BOND_CUTOFF_MULT, help="natural_cutoffs multiplier of the bond graph")
    ap.add_argument("--missing-zero", action="store_true", help="d/f atoms without a site table count with a = 0")
    a = ap.parse_args(argv)
    if a.element not in NONMETALS:
        print(f"note: {a.element} is not in the nonmetal list {NONMETALS}", flush=True)

    cols = ["frame_label", "source_frame_index", "atom_index", "ambiguity_gauge_muB", "frame_fmax_eV_A"]
    own = pd.read_parquet(a.runs / a.element / "sites.parquet", columns=cols)
    if (own.frame_label == "").any() or own.groupby("frame_label").source_frame_index.nunique().max() != 1:
        raise ValueError("frame_label must be present and unique per frame")
    own_by_frame = {int(k): g for k, g in own.groupby("source_frame_index")}

    # gauge-fixed a of every d/f atom: frame_label -> {atom_index: a}
    metal: dict[str, dict[int, float]] = {}
    have = set()
    for d in sorted(p for p in a.runs.iterdir() if (p / "sites.parquet").exists()):
        if atomic_numbers.get(d.name) not in DF_Z:
            continue
        t = pd.read_parquet(d / "sites.parquet", columns=["frame_label", "atom_index", "ambiguity_gauge_muB"])
        for label, idx, val in zip(t.frame_label.to_numpy(), t.atom_index.to_numpy(), t.ambiguity_gauge_muB.to_numpy()):
            metal.setdefault(label, {})[int(idx)] = float(val)
        have.add(d.name)
    print(f"d/f site tables: {sorted(have)}", flush=True)

    hop_all, has_all, own_all, keep_all = [], [], [], []
    missing: dict[str, int] = {}
    for k, atoms in enumerate(iread(str(a.pool), index=":", format="extxyz")):
        g = own_by_frame.get(k)
        if g is None:                     # frame dropped by the population rules of the run
            continue
        label = g.frame_label.iloc[0]
        a_atom = np.zeros(len(atoms))
        sym = atoms.get_chemical_symbols()
        lookup = metal.get(label, {})
        for q, z in enumerate(atoms.numbers):
            if z in DF_Z:
                if q in lookup:
                    a_atom[q] = lookup[q]
                elif sym[q] in have:
                    raise KeyError(f"frame {label}: {sym[q]} atom {q} not in its site table")
                else:
                    missing[sym[q]] = missing.get(sym[q], 0) + 1
        idx = g.atom_index.to_numpy()
        a_atom[idx] = g.ambiguity_gauge_muB.to_numpy()
        hop, has = bonded_df_mean(atoms, a_atom, mult=a.mult)
        hop_all.append(hop[idx]); has_all.append(has[idx]); own_all.append(a_atom[idx])
        keep_all.append(frame_force_mask(g.frame_fmax_eV_A.to_numpy(), a.fmax))
    if missing and not a.missing_zero:
        raise RuntimeError(f"d/f atoms without a site table: {missing}; run those elements or pass --missing-zero")
    hop, has, a_own, keep = (np.concatenate(x) for x in (hop_all, has_all, own_all, keep_all))
    if len(hop) != len(own):
        raise RuntimeError(f"{len(own) - len(hop)} sites of the run were not found in the pool file")
    tp = f"T{round(a.tail * 100)}"
    row = {"element": a.element, "n_sites": int(keep.sum()), "share_bonded_df_percent": float(100 * has[keep].mean()),
           f"{tp}_gauge_muB": tail_mean(a_own[keep], a.tail) if a_own[keep].sum() > 0 else 0.0,
           f"{tp}_hop1_muB": tail_mean(hop[keep], a.tail) if hop[keep].sum() > 0 else 0.0,
           "mean_hop1_muB": float(hop[keep].mean()), "fmax_filter_eV_A": a.fmax, "bond_cutoff_mult": a.mult,
           "df_elements_with_table": " ".join(sorted(have)), "df_atoms_without_table": json.dumps(missing)}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([row]).to_csv(a.out, index=False, float_format="%.10g")
    print(json.dumps(row, indent=1))


if __name__ == "__main__":
    main()
