#!/usr/bin/env python3
"""Add a model's per-atom forces to an in-house extxyz file as a new array (default mMACE_force).

Text-level: every existing number of the extxyz file is kept character for character (positions, moments,
DFT_force, MACE_force), three columns are appended to each atom line and `:<array>:R:3` to Properties.

The model forces come from a per-atom CSV (one row per atom, frames in dataset order) with columns
    pathname, config_index, atom_index, atom_symbol, dft_force_{x,y,z}, mace_force_{x,y,z}
(`mace_force_*` = prediction of the evaluated model).  Each extxyz frame is matched to a CSV frame with the
same path_name, the same species sequence and identical DFT forces (max |dF| <= --tol, default 1e-6 eV/A).
Duplicate frames are consumed in order.  Every extxyz frame must find a match; CSV frames that are not in
the extxyz file are reported.

    python -m magnetic_ambiguity add-forces --extxyz IN.extxyz --csv force_comparison.csv --out OUT.extxyz \
        --label "mMACE fine-tune ..." [--element Co]
With --element the component MAE of MACE and of the new array on that element is printed (meV/A).
"""
from __future__ import annotations

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd


def columns(properties: str) -> dict[str, tuple[int, int]]:
    """Properties=species:S:1:pos:R:3:... -> {name: (first column, count)}."""
    parts = properties.split(":")
    out, col = {}, 0
    for k in range(0, len(parts), 3):
        out[parts[k]] = (col, int(parts[k + 2]))
        col += int(parts[k + 2])
    return out


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--extxyz", type=Path, required=True)
    ap.add_argument("--csv", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--array", default="mMACE_force")
    ap.add_argument("--label", default="", help="written to the frame comment as <array>_model=\"...\"")
    ap.add_argument("--element", default=None)
    ap.add_argument("--tol", type=float, default=1e-6)
    a = ap.parse_args(argv)
    if a.out.exists():
        raise FileExistsError(a.out)

    use = ["pathname", "config_index", "atom_index", "atom_symbol"] + [f"{p}_force_{x}" for p in ("dft", "mace") for x in "xyz"]
    t = pd.read_csv(a.csv, usecols=use)
    frames: dict[str, list] = {}
    for _, g in t.groupby("config_index", sort=True):
        g = g.sort_values("atom_index")
        frames.setdefault(str(g.pathname.iloc[0]), []).append(
            [g.atom_symbol.to_numpy(str), g[["dft_force_x", "dft_force_y", "dft_force_z"]].to_numpy(float),
             g[["mace_force_x", "mace_force_y", "mace_force_z"]].to_numpy(float), False])
    n_csv = sum(len(v) for v in frames.values())

    lines = a.extxyz.read_text().splitlines()
    out, pos, n_frames, worst = [], 0, 0, 0.0
    err_old, err_new = [], []
    while pos < len(lines):
        if not lines[pos].strip():
            pos += 1
            continue
        n = int(lines[pos]); header = lines[pos + 1]; body = [ln.split() for ln in lines[pos + 2:pos + 2 + n]]
        m = re.search(r"Properties=(\S+)", header)
        if m is None or a.array in m.group(1).split(":"):
            raise ValueError(f"frame {n_frames}: no Properties, or {a.array} already present")
        col = columns(m.group(1))
        name = re.search(r'path_name=("[^"]*"|\S+)', header).group(1).strip('"')
        species = np.asarray([b[col["species"][0]] for b in body])
        c0 = col["DFT_force"][0]
        dft = np.asarray([[float(v) for v in b[c0:c0 + 3]] for b in body])
        match = None
        for cand in frames.get(name, []):
            if not cand[3] and len(cand[0]) == n and (cand[0] == species).all() and np.abs(cand[1] - dft).max() <= a.tol:
                match = cand
                break
        if match is None:
            raise ValueError(f"frame {n_frames} ({name}): no unused CSV frame with the same species and DFT forces")
        match[3] = True
        worst = max(worst, float(np.abs(match[1] - dft).max()))
        if "MACE_force" in col:
            c1 = col["MACE_force"][0]
            old = np.asarray([[float(v) for v in b[c1:c1 + 3]] for b in body])
            sel = species == a.element if a.element else np.ones(n, bool)
            err_old.append((old - dft)[sel]); err_new.append((match[2] - dft)[sel])
        header = header.replace(m.group(0), f"{m.group(0)}:{a.array}:R:3")
        if a.label:
            header += f' {a.array}_model="{a.label}"'
        out += [lines[pos], header]
        out += [f"{ln.rstrip()} {f[0]:16.8f} {f[1]:16.8f} {f[2]:16.8f}" for ln, f in zip(lines[pos + 2:pos + 2 + n], match[2])]
        pos += 2 + n; n_frames += 1
    a.out.write_text("\n".join(out) + "\n")
    unused = n_csv - n_frames
    print(f"{a.extxyz.name}: {n_frames} frames written with {a.array}; CSV frames {n_csv}, not in the extxyz file {unused}; "
          f"max |dF_DFT| extxyz vs CSV {worst:.2e} eV/A")
    if err_old:
        eo, en = np.concatenate(err_old), np.concatenate(err_new)
        mo, mn = 1e3 * np.abs(eo).mean(), 1e3 * np.abs(en).mean()
        print(f"  {a.element or 'all atoms'} ({len(eo)} atoms): MACE MAE {mo:.2f}  {a.array} MAE {mn:.2f} meV/A  "
              f"dMAE {mo - mn:.2f}  I_F {100 * (1 - mn / mo):.2f} %")


if __name__ == "__main__":
    main()
