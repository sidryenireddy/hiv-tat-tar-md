#!/usr/bin/env python3
"""RMSD traces and per-residue RMSF for one trajectory.

The analysis shown in Figure 7 of the manuscript.

    python3 rmsd_rmsf.py --top system.prmtop --traj prod.dcd --out fig7/

Following the Methods: each simulation is aligned to its own first frame, RMSD
is computed over non-hydrogen atoms, and RMSF is reported separately for the
protein CA atoms and the nucleic acid. The frame stride is set here, and no
equilibration frames are discarded.

Writes a CSV beside each plot so the figure's source data is in the repo
rather than only the image.
"""

import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mdtraj as md
import numpy as np
import pandas as pd


def load(top: str, traj: str, stride: int) -> md.Trajectory:
    t = md.load(traj, top=top, stride=stride)
    # Solvent and ions are not part of either measurement.
    solute = t.topology.select("not water and not resname Na+ Cl- NA CL")
    return t.atom_slice(solute)


def rmsd_trace(t: md.Trajectory) -> np.ndarray:
    heavy = t.topology.select("not element H")
    return md.rmsd(t, t, frame=0, atom_indices=heavy) * 10.0   # nm -> A


def rmsf_by_residue(t: md.Trajectory, selection: str, offset: int = 0):
    idx = t.topology.select(selection)
    if len(idx) == 0:
        return None, None
    sub = t.atom_slice(idx)
    sub.superpose(sub, frame=0)                          # own frame 0
    fluct = md.rmsf(sub, sub, frame=0) * 10.0            # nm -> A
    resids = np.array([sub.topology.atom(i).residue.resSeq
                       for i in range(sub.n_atoms)])
    if offset:
        keep = resids > offset
        return resids[keep] - offset, fluct[keep]
    return resids, fluct


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--top", required=True, help="prmtop or reference pdb")
    p.add_argument("--traj", required=True, help="dcd / nc trajectory")
    p.add_argument("--out", default="rmsd_rmsf", help="output directory")
    p.add_argument("--stride", type=int, default=1)
    p.add_argument("--label", default=None, help="construct name for titles")
    p.add_argument("--offset", type=int, default=0,
                   help="drop this many leading protein residues "
                        "(use 3 to remove the spurious ACE residues)")
    p.add_argument("--frame-ps", type=float, default=5.0,
                   help="ps per saved frame, for the time axis")
    args = p.parse_args()

    os.makedirs(args.out, exist_ok=True)
    label = args.label or os.path.basename(args.traj)

    t = load(args.top, args.traj, args.stride)
    print(f"{label}: {t.n_frames} frames, {t.n_atoms} solute atoms")

    # ---- RMSD ----------------------------------------------------------
    r = rmsd_trace(t)
    time_ns = np.arange(len(r)) * args.frame_ps * args.stride / 1000.0

    pd.DataFrame({"time_ns": time_ns, "rmsd_A": r}).to_csv(
        os.path.join(args.out, f"{label}_rmsd.csv"), index=False)

    plt.figure(figsize=(7, 4))
    plt.plot(time_ns, r, lw=0.8)
    plt.xlabel("Time (ns)")       # not "Timestep (2 fs)" -- see simulation/README
    plt.ylabel("RMSD (Å)")
    plt.title(f"RMSD, heavy atoms - {label}")
    plt.tight_layout()
    plt.savefig(os.path.join(args.out, f"{label}_rmsd.png"), dpi=200)
    plt.close()

    # ---- RMSF ----------------------------------------------------------
    for name, sel, off in (("protein", "protein and name CA", args.offset),
                           ("nucleic", "nucleic and name P", 0)):
        resids, fluct = rmsf_by_residue(t, sel, off)
        if resids is None:
            print(f"  no atoms matched '{sel}', skipping {name} RMSF")
            continue

        pd.DataFrame({"residue": resids, "rmsf_A": fluct}).to_csv(
            os.path.join(args.out, f"{label}_rmsf_{name}.csv"), index=False)

        plt.figure(figsize=(7, 4))
        plt.plot(resids, fluct, marker="o", ms=3, lw=1)
        plt.xlabel("Residue")
        plt.ylabel("RMSF (Å)")
        plt.title(f"RMSF, {name} - {label}")
        plt.tight_layout()
        plt.savefig(os.path.join(args.out, f"{label}_rmsf_{name}.png"), dpi=200)
        plt.close()
        print(f"  {name} RMSF: {len(resids)} residues")

    print(f"wrote {args.out}/")


if __name__ == "__main__":
    main()
