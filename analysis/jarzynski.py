#!/usr/bin/env python3
"""Work curves and a PMF from a set of NAMD SMD logs, via Jarzynski's equality.

The analysis shown in the PMF panels of Figure 8.

    python3 jarzynski.py --logs runs/hiv-1-tat-tar-1/smd-*.log --out fig8/

Work is accumulated along each pulling trajectory as

    W(t) = integral F . v dt  ~  sum (F_i . dir) * v * dt

using the force NAMD reports on the SMD group. The free energy follows from

    exp(-b dF) = < exp(-b W) >

The exponential average is dominated by the lowest-work trajectories, so with
only 10 replicates it is badly biased. The second-order cumulant expansion

    dF ~ <W> - b/2 * var(W)

is reported alongside it, and is the more trustworthy of the two at this
sample size. Both are written out.

Pulling parameters follow the Methods: 10 replicates at 0.00005 A/timestep and
310 K. At a 2 fs timestep that is a velocity of 0.025 A/ps.
"""

import argparse
import glob
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

KB_KCAL = 0.0019872041   # kcal/(mol K)


def read_smd_log(path: str):
    """Pull the SMD records out of a NAMD log.

    NAMD writes:  SMD <ts> <x> <y> <z> <fx> <fy> <fz>
    with the current centre of the SMD group and the force on it.
    """
    ts, pos, force = [], [], []
    with open(path) as f:
        for line in f:
            if not line.startswith("SMD"):
                continue
            parts = line.split()
            if len(parts) < 8:
                continue
            ts.append(int(parts[1]))
            pos.append([float(v) for v in parts[2:5]])
            force.append([float(v) for v in parts[5:8]])
    if not ts:
        raise SystemExit(f"{path}: no SMD records found")
    return np.array(ts), np.array(pos), np.array(force)


def work_curve(path: str, velocity: float, timestep_fs: float):
    """Cumulative work against pulled distance, for one replicate."""
    ts, pos, force = read_smd_log(path)

    # Direction of travel, from the displacement of the SMD centre.
    disp = pos[-1] - pos[0]
    norm = np.linalg.norm(disp)
    if norm == 0:
        raise SystemExit(f"{path}: SMD group did not move")
    direction = disp / norm

    f_along = force @ direction              # kcal/mol/A
    dsteps = np.diff(ts, prepend=ts[0])
    dx = velocity * dsteps                   # A moved between records

    work = np.cumsum(f_along * dx)           # kcal/mol
    distance = velocity * (ts - ts[0])       # A

    return distance, work


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--logs", nargs="+", required=True,
                   help="NAMD SMD logs, one per replicate")
    p.add_argument("--out", default="jarzynski")
    p.add_argument("--temp", type=float, default=310.0, help="K")
    p.add_argument("--velocity", type=float, default=0.00005,
                   help="A per timestep")
    p.add_argument("--timestep", type=float, default=2.0,
                   help="fs")
    p.add_argument("--label", default="system")
    args = p.parse_args()

    paths = []
    for pattern in args.logs:
        paths.extend(sorted(glob.glob(pattern)) or [pattern])
    os.makedirs(args.out, exist_ok=True)

    curves = []
    for path in paths:
        d, w = work_curve(path, args.velocity, args.timestep)
        curves.append((d, w))
        print(f"{os.path.basename(path)}: {len(d)} records, "
              f"final W = {w[-1]:.1f} kcal/mol over {d[-1]:.1f} A")

    if len(curves) < 2:
        raise SystemExit("need at least two replicates for a free energy")

    # Interpolate every replicate onto a shared distance grid.
    dmax = min(d[-1] for d, _ in curves)
    grid = np.linspace(0.0, dmax, 500)
    W = np.vstack([np.interp(grid, d, w) for d, w in curves])

    beta = 1.0 / (KB_KCAL * args.temp)

    # Exponential average, shifted for numerical stability.
    wmin = W.min(axis=0)
    expo = wmin - np.log(np.mean(np.exp(-beta * (W - wmin)), axis=0)) / beta

    # Second-order cumulant expansion.
    cumulant = W.mean(axis=0) - 0.5 * beta * W.var(axis=0)

    pd.DataFrame({
        "distance_A": grid,
        "pmf_exponential_kcal": expo,
        "pmf_cumulant_kcal": cumulant,
        "mean_work_kcal": W.mean(axis=0),
        "sd_work_kcal": W.std(axis=0),
    }).to_csv(os.path.join(args.out, f"{args.label}_pmf.csv"), index=False)

    plt.figure(figsize=(6, 4.5))
    for d, w in curves:
        plt.plot(d, w, color="0.7", lw=0.8)
    plt.plot(grid, expo, color="blue", lw=2, label="PMF (exponential)")
    plt.plot(grid, cumulant, color="darkorange", lw=2, ls="--",
             label="PMF (2nd cumulant)")
    plt.xlabel("Distance (Å)")
    plt.ylabel("Binding Strength (kcal/mol)")
    plt.title(f"PMF and Work Curves For {args.label}")
    plt.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(args.out, f"{args.label}_pmf.png"), dpi=200)
    plt.close()

    print()
    print(f"replicates          : {len(curves)}")
    print(f"mean final work     : {W[:, -1].mean():10.2f} kcal/mol")
    print(f"spread (sd)         : {W[:, -1].std():10.2f} kcal/mol")
    print(f"dF, exponential     : {expo[-1]:10.2f} kcal/mol")
    print(f"dF, 2nd cumulant    : {cumulant[-1]:10.2f} kcal/mol")
    if W[:, -1].std() * beta > 2:
        print()
        print("WARNING: the work spread is much larger than kT, so the "
              "exponential average is dominated by the single lowest-work "
              "replicate and is not converged. Report the cumulant value, "
              "or run more replicates at a slower pulling velocity.")


if __name__ == "__main__":
    main()
