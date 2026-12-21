#!/usr/bin/env python3
"""PCA and k-means clustering of a trajectory, with centroid structures.

The analysis shown in Figures 5 and 6 of the manuscript.

    # one trajectory
    python3 pca_kmeans.py --top system.prmtop --traj prod.dcd --out fig6/

    # two trajectories in a shared PC space (Figure 5b: predicted vs 1ANR)
    python3 pca_kmeans.py --top a.prmtop --traj a.dcd \
                          --top2 b.prmtop --traj2 b.dcd --out fig5/

Following the Methods: PCA via MDTraj, scikit-learn and Matplotlib, with k = 3
clusters giving the conformational substates CS1-CS3. PCA runs on heavy-atom
Cartesian coordinates after superposition, no frame is discarded, and k-means
uses 10 restarts.

Writes the projection as CSV and each cluster centroid as a PDB, so the
substate structures in the figures can be regenerated.
"""

import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mdtraj as md
import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA


def load(top: str, traj: str, stride: int, selection: str) -> md.Trajectory:
    t = md.load(traj, top=top, stride=stride)
    idx = t.topology.select(selection)
    if len(idx) == 0:
        raise SystemExit(f"selection matched no atoms: {selection!r}")
    t = t.atom_slice(idx)
    t.superpose(t, frame=0)                     # align before PCA
    return t


def flatten(t: md.Trajectory) -> np.ndarray:
    return t.xyz.reshape(t.n_frames, -1)


def scree(pca: PCA, out: str) -> None:
    ev = pca.explained_variance_ratio_[:20]
    plt.figure(figsize=(6, 4))
    plt.plot(range(1, len(ev) + 1), ev, "o--", label="Explained Variance")
    plt.plot(range(1, len(ev) + 1), np.cumsum(ev), "o--",
             label="Cumulative Explained Variance")
    plt.xlabel("Number of Components")
    plt.ylabel("Variance Explained")
    plt.title("Explained Variances and Cumulative Explained Variances")
    plt.legend()
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(out, "scree.png"), dpi=200)
    plt.close()


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--top", required=True)
    p.add_argument("--traj", required=True)
    p.add_argument("--top2", help="second system, projected into the same space")
    p.add_argument("--traj2")
    p.add_argument("--out", default="pca")
    p.add_argument("--stride", type=int, default=1)
    p.add_argument("--k", type=int, default=3, help="3 substates")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--selection", default="not water and not element H "
                                          "and not resname Na+ Cl- NA CL",
                   help="solute heavy atoms")
    p.add_argument("--label", default="system")
    p.add_argument("--label2", default="reference")
    args = p.parse_args()

    os.makedirs(args.out, exist_ok=True)

    t = load(args.top, args.traj, args.stride, args.selection)
    X = flatten(t)
    print(f"{args.label}: {t.n_frames} frames x {X.shape[1]} coordinates")

    pca = PCA(n_components=min(20, X.shape[0], X.shape[1]), random_state=args.seed)
    Y = pca.fit_transform(X)
    scree(pca, args.out)

    pc1, pc2 = pca.explained_variance_ratio_[:2] * 100

    # ---- k-means substates ---------------------------------------------
    km = KMeans(n_clusters=args.k, n_init=10, random_state=args.seed)
    labels = km.fit_predict(Y[:, :2])

    df = pd.DataFrame({"frame": np.arange(t.n_frames) * args.stride,
                       "PC1": Y[:, 0], "PC2": Y[:, 1], "substate": labels + 1})
    df.to_csv(os.path.join(args.out, f"{args.label}_projection.csv"), index=False)

    # Centroid = the real frame nearest each cluster centre.
    for c in range(args.k):
        members = np.where(labels == c)[0]
        d = np.linalg.norm(Y[members, :2] - km.cluster_centers_[c], axis=1)
        frame = members[int(np.argmin(d))]
        t[frame].save_pdb(os.path.join(args.out, f"{args.label}_CS{c+1}.pdb"))
        print(f"  CS{c+1}: {len(members):6d} frames, centroid frame {frame}")

    plt.figure(figsize=(6, 5))
    for c in range(args.k):
        m = labels == c
        plt.scatter(Y[m, 0], Y[m, 1], s=4, marker="x", label=f"CS{c+1}")
    plt.scatter(km.cluster_centers_[:, 0], km.cluster_centers_[:, 1],
                c="red", s=40, zorder=5)
    plt.xlabel(f"PC1 ({pc1:.1f}%)")
    plt.ylabel(f"PC2 ({pc2:.1f}%)")
    plt.title(args.label)
    plt.legend(title="Substate", markerscale=3)
    plt.tight_layout()
    plt.savefig(os.path.join(args.out, f"{args.label}_pca.png"), dpi=200)
    plt.close()

    # ---- optional second system in the same space ----------------------
    if args.traj2:
        t2 = load(args.top2 or args.top, args.traj2, args.stride, args.selection)
        X2 = flatten(t2)
        if X2.shape[1] != X.shape[1]:
            raise SystemExit(
                f"atom counts differ ({X.shape[1]} vs {X2.shape[1]}); the two "
                "systems must share a selection to occupy one PC space")
        Y2 = pca.transform(X2)

        pd.DataFrame({"frame": np.arange(t2.n_frames) * args.stride,
                      "PC1": Y2[:, 0], "PC2": Y2[:, 1]}).to_csv(
            os.path.join(args.out, f"{args.label2}_projection.csv"), index=False)

        plt.figure(figsize=(6, 5))
        plt.scatter(Y[:, 0], Y[:, 1], s=3, alpha=0.5, label=args.label)
        plt.scatter(Y2[:, 0], Y2[:, 1], s=3, alpha=0.5, label=args.label2)
        plt.xlabel(f"PC1 ({pc1:.1f}%)")
        plt.ylabel(f"PC2 ({pc2:.1f}%)")
        plt.title(f"{args.label} vs {args.label2}")
        plt.legend(markerscale=4)
        plt.tight_layout()
        plt.savefig(os.path.join(args.out, "overlay_pca.png"), dpi=200)
        plt.close()
        print(f"{args.label2}: {t2.n_frames} frames projected into the same space")

    print(f"wrote {args.out}/")


if __name__ == "__main__":
    main()
