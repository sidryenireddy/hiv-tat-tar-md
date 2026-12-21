# Analysis

These implement the analyses as described in the manuscript Methods section.
The published figures were produced separately; frame strides, atom selections
and other choices the Methods do not pin down are noted in the comments.

## Layout

| Path | |
|---|---|
| `rmsd_rmsf.py` | RMSD traces and per-residue RMSF |
| `pca_kmeans.py` | PCA, k-means substates, centroid structures |
| `jarzynski.py` | Work curves and PMF from SMD logs |
| `mmpbsa/mmpbsa.in` | MMPBSA settings |
| `mmpbsa/run_mmpbsa.sh` | Topology splitting and MMPBSA run |
| `requirements.txt` | Python dependencies |

Each script writes a CSV alongside every plot.

## Install

```bash
pip install -r requirements.txt
```

MMPBSA also needs AmberTools23 on `PATH`.

## Usage

```bash
python3 rmsd_rmsf.py  --top system.prmtop --traj prod.dcd --label hiv-1-tat-tar-1
python3 pca_kmeans.py --top system.prmtop --traj prod.dcd --k 3
python3 jarzynski.py  --logs ../simulation/smd/runs/hiv-1-tat-tar-1/smd-*.log
cd mmpbsa && ./run_mmpbsa.sh hiv-1-tat-tar-1 /path/to/prod.dcd 29
```

Two trajectories in one PC space:

```bash
python3 pca_kmeans.py --top a.prmtop --traj a.dcd \
                      --top2 b.prmtop --traj2 b.dcd
```

`jarzynski.py` reports both the exponential average and the second-order
cumulant estimate, and warns when the work spread is too wide for the former
to be converged.

Tat residue numbering is offset by three, see `../structures/README.md`.
`rmsd_rmsf.py --offset 3` corrects it.
