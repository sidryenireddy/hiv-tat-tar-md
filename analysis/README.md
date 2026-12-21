# Analysis

Scripts for the trajectory analysis described in the manuscript: RMSD and RMSF,
principal component analysis with k-means substates, MMPBSA binding free
energies, and free energies from steered MD via Jarzynski's equality.

> These implement the analyses as described in the Methods section. The
> published figures were produced separately; frame strides, atom selections
> and other choices the Methods do not pin down are noted in the comments.

| Script | Produces | Corresponding figure |
|---|---|---|
| `rmsd_rmsf.py` | RMSD traces, per-residue RMSF | 7 |
| `pca_kmeans.py` | PCA projections, k-means substates, centroid structures | 5, 6 |
| `jarzynski.py` | Work curves and PMF from SMD logs | 8 |
| `mmpbsa/` | Binding free energies and entropies | 8 table |

The figure column says which analysis each script corresponds to, not that
running it will regenerate that panel. Output depends on the trajectory, the
frame stride and the atom selection, so plots will differ in appearance from
the published figures.

Each script writes a CSV alongside every plot, so the numbers behind each
analysis are recorded rather than living only in an image.

## Install

```bash
pip install -r requirements.txt
```

MMPBSA additionally needs AmberTools23 on `PATH`.

## Usage

```bash
python3 rmsd_rmsf.py  --top system.prmtop --traj prod.dcd --label hiv-1-tat-tar-1
python3 pca_kmeans.py --top system.prmtop --traj prod.dcd --k 3
python3 jarzynski.py  --logs ../simulation/smd/runs/hiv-1-tat-tar-1/smd-*.log
cd mmpbsa && ./run_mmpbsa.sh hiv-1-tat-tar-1 /path/to/prod.dcd 29
```

To put two trajectories in one PC space, as in Figure 5b where the predicted
TAR-1 is compared against 1ANR:

```bash
python3 pca_kmeans.py --top a.prmtop --traj a.dcd \
                      --top2 b.prmtop --traj2 b.dcd \
                      --label predicted --label2 1ANR
```

## Jarzynski estimates

`jarzynski.py` reports two free energies. The exponential average is the
equality itself; the second-order cumulant expansion is the more stable
estimator when the work distribution is wide relative to kT, which it will be
at a pulling velocity of 25 Å/ns with ten replicates. The script prints a
warning when the spread is large enough that the exponential average is
carried by a single low-work trajectory. This is worth checking against the
SMD free energies reported in Figure 8, which do not track the MMPBSA
ordering.

## Tat residue numbering

The AlphaFold jobs in `structures/predicted/` were submitted with a 60-residue
Tat chain beginning `ACE...`. In 6CYT, the source structure, `ACE` is an acetyl
capping group rather than three amino acids, so the predicted models carry
three extra N-terminal residues ahead of Tat's actual `MEP...` start.

This is identical across every system, so comparisons between constructs are
unaffected. It does shift absolute values and residue numbering. `rmsd_rmsf.py`
takes `--offset 3` to renumber the protein to match the canonical sequence.
