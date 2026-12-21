# Simulation inputs

Reference configurations for the system preparation, unbiased MD, and steered
MD described in the manuscript. Built around AmberTools23 for parameterization
and NAMD3 for dynamics.

> These files implement the protocol as described in the Methods section. The
> production runs were carried out separately on cluster hardware; where the
> Methods do not pin a parameter down, a conventional value is used here and
> noted in the comments.

## Protocol

| Stage | Setting |
|---|---|
| Force field, RNA | `leaprc.RNA.OL3` |
| Force field, protein | `leaprc.protein.ff19SB` |
| Water | TIP3P, 15 or 30 Å padding |
| Counterions | Na+ to neutrality |
| Temperature | 310 K |
| Boundaries | Periodic, PME electrostatics |
| Minimization | 10,000 steps |
| Equilibration | 10,000 steps before unbiased MD; 100,000 before SMD |
| Production | 100 ns per system |
| SMD velocity | 0.00005 Å/timestep |
| SMD length | 3,000,000 steps (6 ns) |
| SMD replicates | 10 per structure, directions randomized |

## Layout

```
prep/     structure conversion, tleap solvation and parameterization
namd/     minimization, equilibration, production, SMD configurations
smd/      pull-direction randomization and replicate driver
```

## Running

```bash
# build topology and coordinates for one construct
cd prep && ./prep_system.sh hiv-1-tat-tar-1 15

# generate the pulling selections
python3 make_smd_selections.py build/hiv-1-tat-tar-1/hiv-1-tat-tar-1.pdb \
                               build/hiv-1-tat-tar-1

# unbiased trajectory
cd ../namd && namd3 min.namd && namd3 equil.namd && namd3 prod.namd

# steered MD, 10 replicates
cd ../smd && ./run_replicates.sh hiv-1-tat-tar-1 10 0
```

`SYSTEM` in the NAMD configurations is substituted for the construct name;
`run_replicates.sh` does this automatically for the SMD runs.

## Two points to reconcile with the figures

1. **SMD pulling distance.** 3,000,000 steps at 0.00005 Å/timestep covers
   150 Å, which matches the truncated-construct panels in Figure 8b-d. The
   full-length panels in 8a extend to 200 Å, which corresponds to 4,000,000
   steps. `smd.namd` uses the 3,000,000 figure given in the text.

2. **RMSD time axis.** Figure 7a is labelled "Timestep (2 fs)" over a range of
   20,000. For a 100 ns trajectory that range is frame index at roughly 5 ps
   per frame, which is the output frequency set in `common.namd`.
