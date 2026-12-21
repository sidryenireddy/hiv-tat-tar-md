# Simulation inputs

AmberTools23 for parameterization, NAMD3 for dynamics.

These files implement the protocol as described in the manuscript Methods
section. The production runs were carried out separately on cluster hardware;
where the Methods do not pin a parameter down, a conventional value is used
here and noted in the comments.

## Layout

| Path | |
|---|---|
| `prep/cif_to_pdb.py` | AlphaFold mmCIF to PDB |
| `prep/tleap.in.template` | Solvation and parameterization |
| `prep/prep_system.sh` | Runs both for one construct |
| `prep/box_from_inpcrd.py` | Periodic cell for NAMD |
| `prep/make_smd_selections.py` | Fixed and pulled atom selections |
| `namd/common.namd` | Shared settings |
| `namd/min.namd` | Minimization |
| `namd/equil.namd` | Equilibration |
| `namd/prod.namd` | 100 ns production |
| `namd/smd.namd` | Steered MD |
| `smd/randomize_pull_direction.py` | Random unit vectors |
| `smd/run_replicates.sh` | Replicate driver |

## Protocol

| | |
|---|---|
| Force fields | `leaprc.RNA.OL3`, `leaprc.protein.ff19SB` |
| Water | TIP3P, 15 or 30 A padding |
| Counterions | Na+ to neutrality |
| Temperature | 310 K |
| Boundaries | Periodic, PME |
| Minimization | 10,000 steps |
| Equilibration | 10,000 steps, or 100,000 before SMD |
| Production | 100 ns |
| SMD | 0.00005 A/timestep, 3,000,000 steps, 10 replicates |

## Running

```bash
cd prep && ./prep_system.sh hiv-1-tat-tar-1 15
python3 make_smd_selections.py build/hiv-1-tat-tar-1/hiv-1-tat-tar-1.pdb \
                               build/hiv-1-tat-tar-1

cd ../namd && namd3 min.namd && namd3 equil.namd && namd3 prod.namd

cd ../smd && ./run_replicates.sh hiv-1-tat-tar-1 10 0
```

`SYSTEM` in the NAMD configurations is replaced with the construct name.
`run_replicates.sh` does this for the SMD runs.
