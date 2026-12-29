# hiv-tat-tar-md

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25509585.svg)](https://doi.org/10.5281/zenodo.25509585)

Structures, simulation inputs, and analysis code for HIV-1 and HIV-2 Tat-TAR
complexes and their truncated constructs.

## Layout

| Path | |
|---|---|
| `structures/experimental/` | PDB entries 1ANR, 6CYT, 6MCE |
| `structures/predicted/` | AlphaFold 3 models, one directory per construct |
| `structures/constructs.csv` | Sequences, lengths, confidence scores |
| `simulation/prep/` | Structure conversion and tleap |
| `simulation/namd/` | NAMD configurations |
| `simulation/smd/` | Steered MD driver |
| `analysis/` | RMSD/RMSF, PCA, MMPBSA, Jarzynski |
| `figure-data/` | Values behind the published figures |

## Usage

```bash
cd simulation/prep && ./prep_system.sh hiv-1-tat-tar-1 15
cd ../namd && namd3 min.namd && namd3 equil.namd && namd3 prod.namd

pip install -r analysis/requirements.txt
python3 analysis/rmsd_rmsf.py --top system.prmtop --traj prod.dcd
```

## DOIs

| | |
|---|---|
| Paper | [10.26434/chemrxiv.15014929/v1](https://doi.org/10.26434/chemrxiv.15014929/v1) |
| Repository archive | [10.5281/zenodo.25509585](https://doi.org/10.5281/zenodo.25509585) |
| Trajectories | [10.5281/zenodo.25508386](https://doi.org/10.5281/zenodo.25508386) |

The trajectory deposit holds one unbiased and one steered run. The rest are
available from the author on request.

## License

MIT for code and documentation, see [LICENSE](LICENSE). Predicted structures
are AlphaFold Server Output under separate non-commercial terms, given in
[LICENSE](LICENSE) and in full at
[`structures/predicted/terms_of_use.md`](structures/predicted/terms_of_use.md).

## Citing

See [CITATION.cff](CITATION.cff).
