# hiv-tat-tar-md

Structures, simulation inputs, and analysis code for *Structural and Dynamical
Differences Between HIV-1 and HIV-2 Tat-TAR Complexes and Their Truncated Constructs*.

## Contents

| Path | |
|---|---|
| `structures/` | Experimental and AlphaFold 3 structures, with a construct table |
| `simulation/` | System preparation, NAMD configurations, SMD driver |
| `analysis/` | RMSD/RMSF, PCA and k-means, MMPBSA, Jarzynski |
| `figure-data/` | Numeric values behind the published figures |

## Start here

Sequences, lengths and confidence scores for all fourteen constructs are in
[`structures/constructs.csv`](structures/constructs.csv), described in
[`structures/README.md`](structures/README.md).

To build and run a system:

```bash
cd simulation/prep && ./prep_system.sh hiv-1-tat-tar-1 15
cd ../namd && namd3 min.namd && namd3 equil.namd && namd3 prod.namd
```

To analyse a trajectory:

```bash
pip install -r analysis/requirements.txt
python3 analysis/rmsd_rmsf.py --top system.prmtop --traj prod.dcd
```

Details in [`simulation/README.md`](simulation/README.md) and
[`analysis/README.md`](analysis/README.md).

## Citing

See [CITATION.cff](CITATION.cff).

## License

Different parts of this repository are under different terms.

**Code and documentation** (`simulation/`, `analysis/`, and this README) are
released under the MIT License in [LICENSE](LICENSE).

**Predicted structures** in `structures/predicted/` are AlphaFold Server Output
and are **not** covered by the MIT License. They are subject to the
[AlphaFold Server Output Terms of Use](https://alphafoldserver.com/output-terms),
reproduced in full at
[`structures/predicted/terms_of_use.md`](structures/predicted/terms_of_use.md).
Those terms permit non-commercial use only. In particular, you must not use
this Output or anything substantially derived from it:

1. On behalf of a commercial organization or in connection with any commercial
   activities, including research on behalf of a commercial organization, or in
   a manner granting a commercial organization any rights in the Output, in
   each case aside from indirectly via a scientific publication, open source
   release or to support journalism.
2. In connection with any automated system that predicts the binding or
   interaction of the protein with ligands or peptides, including but not
   limited to Glide or AutoDock.
3. To train machine learning models or related technology for biomolecular
   structure prediction similar to Google DeepMind's AlphaFold technology.
4. Without providing conspicuous notice that published or distributed Output or
   Derivatives are provided under and subject to those terms, and of any
   modifications made to the Output.
5. To misinform, misrepresent or mislead, including misrepresenting the origin
   of the Output or your relationship with Google.
6. To perform or facilitate dangerous, illegal or malicious activities.

The predicted structures here are unmodified AlphaFold Server Output; only the
file names have been changed to match the construct names used in the
manuscript.

**Experimental structures** in `structures/experimental/` were downloaded from
the RCSB PDB and are in the public domain.
