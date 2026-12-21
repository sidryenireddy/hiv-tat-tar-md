#!/usr/bin/env bash
# MMPBSA binding free energy for one Tat/TAR system.
#
#   ./run_mmpbsa.sh <construct-name> <trajectory> <n-rna-residues>
#
# Example, for the 29-nucleotide HIV-1 TAR:
#   ./run_mmpbsa.sh hiv-1-tat-tar-1 ../../simulation/.../prod.dcd 29
#
# TAR is the receptor and Tat the ligand, per the Methods. This assumes the
# RNA occupies residues 1..N with the protein following it; check the ordering
# in your prmtop before relying on the masks.
#
# NOTE ON THE LIGAND MASK: the AlphaFold jobs submitted a 60-residue Tat
# beginning ACE..., where ACE is an acetyl capping group read as three amino
# acids. Those three residues are part of the ligand here. See ../README.md.

set -euo pipefail

NAME="${1:?usage: run_mmpbsa.sh <name> <trajectory> <n-rna-residues>}"
TRAJ="${2:?missing trajectory}"
NRNA="${3:?missing RNA residue count}"

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BUILD="$HERE/../../simulation/prep/build/$NAME"
OUT="$HERE/results/$NAME"

SOLVATED="$BUILD/$NAME.prmtop"
[ -f "$SOLVATED" ] || { echo "no topology: $SOLVATED" >&2; exit 1; }

mkdir -p "$OUT"
cd "$OUT"

echo "==> stripping solvent and splitting receptor/ligand"
ante-MMPBSA.py \
    -p "$SOLVATED" \
    -c complex.prmtop \
    -r receptor.prmtop \
    -l ligand.prmtop \
    -s ':WAT,Na+,Cl-' \
    -m ":1-$NRNA" \
    --radii=mbondi2

echo "==> running MMPBSA.py"
MMPBSA.py -O \
    -i "$HERE/mmpbsa.in" \
    -o "$NAME-summary.dat" \
    -eo "$NAME-perframe.csv" \
    -sp "$SOLVATED" \
    -cp complex.prmtop \
    -rp receptor.prmtop \
    -lp ligand.prmtop \
    -y "$TRAJ"

echo
echo "results in $OUT:"
ls -1 "$OUT"
echo
echo "The per-frame CSV is the source data for the Figure 8 table;"
echo "keep it in the repo rather than only the screenshot."
