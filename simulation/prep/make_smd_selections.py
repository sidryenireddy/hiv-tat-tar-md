#!/usr/bin/env python3
"""Write the fixed-atom and SMD reference PDBs that NAMD needs for pulling.

NAMD reads which atoms are restrained from column values in a reference PDB:
  - fixedAtomsFile / fixedAtomsCol B : beta = 1.0 marks a fixed atom
  - SMDFile        / (occupancy)     : occupancy = 1.0 marks an SMD atom

The convention used here, which the Methods do not state:
  RNA phosphate backbone P atoms are held fixed (the receptor)
  protein CA atoms are the pulled group (the ligand)

Edit the predicates in main() to pull or fix a different selection. The choice
affects the resulting PMF.

    python3 make_smd_selections.py solvated.pdb outdir/
"""

import os
import sys

RNA_RESIDUES = {"G", "A", "C", "U", "G5", "G3", "A5", "A3",
                "C5", "C3", "U5", "U3", "RG", "RA", "RC", "RU"}
SOLVENT = {"WAT", "HOH", "Na+", "NA", "Cl-", "CL"}


def classify(resname: str) -> str:
    r = resname.strip()
    if r in SOLVENT:
        return "solvent"
    if r in RNA_RESIDUES:
        return "rna"
    return "protein"


def rewrite(src_lines, outpath, column, predicate):
    """Write a PDB with `column` set to 1.00 where predicate(line) is true."""
    n = 0
    with open(outpath, "w") as out:
        for line in src_lines:
            if not line.startswith(("ATOM", "HETATM")):
                out.write(line)
                continue
            hit = predicate(line)
            value = "  1.00" if hit else "  0.00"
            n += hit
            if column == "B":
                line = line[:60] + value + line[66:]
            else:  # occupancy
                line = line[:54] + value + line[60:]
            out.write(line)
        out.write("END\n")
    return n


def main(pdb: str, outdir: str) -> None:
    with open(pdb) as f:
        lines = [l for l in f if not l.startswith("END")]

    def is_fixed(line):
        return (classify(line[17:20]) == "rna"
                and line[12:16].strip() == "P")

    def is_pulled(line):
        return (classify(line[17:20]) == "protein"
                and line[12:16].strip() == "CA")

    os.makedirs(outdir, exist_ok=True)
    fixed_path = os.path.join(outdir, "fixed.pdb")
    smd_path = os.path.join(outdir, "smd_ref.pdb")

    n_fixed = rewrite(lines, fixed_path, "B", is_fixed)
    n_pulled = rewrite(lines, smd_path, "O", is_pulled)

    print(f"{fixed_path}: {n_fixed} fixed atoms (RNA P)")
    print(f"{smd_path}: {n_pulled} SMD atoms (protein CA)")

    if n_fixed == 0 or n_pulled == 0:
        sys.exit("ERROR: empty selection -- check residue naming in the PDB")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
