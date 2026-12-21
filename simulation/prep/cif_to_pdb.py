#!/usr/bin/env python3
"""Convert an AlphaFold 3 model to a PDB tleap can read.

AlphaFold Server returns mmCIF. tleap wants PDB, with RNA residues named
G/A/C/U and the protein and RNA split into separate chains. This script does
that conversion and nothing else: it does not change coordinates.

    python3 cif_to_pdb.py input.cif output.pdb

Requires: gemmi  (pip install gemmi)
"""

import sys

try:
    import gemmi
except ImportError:
    sys.exit("gemmi is required: pip install gemmi")


def convert(cif_path: str, pdb_path: str) -> None:
    st = gemmi.read_structure(cif_path)
    st.setup_entities()

    # AlphaFold writes a single model; keep the first.
    while len(st) > 1:
        del st[1]

    # tleap expects the one-letter RNA residue names from leaprc.RNA.OL3.
    rna_map = {"G": "G", "A": "A", "C": "C", "U": "U"}
    for model in st:
        for chain in model:
            for res in chain:
                name = res.name.strip()
                if name in rna_map:
                    res.name = rna_map[name]

    st.remove_alternative_conformations()
    st.remove_hydrogens()
    st.write_pdb(pdb_path)

    n_chains = sum(len(m) for m in st)
    print(f"wrote {pdb_path}  ({n_chains} chain(s))")
    for model in st:
        for chain in model:
            kinds = {r.name for r in chain}
            kind = "RNA" if kinds <= set("GACU") else "protein"
            print(f"  chain {chain.name}: {len(chain):4d} residues  [{kind}]")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    convert(sys.argv[1], sys.argv[2])
