#!/usr/bin/env python3
"""Print NAMD cell vectors from the box line of an AMBER .inpcrd file.

NAMD does not read the periodic cell out of an inpcrd, so it has to be stated
in the configuration. This emits the lines to include.

    python3 box_from_inpcrd.py system.inpcrd > cell.namd

Handles both rectangular and truncated-octahedral boxes.
"""

import math
import sys


def main(path: str) -> None:
    with open(path) as f:
        lines = f.read().splitlines()

    # Last line holds: x y z alpha beta gamma
    fields = lines[-1].split()
    if len(fields) < 6:
        sys.exit(f"{path}: last line is not a box record: {lines[-1]!r}")

    a, b, c, alpha, beta, gamma = (float(v) for v in fields[:6])

    ar, br, gr = map(math.radians, (alpha, beta, gamma))

    # General triclinic -> Cartesian basis vectors.
    va = (a, 0.0, 0.0)
    vb = (b * math.cos(gr), b * math.sin(gr), 0.0)
    cx = c * math.cos(br)
    cy = c * (math.cos(ar) - math.cos(br) * math.cos(gr)) / math.sin(gr)
    cz = math.sqrt(max(c * c - cx * cx - cy * cy, 0.0))
    vc = (cx, cy, cz)

    def fmt(v):
        return "  ".join(f"{x:12.6f}" for x in v)

    print(f"# generated from {path}")
    print(f"# box: a={a:.3f} b={b:.3f} c={c:.3f} "
          f"alpha={alpha:.3f} beta={beta:.3f} gamma={gamma:.3f}")
    print(f"cellBasisVector1   {fmt(va)}")
    print(f"cellBasisVector2   {fmt(vb)}")
    print(f"cellBasisVector3   {fmt(vc)}")
    print("cellOrigin         0.0  0.0  0.0")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
