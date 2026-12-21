#!/usr/bin/env python3
"""Generate random unit vectors for SMD pulling directions.

The Methods state that pulling directions were randomized. This draws them
uniformly over the sphere, which is the unbiased choice.

    python3 randomize_pull_direction.py --n 10 --seed 0

Prints one "x y z" per line. Pass --seed to make a set reproducible, and
record the seed alongside the runs it produced.

Sampling the full sphere means some directions drive the ligand through the
RNA rather than away from it. Restricting the sample to directions pointing
away from the receptor narrows the work distribution and changes the
Jarzynski estimate.
"""

import argparse
import math
import random


def uniform_sphere(rng: random.Random):
    """A unit vector uniform on the sphere (Marsaglia's method)."""
    while True:
        x1 = rng.uniform(-1.0, 1.0)
        x2 = rng.uniform(-1.0, 1.0)
        s = x1 * x1 + x2 * x2
        if s < 1.0:
            break
    f = 2.0 * math.sqrt(1.0 - s)
    return (x1 * f, x2 * f, 1.0 - 2.0 * s)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", type=int, default=10,
                   help="number of directions (paper: 10 replicates)")
    p.add_argument("--seed", type=int, default=None,
                   help="RNG seed; set one for reproducibility")
    args = p.parse_args()

    rng = random.Random(args.seed)
    for _ in range(args.n):
        x, y, z = uniform_sphere(rng)
        print(f"{x: .8f} {y: .8f} {z: .8f}")


if __name__ == "__main__":
    main()
