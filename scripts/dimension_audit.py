from __future__ import annotations

import argparse
from math import comb


def double_excitation_dimension(m: int) -> int:
    virtual_orbitals = m - 2
    return comb(2 * virtual_orbitals + 1, 2)


def quadruple_excitation_dimension(m: int) -> int:
    return comb(m - 1, 3) * comb(m - 1, 2) // (m - 1)


def boundary_dimension_lower_bound(m: int) -> int:
    pure_index_dimension = comb(m - 1, 2)
    return pure_index_dimension + quadruple_excitation_dimension(m) - 1


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Reproduce the spin-adapted CCD dimension and boundary table."
    )
    parser.add_argument("--first", type=int, default=4)
    parser.add_argument("--last", type=int, default=7)
    args = parser.parse_args()

    if args.first < 4 or args.last < args.first:
        parser.error("require 4 <= --first <= --last")

    print("m,D,s,boundary_lower_bound,boundary_minus_D")
    for m in range(args.first, args.last + 1):
        doubles = double_excitation_dimension(m)
        quadruples = quadruple_excitation_dimension(m)
        boundary = boundary_dimension_lower_bound(m)
        print(f"{m},{doubles},{quadruples},{boundary},{boundary - doubles}")


if __name__ == "__main__":
    main()
