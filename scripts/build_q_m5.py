from __future__ import annotations

from itertools import combinations_with_replacement, permutations

import sympy as sp


def weak_compositions(total: int, parts: int) -> list[tuple[int, ...]]:
    if parts == 1:
        return [(total,)]
    compositions = []
    for first in range(total + 1):
        for rest in weak_compositions(total - first, parts - 1):
            compositions.append((first, *rest))
    return compositions


def monomial(variables: tuple[sp.Symbol, ...], exponents: tuple[int, ...]) -> sp.Expr:
    return sp.prod(variable**exponent for variable, exponent in zip(variables, exponents))


def is_standard(exponents: tuple[int, ...], leading_monomials: list[tuple[int, ...]]) -> bool:
    return all(
        not all(divisor <= exponent for divisor, exponent in zip(leading, exponents))
        for leading in leading_monomials
    )


def main() -> None:
    virtual_orbitals = 3
    variables = tuple(
        sp.symbols(" ".join(f"x_{occupied}_{virtual}" for occupied in range(2)
                            for virtual in range(virtual_orbitals)))
    )

    relations = []
    for occupied_indices in combinations_with_replacement(range(2), 3):
        for virtual_indices in combinations_with_replacement(range(virtual_orbitals), 3):
            relation = 0
            for permuted_virtuals in permutations(virtual_indices):
                relation += sp.prod(
                    variables[virtual_orbitals * occupied + virtual]
                    for occupied, virtual in zip(occupied_indices, permuted_virtuals)
                )
            relations.append(relation)

    groebner = sp.groebner(relations, *variables, order="lex")
    leading_monomials = [
        polynomial.monoms()[0]
        for polynomial in groebner.polys
    ]

    standard_by_degree = {
        degree: [
            exponent
            for exponent in weak_compositions(degree, len(variables))
            if is_standard(exponent, leading_monomials)
        ]
        for degree in range(5)
    }
    graded_counts = [len(standard_by_degree[degree]) for degree in range(5)]
    if graded_counts != [1, 6, 21, 16, 6]:
        raise RuntimeError(
            "unexpected graded dimensions: "
            f"relations={len(relations)}, Groebner basis={len(groebner.polys)}, "
            f"leading monomials={len(leading_monomials)}, graded={graded_counts}"
        )

    degree_two_exponents = standard_by_degree[2]
    degree_four_exponents = standard_by_degree[4]
    degree_four_index = {exponent: index for index, exponent in enumerate(degree_four_exponents)}
    products: list[tuple[int, int, tuple[int, ...]]] = []
    for left_index, left in enumerate(degree_two_exponents):
        for right_index in range(left_index, len(degree_two_exponents)):
            right = degree_two_exponents[right_index]
            products.append(
                (left_index, right_index, tuple(a + b for a, b in zip(left, right)))
            )

    print("basis," + ",".join(f"x{i}" for i in range(len(variables))))
    for degree, count in enumerate(graded_counts):
        print(f"H,{degree},{count}")
    for index, exponents in enumerate(degree_four_exponents):
        print("B," + str(index) + "," + ",".join(map(str, exponents)))

    for left, right, exponents in products:
        product = monomial(variables, exponents)
        remainder = groebner.reduce(product)[1]
        polynomial = sp.Poly(remainder, *variables)
        for term_exponents, coefficient in polynomial.terms():
            if coefficient == 0:
                continue
            basis_index = degree_four_index.get(term_exponents)
            if basis_index is None:
                raise RuntimeError(f"remainder contains a nonstandard term: {term_exponents}")
            if left != right:
                coefficient *= 2
            print(f"Q,{basis_index},{left},{right},{coefficient}")


if __name__ == "__main__":
    main()
