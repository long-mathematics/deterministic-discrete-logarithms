"""Exact checks for the two-adic Smith spectrum of dense Cauchy tiles.

Run: python verify_cauchy_spectrum.py
Dependency: SymPy. The script emits JSON and does not write any files.
It checks a proved matrix identity, not the discrete-logarithm algorithm.
"""
from math import comb, factorial, lcm, prod
import json

import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form
from sympy.polys.domains import ZZ


def v2(nonzero_integer):
    n = abs(int(nonzero_integer))
    if n == 0:
        raise ValueError("v2 requires a nonzero integer")
    return (n & -n).bit_length() - 1


def check(t, k, size):
    assert t % 2 and k >= 1 and size >= 1
    h = 2 ** k
    C = sp.Matrix(size, size, lambda i, ell: sp.Rational(1, t + h * (i - ell)))
    L = sp.eye(size)
    U = sp.eye(size)
    pivots = []
    for j in range(size):
        for i in range(j + 1, size):
            L[i, j] = comb(i, j) * prod(
                sp.Rational(t + h * (j - s), t + h * (i - s))
                for s in range(j + 1)
            )
        for ell in range(j + 1, size):
            U[j, ell] = comb(ell, j) * prod(
                sp.Rational(t + h * (s - j), t + h * (s - ell))
                for s in range(j + 1)
            )
        pivots.append(sp.Rational(
            (-1) ** j * h ** (2 * j) * factorial(j) ** 2,
            t * prod(t ** 2 - h ** 2 * r ** 2 for r in range(1, j + 1)),
        ))
    assert C == L * sp.diag(*pivots) * U
    assert all(int(x.q) % 2 == 1 for x in list(L) + list(U))

    odd_denominator = lcm(*[
        abs(t + h * (i - ell))
        for i in range(size) for ell in range(size)
    ])
    assert odd_denominator % 2 == 1
    integral_C = sp.Matrix(size, size, lambda i, ell:
                           odd_denominator // (t + h * (i - ell)))
    determinant_valuation = v2(integral_C.det())
    # Remove irrelevant odd primary factors before computing Smith form.
    # Every two-adic invariant is at most v2(det), so adjoining 2**precision
    # times the identity leaves every two-primary invariant unchanged.
    # This avoids severe coefficient growth from the odd common denominator.
    precision = determinant_valuation + 1
    local_lattice = hermite_normal_form(
        sp.Matrix.hstack(integral_C, 2 ** precision * sp.eye(size)),
        D=2 ** determinant_valuation,
    )
    smith = smith_normal_form(local_lattice, domain=ZZ)
    actual = [v2(smith[j, j]) for j in range(size)]
    expected = [2 * k * j + 2 * v2(factorial(j)) for j in range(size)]
    digit_sum_formula = [2 * (k + 1) * j - 2 * j.bit_count()
                         for j in range(size)]
    assert actual == expected == digit_sum_formula
    assert [v2(x.p) - v2(x.q) for x in pivots] == expected
    assert determinant_valuation == sum(expected)
    return {
        "t": t,
        "k": k,
        "size": size,
        "ldu_identity": True,
        "smith_valuations": actual,
        "expected_valuations": expected,
        "determinant_valuation": determinant_valuation,
    }


if __name__ == "__main__":
    results = [check(t, k, size)
               for t in (1, 3, 7)
               for k in (1, 2)
               for size in (2, 3, 4, 6, 8, 12)]
    print(json.dumps(results, indent=2))
