"""Verify short-shift presentations and Neumann compression on seven finite groups.

Run: python verify_presentations.py
Dependency: SymPy (python -m pip install sympy).

Purpose: exact finite sanity checks accompanying the mathematical presentation and
compression proofs. The tests do not establish the general theorems. All integer
Hermite/Smith computations are exact. The script writes its full results as JSON
to standard output and does not write or modify any files.
"""
from math import gcd, prod
import json
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form
from sympy.polys.domains import ZZ


def compositions(total, parts):
    if parts == 1:
        yield (total,)
    else:
        for first in range(total + 1):
            for tail in compositions(total - first, parts - 1):
                yield (first,) + tail


def diagonal_snf(A):
    S = smith_normal_form(A, domain=ZZ)
    return [abs(int(S[i, i])) for i in range(min(S.shape))]


def check(moduli):
    rank = len(moduli)
    M = prod(moduli)
    generators = [(0,) * rank] + [tuple(int(i == j) for i in range(rank))
                                  for j in range(rank)]
    N = len(generators)
    w = sum(q - 1 for q in moduli)
    a = w + 1
    D = list(compositions(w, N))

    def value(v):
        return tuple(sum(v[j] * generators[j][k] for j in range(N)) % moduli[k]
                     for k in range(rank))

    fibers = {}
    for u in D:
        fibers.setdefault(value(u), []).append(u)
    assert len(fibers) == M
    relations = []
    for j, A in enumerate(generators):
        for u in D:
            g = value(u)
            target = tuple((g[k] + A[k]) % moduli[k] for k in range(rank))
            for v in fibers[target]:
                relations.append(sp.Matrix([v[k] - u[k] - int(k == j) for k in range(N)]))
    R = sp.Matrix.hstack(*relations)
    Hfull = hermite_normal_form(R)
    index = abs(int(Hfull.det()))
    assert index == M
    quotient = diagonal_snf(Hfull)
    expected = [1] + list(moduli)
    assert quotient == expected, (moduli, quotient, expected)

    mult_columns = []
    for A in generators:
        target = tuple(a * A[k] % moduli[k] for k in range(rank))
        mult_columns.append(sp.Matrix(fibers[target][0]))
    Dmult = sp.Matrix.hstack(*mult_columns)
    H = a * sp.eye(N) - Dmult
    determinant = int(H.det())
    assert 0 < determinant <= a ** N
    assert determinant <= a ** N - (a - 1) ** N
    smith_h = diagonal_snf(H)
    L = hermite_normal_form(sp.Matrix.hstack(M * sp.eye(N), H))
    initial_index = abs(int(L.det()))
    assert initial_index == prod(gcd(s, M) for s in smith_h)
    assert initial_index <= determinant
    assert initial_index % M == 0
    previous = initial_index
    cuts = 0
    for r in relations:
        new_L = hermite_normal_form(sp.Matrix.hstack(L, r))
        new_index = abs(int(new_L.det()))
        assert previous % new_index == 0
        if new_index < previous:
            cuts += 1
            assert previous >= 2 * new_index
        L, previous = new_L, new_index
    assert previous == M
    assert cuts <= (initial_index // M).bit_length() - 1
    return dict(group=moduli, order=M, coordinates=N, tuple_length=w,
                tuple_count=len(D), relation_count=len(relations),
                presentation_snf=quotient, determinant=determinant,
                determinant_upper_bound=a ** N, initial_index=initial_index,
                sharp_determinant_upper_bound=a ** N - (a - 1) ** N,
                exact_smith_kernel_size=prod(gcd(s, M) for s in smith_h),
                strict_cuts=cuts, final_index=previous)


if __name__ == '__main__':
    groups = [(2, 2), (2, 4), (3, 3), (2, 2, 2), (4, 4), (2, 6), (3, 6)]
    results = [check(G) for G in groups]
    print(json.dumps(results, indent=2))
