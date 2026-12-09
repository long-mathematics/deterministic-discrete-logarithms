"""Exact checks for a certified moment-lattice prepass.

Run with Python 3.10+ and SymPy 1.14.0:
    python verify_gram_prepass.py

The seven examples use composition-type universal decomposition families, not
native affine factor bases. These are finite algebraic checks, not asymptotic
benchmarks or evidence of a uniform success probability. Output is deterministic
JSON. The tensor-contraction algorithm is not implemented here.
"""
from collections import defaultdict
from math import gcd, prod
import json

import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form
from sympy.polys.domains import ZZ


def compositions(total, parts):
    if parts == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for tail in compositions(total - first, parts - 1):
            yield (first,) + tail


def smith_invariants(matrix):
    diagonal = smith_normal_form(matrix, domain=ZZ)
    return [abs(int(diagonal[i, i])) for i in range(min(diagonal.shape))]


def check_case(moduli, expected_indices):
    rank = len(moduli)
    order = prod(moduli)
    generators = [(0,) * rank] + [
        tuple(int(i == j) for i in range(rank)) for j in range(rank)
    ]
    n = len(generators)
    weight = sum(q - 1 for q in moduli)
    decompositions = list(compositions(weight, n))

    def value(vector):
        return tuple(
            sum(int(vector[j]) * generators[j][k] for j in range(n)) % moduli[k]
            for k in range(rank)
        )

    def assert_true_columns(matrix):
        for j in range(matrix.cols):
            assert value(matrix[:, j]) == (0,) * rank

    fibers = defaultdict(list)
    for u in decompositions:
        fibers[value(u)].append(u)
    assert len(fibers) == order

    annotated = []
    for shift, point in enumerate(generators):
        for u in decompositions:
            g = value(u)
            target = tuple((g[k] + point[k]) % moduli[k] for k in range(rank))
            for v in fibers[target]:
                relation = tuple(v[k] - u[k] - int(k == shift) for k in range(n))
                assert sum(relation) == -1
                assert sum(abs(t) for t in relation) <= 2 * weight + 1
                assert value(relation) == (0,) * rank
                annotated.append((shift, u, v, relation))

    relations = sp.Matrix.hstack(*(sp.Matrix(r) for _, _, _, r in annotated))
    full_lattice = hermite_normal_form(relations)
    assert int(full_lattice.det()) == order
    expected_smith = [1] + list(moduli)
    assert smith_invariants(full_lattice) == expected_smith

    multiplier = weight + 1
    decomposition_columns = []
    for point in generators:
        target = tuple(multiplier * point[k] % moduli[k] for k in range(rank))
        decomposition_columns.append(sp.Matrix(fibers[target][0]))
    compression = multiplier * sp.eye(n) - sp.Matrix.hstack(*decomposition_columns)
    assert_true_columns(compression)
    determinant = int(compression.det())
    assert 0 < determinant <= multiplier ** n - weight ** n

    lattice = hermite_normal_form(sp.Matrix.hstack(order * sp.eye(n), compression))
    initial_index = int(lattice.det())
    assert initial_index == prod(gcd(s, order) for s in smith_invariants(compression))
    assert initial_index % order == 0
    assert_true_columns(lattice)

    # A separate cheap normalization baseline, before adjoining any moments.
    # It uses the same first-in-fiber decomposition convention for w+2.
    second_columns = []
    for point in generators:
        target = tuple((multiplier + 1) * point[k] % moduli[k] for k in range(rank))
        second_columns.append(sp.Matrix(fibers[target][0]))
    second_compression = (multiplier + 1) * sp.eye(n) - sp.Matrix.hstack(*second_columns)
    assert_true_columns(second_compression)
    two_multiplier_lattice = hermite_normal_form(sp.Matrix.hstack(lattice, second_compression))
    two_multiplier_index = int(two_multiplier_lattice.det())
    expected_two_multiplier = {
        (2, 2): 4, (2, 4): 8, (3, 3): 9, (2, 2, 2): 32,
        (4, 4): 16, (2, 6): 12, (3, 6): 18,
    }
    assert two_multiplier_index == expected_two_multiplier[tuple(moduli)]

    def adjoin(current, matrix):
        assert_true_columns(matrix)
        following = hermite_normal_form(sp.Matrix.hstack(current, matrix))
        before, after = int(current.det()), int(following.det())
        assert before % after == 0
        assert after % order == 0
        if after < before:
            assert before >= 2 * after
        assert_true_columns(following)
        return following, after

    gram = relations * relations.T
    lattice, gram_index = adjoin(lattice, gram)

    relation_buckets = defaultdict(lambda: sp.zeros(n, n))
    input_buckets = defaultdict(lambda: sp.zeros(n, n))
    for shift, u, v, relation in annotated:
        outer = sp.Matrix(relation) * sp.Matrix(relation).T
        for coordinate, count in enumerate(relation):
            relation_buckets[(coordinate, count)] += outer
        input_buckets[("shift", shift)] += outer
        for coordinate, count in enumerate(u):
            input_buckets[("u", coordinate, count)] += outer
            input_buckets[("shift-u", shift, coordinate, count)] += outer
        for coordinate, count in enumerate(v):
            input_buckets[("v", coordinate, count)] += outer

    useful_relation_pins = []
    for key, matrix in sorted(relation_buckets.items()):
        before = int(lattice.det())
        lattice, after = adjoin(lattice, matrix)
        if after < before:
            useful_relation_pins.append({"coordinate": key[0], "value": key[1], "index": after})
    relation_partition_index = int(lattice.det())

    useful_input_pins = []
    for key, matrix in sorted(input_buckets.items()):
        before = int(lattice.det())
        lattice, after = adjoin(lattice, matrix)
        if after < before:
            useful_input_pins.append({"predicate": list(key), "index": after})
    input_partition_index = int(lattice.det())

    actual_indices = [initial_index, gram_index, relation_partition_index, input_partition_index]
    assert actual_indices == expected_indices, (moduli, actual_indices, expected_indices)
    assert input_partition_index == order
    assert smith_invariants(lattice) == expected_smith

    return {
        "group": list(moduli),
        "order": order,
        "coordinates": n,
        "tuple_length": weight,
        "tuple_count": len(decompositions),
        "relation_count": len(annotated),
        "compression_determinant": determinant,
        "initial_index": initial_index,
        "separate_two_multiplier_baseline_index": two_multiplier_index,
        "with_unweighted_gram": gram_index,
        "with_relation_coordinate_pins": relation_partition_index,
        "with_input_and_shift_pins": input_partition_index,
        "useful_relation_pins": useful_relation_pins,
        "useful_input_pins": useful_input_pins,
        "final_smith_invariants": smith_invariants(lattice),
    }


def check_abstract_gram_collision():
    """An abstract obstruction; these matrices are not claimed to be full
    universal-translation relation matrices for the factor-base construction.
    """
    first = sp.Matrix([[1, 2], [-2, 1]])
    second = sp.Matrix([[1, -2], [2, 1]])
    common_gram = first * first.T
    assert common_gram == second * second.T == 5 * sp.eye(2)
    assert int(first.det()) == int(second.det()) == 5
    first_lattice = hermite_normal_form(first)
    second_lattice = hermite_normal_form(second)
    assert first_lattice != second_lattice
    return {
        "first_relation_matrix": first.tolist(),
        "second_relation_matrix": second.tolist(),
        "common_gram": common_gram.tolist(),
        "first_column_hnf": first_lattice.tolist(),
        "second_column_hnf": second_lattice.tolist(),
        "scope": "Abstract integer Gram ambiguity; not a counterexample to the native factor-base family.",
    }


def check_full_block_failure():
    """The pin-family failure is proved by a free-block counting argument.
    Here we verify the initial lattices, including an admissible second
    normalization batch. No enumeration of all ordered witnesses is needed.
    """
    q, m = 3, 4
    n = q * m
    d0 = sp.zeros(n, 1)
    for block in range(m):
        d0[q * block] = 2
    first = 9 * sp.eye(n) - d0 * sp.ones(1, n)
    columns = []
    for j in range(n):
        v = d0.copy()
        v[0] -= 1
        v[j % q] += 1
        assert all(sum(v[q*i:q*(i+1), 0]) == 2 for i in range(m))
        assert sum((i % q) * int(v[i]) for i in range(n)) % q == j % q
        columns.append(v)
    second = 10 * sp.eye(n) - sp.Matrix.hstack(*columns)
    lattice_one = hermite_normal_form(sp.Matrix.hstack(q * sp.eye(n), first))
    lattice_two = hermite_normal_form(sp.Matrix.hstack(lattice_one, second))
    assert int(lattice_one.det()) == q ** 11
    assert int(lattice_two.det()) == q ** 2
    assert smith_invariants(lattice_two) == [1] * 10 + [3, 3]
    return {
        "group": "C3", "blocks": 4, "all_blocks": "G", "coordinates": n,
        "one_multiplier_index": int(lattice_one.det()),
        "two_multiplier_index": int(lattice_two.det()),
        "true_index": q,
        "two_multiplier_smith": smith_invariants(lattice_two),
        "gram_entry_divisibility": 27,
        "divisibility_status": "Proved by the free-block argument in the addendum; not enumerated here.",
        "scope": "Full-group blocks outside the proper-small-native regime; the specified normalization choices.",
    }


if __name__ == "__main__":
    cases = [
        ((2, 2), [8, 8, 8, 4]),
        ((2, 4), [8, 8, 8, 8]),
        ((3, 3), [9, 9, 9, 9]),
        ((2, 2, 2), [64, 32, 8, 8]),
        ((4, 4), [32, 32, 16, 16]),
        ((2, 6), [24, 12, 12, 12]),
        ((3, 6), [54, 18, 18, 18]),
    ]
    result = {
        "scope": "Exact composition-family checks; no universal success or probability claim.",
        "stage_order": ["compression", "unweighted_gram", "relation_coordinate_pins", "input_and_shift_pins"],
        "cases": [check_case(group, indices) for group, indices in cases],
        "abstract_gram_collision": check_abstract_gram_collision(),
        "full_block_failure": check_full_block_failure(),
    }
    print(json.dumps(result, indent=2, default=int))
