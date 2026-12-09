"""Reproduce the additional first-moment examples recorded on 2026-11-27.

Run this file directly from any working directory. It imports the sibling
lookup_mean_convolution_checks.py and requires NumPy. The suite consists of
the original 40 random families (seed 10), the telescoping C_11 family, and
the variance-cancellation C_17 family. No new search cases are introduced.

All rank calculations are exact over the stated prime field. Passing these
finite checks does not establish a universal rank theorem or validate the
tensor-contraction algorithm.
"""

import json
import random

from lookup_mean_convolution_checks import check


RANDOM_SEED = 10
RANDOM_PARAMETERS = [
    (5, 2, [2, 3, 4], 10),
    (7, 3, [2, 3], 10),
    (11, 2, [3, 4], 10),
    (13, 3, [2, 3], 10),
]


def run_case(prime, blocks):
    """Check the same mean family and record its exact rank certificate."""
    assert all(0 < len(F) < prime for F in blocks)
    assert all(len(set(F)) == len(F) for F in blocks)
    assert all(0 <= a < prime for F in blocks for a in F)
    support = {0}
    for F in blocks:
        support = {(a + b) % prime for a in support for b in F}
    # This was the original retention condition. All 40 seeded cases pass it.
    assert 2 * len(support) > prime
    result = check(blocks, prime)
    assert result["mean_rank"] == result["target_rank"]
    return {
        "prime": prime,
        "blocks": blocks,
        "m_fold_support_size": len(support),
        "result": result,
    }


def main():
    rng = random.Random(RANDOM_SEED)
    random_cases = []
    for prime, block_count, sizes, trials in RANDOM_PARAMETERS:
        for trial in range(trials):
            # Preserve the exact order of RNG calls used in the original run.
            blocks = [
                sorted(rng.sample(range(prime), rng.choice(sizes)))
                for _ in range(block_count)
            ]
            record = run_case(prime, blocks)
            record["trial_in_parameter_group"] = trial
            random_cases.append(record)
    assert len(random_cases) == 40

    telescoping_blocks = [
        [0, 1, 2],
        [0, 3, 6],
        [0, 7, 9],
        [0, 5, 10],
        [0, 4, 8],
    ]
    telescoping = run_case(11, telescoping_blocks)
    assert telescoping["m_fold_support_size"] == 11
    assert telescoping["result"]["mean_rank"] == 14

    variance_cancellation = run_case(17, [[0, 1, 16], [0, 4, 13]])
    assert variance_cancellation["m_fold_support_size"] == 9
    assert variance_cancellation["result"]["mean_rank"] == 5

    output = {
        "scope": (
            "Exact finite checks for abstract proper block subsets of additive "
            "prime cyclic groups; no universal sufficiency claim."
        ),
        "random_seed": RANDOM_SEED,
        "random_parameters": [
            {
                "prime": p,
                "block_count": m,
                "allowed_block_sizes": sizes,
                "trials": trials,
            }
            for p, m, sizes, trials in RANDOM_PARAMETERS
        ],
        "random_case_count": len(random_cases),
        "random_full_rank_cases": len(random_cases),
        "random_cases": random_cases,
        "telescoping_case": telescoping,
        "variance_cancellation_case": variance_cancellation,
        "total_full_rank_cases": len(random_cases) + 2,
    }
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
