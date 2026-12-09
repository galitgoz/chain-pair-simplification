"""Checks the CPS-2F implementation (the dynamic program of Section 5.4 of the thesis)
against exhaustive search, and against an implementation of the basic algorithm of
Chapter 5, on 76 small inputs.

    python check_small.py

The inputs have 2 to 5 vertices per curve: 12 hand-written cases (zero
thresholds, repeated vertices, infeasible instances, ties between optimal
solutions) and 64 random cases with integer coordinates in the plane or in
space. For each input, the exhaustive search enumerates every pair of vertex
subsequences that keep the endpoints, and returns the smallest max(kA, kB)
among the pairs that satisfy the three thresholds, or None if there is none.
The basic algorithm is solve_cps(kind='CPS-2F') of src/cps_paper_algorithms.py.
"""
import itertools
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / 'src'))

import preprocessing                                             # noqa: E402
import solvers                                                   # noqa: E402
from cps_paper_algorithms import solve_cps                        # noqa: E402
from curve_algorithms import continuous_decision, discrete_frechet    # noqa: E402

HAND_WRITTEN = [
    ('collinear_zero_unequal', [[0, 0], [1, 0], [2, 0], [3, 0]], [[0, 0], [1.5, 0], [3, 0]], [0, 0, 1.5]),
    ('constant_repeated_zero', [[0, 0], [0, 0], [0, 0]], [[0, 0], [0, 0], [0, 0], [0, 0]], [0, 0, 0]),
    ('boundary_parallel_3d', [[0, 0, 0], [1, 0, 0], [2, 0, 0]], [[0, 1, 0], [.5, 1, 0], [1.5, 1, 0], [2, 1, 0]], [.5, .5, 1]),
    ('infeasible_endpoints', [[0, 0], [1, 0], [2, 0]], [[0, 2], [1, 2]], [1, 1, 1]),
    ('simultaneous_move_intermediate_invalid', [[0, 0], [2, 0]], [[0, 0], [2, 0]], [0, 0, 0]),
    ('unequal_outputs_repeated_coupling', [[0, 0], [1, 0], [2, 0]], [[0, 0], [1, 0], [2, 0]], [0, 1, 1]),
    ('interior_infeasible', [[0, 0], [1, 3], [2, 0]], [[0, 0], [1, -3], [2, 0]], [0, 0, 1]),
    ('zero_edge_nonconstant', [[0, 0], [0, 0], [1, 1], [2, 0]], [[0, 0], [1, 1], [1, 1], [2, 0]], [.5, .5, 0]),
    ('independent_coupling_trap', [[0, 0], [1, 1], [2, 0], [3, 1], [4, 0]], [[0, 0], [1, 0], [2, 1], [3, 0], [4, 0]], [1, 1, 0]),
    ('continuous_independent_tie_trap', [[0, 0], [1, 1], [2, 0], [3, 1], [4, 0]], [[0, 0], [1, 1], [2, 0], [3, 1], [4, 0]], [.75, .75, 0]),
    ('discrete_independent_tie_trap', [[0, 0], [1, 0], [2, 0], [3, 0], [4, 0]], [[0, 0], [1, 0], [2, 0], [3, 0], [4, 0]], [1, 1, 0]),
    ('spatial_feasible', [[0, 0, 0], [1, 1, 1], [2, 0, 1]], [[0, 0, 0], [1, 1, 1], [2, 0, 1]], [.5, .5, 0]),
]


def cases():
    for name, A, B, d in HAND_WRITTEN:
        yield name, np.asarray(A, float), np.asarray(B, float), tuple(map(float, d))
    for seed in range(64):
        rng = np.random.default_rng(6100 + seed)
        dim, m, n = 2 + seed % 2, 2 + seed % 4, 2 + (seed // 4) % 4
        A = rng.integers(-2, 3, (m, dim)).astype(float)
        B = rng.integers(-2, 3, (n, dim)).astype(float)
        if seed % 3:
            B[0], B[-1] = A[0], A[-1]
        if seed % 7 == 0 and m > 2:
            A[1] = A[0]
        d = (float(rng.choice([0, .5, 1, 1.5, 2, 3])), float(rng.choice([0, .5, 1, 2, 3])),
             float(rng.choice([0, 1, 2, 3, 5])))
        yield f'seed_{6100 + seed}', A, B, d


def subsequences(n):
    for size in range(n - 1):
        for middle in itertools.combinations(range(1, n - 1), size):
            yield (0, *middle, n - 1)


def exhaustive(A, B, d1, d2, d3):
    candidates_A = [a for a in subsequences(len(A)) if continuous_decision(A, A[list(a)], d1)]
    candidates_B = [b for b in subsequences(len(B)) if continuous_decision(B, B[list(b)], d2)]
    sizes = [max(len(a), len(b)) for a in candidates_A for b in candidates_B
             if float(discrete_frechet(A[list(a)], B[list(b)])) <= d3]
    return min(sizes, default=None)


def cps2f(A, B, d1, d2, d3):
    pre = preprocessing.prepare(A, B, d1, d2, d3)
    raw = solvers.improved(*(pre[key] for key in ('sa', 'sb', 'LA', 'LB', 'fc')))
    return solvers.decode(pre, 'improved', raw).get('k')


def basic(A, B, d1, d2, d3):
    return solve_cps(A, B, d1, d2, d3, 'CPS-2F', certificate=False).get('k')


def main():
    feasible = infeasible = different = 0
    for name, A, B, d in cases():
        expected, found, other = exhaustive(A, B, *d), cps2f(A, B, *d), basic(A, B, *d)
        feasible += expected is not None
        infeasible += expected is None
        if not expected == found == other:
            different += 1
            print(f'{name}: exhaustive search {expected}, CPS-2F {found}, basic algorithm {other}')
    print(f'{feasible + infeasible} inputs: {feasible} with a solution, {infeasible} without; '
          + ('CPS-2F and the basic algorithm agree with exhaustive search on all of them.'
             if not different else f'{different} disagreements.'))
    return 1 if different else 0


if __name__ == '__main__':
    sys.exit(main())
