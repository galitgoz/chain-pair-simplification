"""Re-run the four methods of the experiments on the saved inputs and compare
the output sizes (kA, kB) with the recorded results.

Methods: IC (independent continuous), ID (independent discrete), CPS-2F, CPS-3F.
Thresholds: delta1 = alpha * mean edge length of A, delta2 = alpha * mean edge
length of B, delta3 = discrete Frechet distance between A and B (all stored in
data/pairs.csv and data/thesis_hurricane_pairs.csv).

Groups of pairs
    protein        the 14 protein pairs
    timed_subset   the 133 hurricane pairs whose running times are reported
    hurricanes     all 2,222 hurricane pairs (they include the timed subset)

Examples
    python reproduce.py --quick
    python reproduce.py --pairs AL031854__AL011991 EP111954__EP021984 --alpha 0.5
    python reproduce.py --group protein --alpha 0.25 0.5 1 2
    python reproduce.py --group hurricanes --sample 40 --alpha 0.5
    python reproduce.py --group hurricanes    # every pair and alpha; takes days

Every output is checked by validate(), which uses only the input curves,
the returned indices and the thresholds, independently of the solvers.
"""
import argparse
import csv
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / 'src'))

import cps_paper_algorithms as cpa                      # noqa: E402
import preprocessing                                     # noqa: E402
import solvers                                           # noqa: E402
from curve_algorithms import (continuous_decision,       # noqa: E402
                              discrete_frechet, shortest_independent)

METHODS = ('IC', 'ID', 'CPS-2F', 'CPS-3F')
ALPHAS = (0.25, 0.5, 1.0, 2.0)
QUICK = ['1o7j.a__1d9q.d', '1o7j.a__2eq5.a', 'AL031854__AL011991',
         'EP111954__EP021984', 'AL091878__AL101903', 'AL101886__AL111973']


def solve(method, A, B, d1, d2, d3):
    """Return dict(indices_A, indices_B, k[, coupling]) for one method."""
    if method == 'IC':
        ia, ib = shortest_independent(A, d1), shortest_independent(B, d2)
        return dict(indices_A=ia, indices_B=ib)
    if method == 'ID':
        ia, ib = cpa.independent_discrete(A, d1), cpa.independent_discrete(B, d2)
        return dict(indices_A=ia, indices_B=ib)
    if method == 'CPS-3F':
        return cpa.solve_cps(A, B, d1, d2, d3, kind='CPS-3F', certificate=False,
                             seconds=float('inf'), max_states=sys.maxsize,
                             max_transitions=sys.maxsize, max_chain_edges=sys.maxsize)
    pre = preprocessing.prepare(A, B, d1, d2, d3)
    raw = solvers.improved(*(pre[key] for key in ('sa', 'sb', 'LA', 'LB', 'fc')))
    return solvers.decode(pre, 'improved', raw)


def validate(method, A, B, d1, d2, d3, out):
    """Feasibility of the returned simplifications, checked from scratch."""
    if out.get('indices_A') is None or out.get('indices_B') is None:
        return False, math.nan
    ia, ib = np.asarray(out['indices_A']), np.asarray(out['indices_B'])
    if not len(ia) or not len(ib):
        return False, math.nan
    ok = (ia[0] == ib[0] == 0 and ia[-1] == len(A) - 1 and ib[-1] == len(B) - 1
          and (np.diff(ia) > 0).all() and (np.diff(ib) > 0).all())
    U, V = A[ia], B[ib]
    if method in ('ID', 'CPS-3F'):
        ok = ok and discrete_frechet(A, U) <= d1 + 1e-9 and discrete_frechet(B, V) <= d2 + 1e-9
    else:
        ok = ok and continuous_decision(A, U, d1) and continuous_decision(B, V, d2)
    coupling = float(discrete_frechet(U, V))
    if method.startswith('CPS'):
        ok = ok and coupling <= d3 + (1e-10 if method == 'CPS-2F' else 1e-9)
    return bool(ok), coupling


def recorded_results():
    """Recorded sizes (kA, kB) of the completed runs of each (pair, alpha, method).
    A pair of the timed subset has two recorded runs: results/run*.csv and
    results/thesis_hurricanes.csv."""
    table = {}
    for path in sorted((HERE / 'results').glob('run*.csv')) + [HERE / 'results/thesis_hurricanes.csv']:
        with path.open(newline='') as f:
            for row in csv.DictReader(f):
                if row['status'] == 'complete':
                    key = (row['pair'], float(row['alpha']), row['method'])
                    table.setdefault(key, set()).add((int(float(row['kA'])), int(float(row['kB']))))
    return table


def load_inputs():
    """Pairs of all groups: name -> (group, mean edge of A, mean edge of B, delta3, loader of (A, B))."""
    pairs = {}
    curves = np.load(HERE / 'data/curves.npz')
    with (HERE / 'data/pairs.csv').open(newline='') as f:
        for row in csv.DictReader(f):
            group = 'protein' if row['group'] == 'protein' else 'timed_subset'
            pairs[row['pair']] = (group, float(row['mean_edge_A']), float(row['mean_edge_B']), float(row['delta3']),
                                  lambda name=row['pair']: (curves[name + '__A'], curves[name + '__B']))
    tracks = np.load(HERE / 'data/thesis_hurricane_tracks.npz')
    with (HERE / 'data/thesis_hurricane_pairs.csv').open(newline='') as f:
        for row in csv.DictReader(f):
            values = (float(row['mean_edge_A']), float(row['mean_edge_B']), float(row['delta3']))
            if row['pair'] in pairs:                          # timed subset: the same inputs in both files
                assert pairs[row['pair']][1:4] == values and row['timed_subset'] == '1', row['pair']
                continue
            a, b = row['pair'].split('__')
            pairs[row['pair']] = ('hurricanes',) + values + (lambda a=a, b=b: (tracks[a], tracks[b]),)
    return pairs


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    which = parser.add_mutually_exclusive_group(required=True)
    which.add_argument('--quick', action='store_true', help='six small pairs at alpha = 0.5')
    which.add_argument('--pairs', nargs='+', help='pair names as in data/pairs.csv')
    which.add_argument('--group', choices=['protein', 'timed_subset', 'hurricanes'])
    parser.add_argument('--sample', type=int, help='with --group: a random sample of this many pairs')
    parser.add_argument('--seed', type=int, default=0, help='seed of --sample (default 0)')
    parser.add_argument('--alpha', nargs='+', type=float, help='default: 0.5 with --quick, else all four')
    parser.add_argument('--methods', nargs='+', choices=METHODS, default=list(METHODS))
    parser.add_argument('--out', default='reproduced.csv')
    args = parser.parse_args()

    pairs = load_inputs()
    if args.quick:
        names = QUICK
    elif args.pairs:
        names = args.pairs
    else:
        wanted = ('timed_subset', 'hurricanes') if args.group == 'hurricanes' else (args.group,)
        names = [p for p, info in pairs.items() if info[0] in wanted]
        if args.sample:
            names = sorted(np.random.default_rng(args.seed).choice(names, size=min(args.sample, len(names)), replace=False))
    unknown = [p for p in names if p not in pairs]
    if unknown:
        parser.error(f'unknown pairs: {unknown}')
    alphas = args.alpha or ([0.5] if args.quick else list(ALPHAS))

    recorded = recorded_results()
    rows, mismatches = [], 0
    header = f"{'pair':24} {'alpha':>5} {'method':7} {'kA':>4} {'kB':>4} {'k':>4} {'recorded kA,kB':>14} {'valid':>5} {'seconds':>8}"
    print(header)
    print('-' * len(header))
    for name in names:
        _, edge_A, edge_B, d3, load = pairs[name]
        A, B = (np.ascontiguousarray(P, float) for P in load())
        for alpha in alphas:
            d1, d2 = alpha * edge_A, alpha * edge_B
            for method in args.methods:
                start = time.perf_counter()
                out = solve(method, A, B, d1, d2, d3)
                seconds = time.perf_counter() - start
                valid, coupling = validate(method, A, B, d1, d2, d3, out)
                kA, kB = len(out['indices_A']), len(out['indices_B'])
                rec = recorded.get((name, alpha, method), set())
                k = max(kA, kB)
                match = rec <= {(kA, kB)}
                mismatches += (not match) or (not valid)
                rec_ab = min(rec) if rec else None
                shown = ' '.join(f'{a},{b}' for a, b in sorted(rec)) if rec else '-'
                print(f'{name:24} {alpha:5g} {method:7} {kA:4} {kB:4} {k:4} {shown:>14} '
                      f'{"yes" if valid else "NO":>5} {seconds:8.2f}' + ('' if match else '  <-- differs'))
                rows.append(dict(pair=name, alpha=alpha, method=method, kA=kA, kB=kB, k=k,
                                 recorded_kA=rec_ab[0] if rec_ab else '', recorded_kB=rec_ab[1] if rec_ab else '',
                                 valid=valid, output_discrete_frechet=coupling,
                                 delta3=d3, seconds=round(seconds, 4)))
    with open(args.out, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f'\n{len(rows)} runs written to {args.out}; '
          + ('all outputs valid and equal to the recorded sizes.' if not mismatches
             else f'{mismatches} runs invalid or different from the recorded sizes.'))
    return 1 if mismatches else 0


if __name__ == '__main__':
    sys.exit(main())
