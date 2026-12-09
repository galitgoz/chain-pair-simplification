"""Tables and statistics of the experimental chapter (Chapter 7) of the thesis,
computed from the recorded results only. No solver is called.

    python report.py

Two sets of recorded results are used.

  results/run1.csv, run2.csv, run3.csv
      The 14 protein pairs and the timed subset of 133 hurricane pairs: each
      configuration was run three times, and the median time is recorded.
  results/thesis_hurricanes_outputs.jsonl.gz
      All 2,222 hurricane pairs, one run per configuration: output sizes,
      returned indices, achieved coupling, and the size of the construction.

Output sizes and the size of the construction on the hurricane pairs come from
the second set; running times come from the first.
"""
import collections
import csv
import gzip
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
METHODS = ('IC', 'ID', 'CPS-2F', 'CPS-3F')
ALPHAS = (0.25, 0.5, 1.0, 2.0)


# ------------------------------------------------------------------ loading

def load_timed():
    """Rows of run1-3: one per (pair, alpha, method), tagged with its group."""
    rows = {}
    for run in (1, 2, 3):
        with (HERE / f'results/run{run}.csv').open(newline='') as f:
            for row in csv.DictReader(f):
                group = 'protein' if row['dataset'] == 'protein' else 'timed_subset'
                key = (row['pair'], float(row['alpha']), row['method'])
                # run2.csv holds one configuration of run1.csv that was repeated with a
                # larger memory limit; its completed row replaces the incomplete one.
                if key in rows and row['status'] != 'complete':
                    continue
                rows[key] = dict(row, group=group)
    assert len(rows) == 147 * 4 * 4, len(rows)
    return list(rows.values())


def load_pairs():
    with (HERE / 'data/thesis_hurricane_pairs.csv').open(newline='') as f:
        pairs = {r['pair']: r for r in csv.DictReader(f)}
    for r in pairs.values():
        r['m'], r['n'], r['delta3'] = int(r['m']), int(r['n']), float(r['delta3'])
        r['mean_edge_A'], r['mean_edge_B'] = float(r['mean_edge_A']), float(r['mean_edge_B'])
    assert len(pairs) == 2222
    return pairs


def load_thesis(indices=False):
    """Records of the run on all 2,222 hurricane pairs, keyed by (pair, alpha, method)."""
    records = {}
    with gzip.open(HERE / 'results/thesis_hurricanes_outputs.jsonl.gz', 'rt', encoding='utf-8') as f:
        for line in f:
            r = json.loads(line)
            c, a, o = r['configuration'], r['attempts'][0], r['output']
            assert r['status'] == 'complete' and a['validation']['passed']
            e = dict(kA=o['kA'], kB=o['kB'], k=o['k'], seconds=a['seconds'],
                     dDF=a['validation']['output_discrete_frechet'])
            if c['method'] == 'CPS-2F':
                e.update(m_star=a['input_metrics']['m_star'], n_star=a['input_metrics']['n_star'],
                         configurations=a['input_metrics']['valid_active_configurations'])
            if indices:
                e.update(indices_A=o['indices_A'], indices_B=o['indices_B'], coupling=o.get('coupling'))
            records[c['pair'], float(c['alpha']), c['method']] = e
    assert len(records) == 2222 * 4 * 4, len(records)
    return records


# ------------------------------------------------------------------ helpers

def summary(values):
    a = np.asarray(list(values), dtype=float)
    return dict(n=len(a), min=float(a.min()), q1=float(np.quantile(a, .25)), median=float(np.median(a)),
                q3=float(np.quantile(a, .75)), max=float(a.max()))


def interval(s, digits):
    f = (lambda v: f'{v:g}') if digits == 0 else (lambda v: f'{v:.{digits}f}')
    return f"{f(s['median'])} [{f(s['min'])}, {f(s['max'])}]"


def removed(kA, kB, m, n):
    """Percentage of vertices removed, 100 (1 - (kA + kB) / (m + n))."""
    return 100 * (1 - (float(kA) + float(kB)) / (float(m) + float(n)))


def select(rows, group, alpha, method):
    return [r for r in rows if r['group'] == group and float(r['alpha']) == alpha
            and r['method'] == method and r['status'] == 'complete']


def counts(values, keys):
    c = collections.Counter(values)
    assert set(c) <= set(keys), sorted(c)
    return [c[k] for k in keys]


def length_in_ball(P, center, r):
    """Length of the polygonal curve P inside the ball of radius r around center."""
    a, b = P[:-1] - center, P[1:] - center
    v = b - a
    L = np.linalg.norm(v, axis=1)
    ok = L > 0
    u = np.zeros_like(v)
    u[ok] = v[ok] / L[ok, None]
    t0 = -(a * u).sum(1)
    d2 = (a * a).sum(1) - t0 ** 2
    h = np.sqrt(np.clip(r * r - d2, 0, None))
    lo, hi = np.clip(t0 - h, 0, L), np.clip(t0 + h, 0, L)
    return float(np.where((d2 < r * r) & ok, hi - lo, 0).sum())


def packedness(P):
    """Estimate of the vertex-relative packedness of P: the maximum, over the vertices v
    and over radii r, of the length of P inside the ball B(v, r), divided by r. The radii
    are the distances from v to the other vertices and a geometric grid of 240 values."""
    D = np.linalg.norm(P[:, None] - P[None], axis=2)
    grid = D.max() * np.geomspace(1e-3, 1.5, 240)
    best = 0.0
    for i in range(len(P)):
        for r in np.unique(np.concatenate([D[i][D[i] > 0], grid])):
            best = max(best, length_in_ball(P, P[i], r) / r)
    return best


def protein_chains(timed, alpha=0.5):
    """Distinct protein chains: name -> (vertices, extended vertices, coordinates)."""
    chains = {}
    with np.load(HERE / 'data/curves.npz') as archive:
        for r in select(timed, 'protein', alpha, 'CPS-2F'):
            for name, side, m, star in zip(r['pair'].split('__'), 'AB', ('m', 'n'), ('m_star', 'n_star')):
                value = (int(r[m]), int(float(r[star])))
                if name in chains:
                    assert chains[name][:2] == value, name
                else:
                    chains[name] = value + (np.asarray(archive[f"{r['pair']}__{side}"], float),)
    return chains


def hurricane_tracks(thesis, pairs, alpha):
    """Distinct hurricane tracks: id -> (vertices, extended vertices)."""
    tracks = {}
    for name, p in pairs.items():
        e = thesis[name, alpha, 'CPS-2F']
        for tid, m, star in zip(name.split('__'), (p['m'], p['n']), (e['m_star'], e['n_star'])):
            assert tracks.setdefault(tid, (m, star)) == (m, star), tid
    return tracks


def track_packedness():
    with (HERE / 'data/thesis_hurricane_tracks.csv').open(newline='') as f:
        return {r['id']: float(r['packedness']) for r in csv.DictReader(f)}


# ------------------------------------------------------------------ report

def inputs(pairs):
    sizes = [v for p in pairs.values() for v in (p['m'], p['n'])]
    tracks = {t for name in pairs for t in name.split('__')}
    basins = collections.Counter(p['basin'] for p in pairs.values())
    print('Inputs')
    print(f'  hurricane pairs: {len(pairs)} ({basins["atlantic"]} Atlantic, {basins["pacific"]} Pacific), '
          f'{len(tracks)} distinct tracks, {min(sizes)} to {max(sizes)} vertices')
    print(f'  timed subset: {sum(p["timed_subset"] == "1" for p in pairs.values())} of these pairs; protein pairs: 14')


def table_sizes_times(timed, thesis, pairs):
    print('\nTable 7.2: output size k and running time at alpha = 0.5, median [min, max] over the pairs')
    print('  (output sizes: 14 protein pairs and all 2,222 hurricane pairs; times: 14 protein pairs and the timed subset)')
    print(f"  {'Data':11} {'Method':7} {'Output size k':16} Time (s)")
    med = {}
    for group, label in (('protein', 'Proteins'), ('timed_subset', 'Hurricanes')):
        for method in METHODS:
            done = select(timed, group, 0.5, method)
            t = med[group, method] = summary(float(r['seconds']) for r in done)
            k = summary(float(r['k']) for r in done) if group == 'protein' else summary(thesis[p, 0.5, method]['k'] for p in pairs)
            print(f"  {label:11} {method:7} {interval(k, 0):16} {interval(t, 4)}")
    for group, label in (('protein', 'protein pairs'), ('timed_subset', 'timed subset')):
        a, b = med[group, 'CPS-2F'], med[group, 'CPS-3F']
        print(f"  {label}: median time of CPS-2F {a['median']:.2f} s, {a['median'] / b['median']:.0f} times that of CPS-3F; "
              f"largest {a['max']:.1f} s")
    print('  largest running time of CPS-2F over the protein pairs and the timed subset: ' + ', '.join(
        f"alpha={alpha:g}: {max(float(r['seconds']) for g in ('protein', 'timed_subset') for r in select(timed, g, alpha, 'CPS-2F')):.1f} s"
        for alpha in ALPHAS))
    spread = [float(r['max_run_seconds']) / float(r['min_run_seconds'])
              for g in ('protein', 'timed_subset') for r in select(timed, g, 0.5, 'CPS-2F')]
    print(f'  CPS-2F at alpha = 0.5, slowest run / fastest run of a configuration: median {np.median(spread):.2f}, '
          f'largest {max(spread):.1f}')


def table_alpha(thesis, pairs):
    print('\nTable 7.3: the 2,222 hurricane pairs for each alpha')
    print(f"  {'alpha':>5} {'IC violates':>11} {'k(CPS-2F)-k(IC) = 0, 1, 2':>26} {'removed % CPS-2F':>17} {'CPS-3F':>7}")
    for alpha in ALPHAS:
        viol = sum(thesis[p, alpha, 'IC']['dDF'] > pairs[p]['delta3'] for p in pairs)
        dk = counts((thesis[p, alpha, 'CPS-2F']['k'] - thesis[p, alpha, 'IC']['k'] for p in pairs), (0, 1, 2))
        rem = {m: np.median([removed(thesis[p, alpha, m]['kA'], thesis[p, alpha, m]['kB'], pairs[p]['m'], pairs[p]['n'])
                             for p in pairs]) for m in ('CPS-2F', 'CPS-3F')}
        print(f"  {alpha:5g} {viol:11} {str(dk):>26} {rem['CPS-2F']:17.1f} {rem['CPS-3F']:7.1f}")


def table_coupling(timed, thesis, pairs):
    """The output of IC compared with the output of CPS-2F at alpha = 0.5 (number of pairs)."""
    by = {(r['pair'], r['method']): r for r in timed if r['group'] == 'protein' and float(r['alpha']) == 0.5}
    prot = [(float(ic['IC_output_dDF']) > float(ic['delta3']), int(by[pair, 'CPS-2F']['k']) - int(ic['k']))
            for (pair, method), ic in by.items() if method == 'IC']
    hurr = [(thesis[p, 0.5, 'IC']['dDF'] > pairs[p]['delta3'], thesis[p, 0.5, 'CPS-2F']['k'] - thesis[p, 0.5, 'IC']['k'])
            for p in pairs]
    lines = (('Satisfies the coupling threshold', lambda v, d: not v), ('Violates it; CPS-2F has the same k', lambda v, d: v and d == 0),
             ('Violates it; CPS-2F has k + 1', lambda v, d: v and d == 1), ('Violates it; CPS-2F has k + 2', lambda v, d: v and d == 2))
    print('\nTable 7.4: the output of IC compared with the output of CPS-2F at alpha = 0.5 (pairs)')
    print(f"  {'Output of IC':36} {'Proteins':>8} {'Hurricanes':>10}")
    total = [0, 0]
    for text, test in lines:
        c = [sum(test(v, d) for v, d in group) for group in (prot, hurr)]
        total = [total[0] + c[0], total[1] + c[1]]
        print(f'  {text:36} {c[0]:8} {c[1]:10}')
    assert total == [len(prot), len(hurr)]
    print(f"  {'Total':36} {total[0]:8} {total[1]:10}")


def coupling_text(timed, thesis, pairs):
    print('\nThe effect of coupling (Section 7.3.1)')
    ratio = np.array([thesis[p, 0.5, 'IC']['dDF'] / pairs[p]['delta3'] for p in pairs])
    print(f'  alpha = 0.5: the output of IC violates the coupling threshold on {int((ratio > 1).sum())} of {len(ratio)} '
          f'hurricane pairs ({100 * (ratio > 1).mean():.1f}%), by a factor of up to {ratio.max():.2f}')
    print('  per alpha: largest factor; largest increase of a single simplification (CPS-2F against IC); '
          'pairs on which both simplifications keep their sizes')
    for alpha in ALPHAS:
        r = max(thesis[p, alpha, 'IC']['dDF'] / pairs[p]['delta3'] for p in pairs)
        inc = [max(thesis[p, alpha, 'CPS-2F'][s] - thesis[p, alpha, 'IC'][s] for s in ('kA', 'kB')) for p in pairs]
        same = sum(all(thesis[p, alpha, 'CPS-2F'][s] == thesis[p, alpha, 'IC'][s] for s in ('kA', 'kB')) for p in pairs)
        print(f'    alpha={alpha:<5g} {r:5.2f}   {max(inc)}   {same}')
    print('  discrete fidelity, per alpha: pairs on which the output of ID violates the coupling threshold; '
          'pairs by k(CPS-3F) - k(ID) = 0, 1')
    for alpha in ALPHAS:
        viol = sum(thesis[p, alpha, 'ID']['dDF'] > pairs[p]['delta3'] for p in pairs)
        d = counts((thesis[p, alpha, 'CPS-3F']['k'] - thesis[p, alpha, 'ID']['k'] for p in pairs), (0, 1))
        print(f'    alpha={alpha:<5g} {viol:5}   {d}')
    print('  protein pairs, per alpha: pairs by k(CPS-2F) - k(IC) = 0, 1 and by k(CPS-3F) - k(ID) = 0, 1 (completed runs)')
    for alpha in ALPHAS:
        by = {(r['pair'], r['method']): r for g in ('protein',) for m in METHODS for r in select(timed, g, alpha, m)}
        names = sorted({pair for pair, _ in by})
        d2 = counts((int(by[p, 'CPS-2F']['k']) - int(by[p, 'IC']['k']) for p in names if (p, 'CPS-2F') in by), (0, 1))
        d3 = counts((int(by[p, 'CPS-3F']['k']) - int(by[p, 'ID']['k']) for p in names), (0, 1))
        print(f'    alpha={alpha:<5g} {d2}   {d3}')


def fidelity_text(timed, thesis, pairs):
    print('\nContinuous versus discrete fidelity (Section 7.3.1)')
    print('  pairs on which CPS-2F returns a smaller k than CPS-3F, and median percentage of vertices removed')
    for alpha in ALPHAS:
        h = sum(thesis[p, alpha, 'CPS-2F']['k'] < thesis[p, alpha, 'CPS-3F']['k'] for p in pairs)
        two = {r['pair']: r for r in select(timed, 'protein', alpha, 'CPS-2F')}
        three = {r['pair']: r for r in select(timed, 'protein', alpha, 'CPS-3F')}
        q = sum(int(two[p]['k']) < int(three[p]['k']) for p in two)
        med = [np.median([removed(r['kA'], r['kB'], r['m'], r['n']) for r in rows.values()]) for rows in (two, three)]
        print(f'    alpha={alpha:<5g} hurricanes {h} of {len(pairs)};  proteins {q} of {len(two)} '
              f'(removed: CPS-2F {med[0]:.1f}%, CPS-3F {med[1]:.1f}%)')
    print('  median percentage of vertices removed on the hurricane pairs, alpha = 0.25, 0.5, 1, 2')
    for method in METHODS:
        print(f'    {method:7} ' + '  '.join(f"{np.median([removed(thesis[p, a, method]['kA'], thesis[p, a, method]['kB'], pairs[p]['m'], pairs[p]['n']) for p in pairs]):5.1f}"
                                         for a in ALPHAS))


def construction(timed, thesis, pairs):
    print('\nSize of the auxiliary construction (Section 7.3.2)')
    print('  extended curves, m*/m per distinct curve: median [min, max]')
    for alpha in ALPHAS:
        t = summary(e / m for m, e in hurricane_tracks(thesis, pairs, alpha).values())
        c = summary(e / m for m, e, _ in protein_chains(timed, alpha).values())
        print(f"    alpha={alpha:<5g} hurricane tracks ({t['n']}): {t['median']:.2f} [{t['min']:.2f}, {t['max']:.2f}]   "
              f"protein chains ({c['n']}): {c['median']:.2f} [{c['min']:.2f}, {c['max']:.2f}]")
    pack = track_packedness()
    t = summary(pack[i] for i in hurricane_tracks(thesis, pairs, 0.5))
    c = summary(packedness(P) for _, _, P in protein_chains(timed).values())
    print(f"  packedness estimate: hurricane tracks {t['median']:.2f} [{t['min']:.2f}, {t['max']:.2f}], "
          f"protein chains {c['median']:.1f} [{c['min']:.1f}, {c['max']:.1f}]")

    def bounds(m, n, m_star, n_star, cfg):
        aux = 100 * (m_star - m + n_star - n) / (2 * m * (m - 1) + 2 * n * (n - 1))
        return aux, 100 * cfg / (m * n * (m + 2 * m * (m - 1)) * (n + 2 * n * (n - 1)))
    h = [bounds(p['m'], p['n'], *(thesis[name, 0.5, 'CPS-2F'][k] for k in ('m_star', 'n_star', 'configurations')))
         for name, p in pairs.items()]
    q = [bounds(int(r['m']), int(r['n']), float(r['m_star']), float(r['n_star']), float(r['valid_active_configurations']))
         for r in select(timed, 'protein', 0.5, 'CPS-2F')]
    for label, v in (('hurricane pairs', h), ('protein pairs', q)):
        aux, cfg = summary(a for a, _ in v), summary(c for _, c in v)
        print(f"  alpha = 0.5, {label}: added locations are {aux['min']:.2f}% to {aux['max']:.2f}% of 2m(m-1)+2n(n-1) "
              f"(median {aux['median']:.2f}%); valid configurations are at most {cfg['max']:.4f}% of U_2F")
    print('  run on all hurricane pairs, longest run of CPS-2F: ' + ', '.join(
        f"alpha={alpha:g}: {max(thesis[p, alpha, 'CPS-2F']['seconds'] for p in pairs):.0f} s" for alpha in ALPHAS))


if __name__ == '__main__':
    timed, pairs = load_timed(), load_pairs()
    print('Reading results/thesis_hurricanes_outputs.jsonl.gz ...')
    thesis = load_thesis()
    inputs(pairs)
    table_sizes_times(timed, thesis, pairs)
    table_alpha(thesis, pairs)
    table_coupling(timed, thesis, pairs)
    coupling_text(timed, thesis, pairs)
    fidelity_text(timed, thesis, pairs)
    construction(timed, thesis, pairs)
