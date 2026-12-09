"""The CPS-2F dynamic programs and the reconstruction of their output.

improved is the algorithm of Section 5.4 of the thesis and is used in the experiments; baseline
evaluates the same recurrence by enumerating all predecessor configurations.
X[a, b, r] is the minimum number of vertices of B' when A' has exactly r+1
vertices. Only active single-curve states are stored, in lexicographic
(position, pin) order. Only finite values are inserted into the windows, as in
the recurrence of Section 5.4.2; this is not an additional pruning rule.
"""
import common  # noqa: F401  (sets single-threaded execution)
import numpy as np
from numba import njit

BASE_COUNTERS = ['candidate_predecessor_pairs', 'relaxations']
WINDOW_COUNTERS = ['appends', 'pop_back', 'pop_front', 'non_nil_queries', 'nil_queries']


@njit(cache=True)
def baseline(sa, sb, LA, LB, fc):
    m, n = fc.shape
    na, nb = len(sa), len(sb)
    inf = n + 1
    X = np.full(na * nb * m, inf, np.int32)
    parents = np.full(len(X), -1, np.int64)
    counters = np.zeros(2, np.int64)
    for a in range(na):
        i, p = sa[a]
        for b in range(nb):
            j, q = sb[b]
            if not fc[p, q]:
                continue
            for r in range(m):
                code = (a * nb + b) * m + r
                best, parent = inf, -1
                if i == p == j == q == r == 0:
                    best = 1
                for ap in range(a + 1):
                    ii, pp = sa[ap]
                    if pp > p:
                        continue
                    for bp in range(b + 1):
                        jj, qq = sb[bp]
                        if qq > q or not fc[pp, qq] or (ap == a and bp == b):
                            continue
                        counters[0] += 1
                        sr = r - int(pp < p)
                        if sr < 0:
                            continue
                        la, lb = LA[pp, p, i], LB[qq, q, j]
                        if ap != a and (la < 0 or ii < la):
                            continue
                        if bp != b and (lb < 0 or jj < lb):
                            continue
                        source = (ap * nb + bp) * m + sr
                        counters[1] += 1
                        value = X[source] + int(qq < q)
                        if value < best:
                            best, parent = value, source
                X[code], parents[code] = best, parent
    return X, parents, counters, np.empty(0, np.int32)


@njit(cache=True)
def insert(head, tail, pool, meta, key, position, value, source, counters):
    """Append to a monotone window, stored as a doubly linked list in a shared node pool.

    Each node is five consecutive int64 values: position, value, source, prev, next.
    meta = [next_unused_node, free_list_head]. The allocation order of nodes does
    not affect the tie-breaking rule.
    """
    while tail[key] >= 0 and pool[5 * tail[key] + 1] >= value:
        old = tail[key]
        previous = pool[5 * old + 3]
        tail[key] = previous
        if previous >= 0:
            pool[5 * previous + 4] = -1
        else:
            head[key] = -1
        pool[5 * old + 4] = meta[1]
        meta[1] = old
        counters[1] += 1
    if meta[1] >= 0:
        node = meta[1]
        meta[1] = pool[5 * node + 4]
    else:
        node = meta[0]
        if 5 * (node + 1) > len(pool):
            bigger = np.empty(max(5 * 1024, len(pool) * 2), np.int64)
            bigger[:len(pool)] = pool
            pool = bigger
        meta[0] += 1
    previous = tail[key]
    at = 5 * node
    pool[at], pool[at + 1], pool[at + 2] = position, value, source
    pool[at + 3], pool[at + 4] = previous, -1
    if previous >= 0:
        pool[5 * previous + 4] = node
    else:
        head[key] = node
    tail[key] = node
    counters[0] += 1
    return pool


@njit(cache=True)
def query(head, tail, pool, meta, key, cutoff, inf, counters):
    if cutoff < 0:
        counters[4] += 1
        return inf, -1
    while head[key] >= 0 and pool[5 * head[key]] < cutoff:
        old = head[key]
        following = pool[5 * old + 4]
        head[key] = following
        if following >= 0:
            pool[5 * following + 3] = -1
        else:
            tail[key] = -1
        pool[5 * old + 4] = meta[1]
        meta[1] = old
        counters[2] += 1
    counters[3] += 1
    if head[key] < 0:
        return inf, -1
    at = 5 * head[key]
    return pool[at + 1], pool[at + 2]


@njit(cache=True)
def improved(sa, sb, LA, LB, fc, trace=False):
    m, n = fc.shape
    na, nb = len(sa), len(sb)
    inf = n + 1
    X = np.full(na * nb * m, inf, np.int32)
    parents = np.full(len(X), -1, np.int64)
    H = np.full(len(X) if trace else 0, inf, np.int32)
    counters = np.zeros(5, np.int64)
    ah = np.full(m * m * nb * m, -1, np.int64)
    at = ah.copy()
    apool = np.empty(5120, np.int64)
    ameta = np.array([0, -1], np.int64)
    bh = np.full(n * n * m, -1, np.int64)
    bt = bh.copy()
    bpool = np.empty(5120, np.int64)
    bmeta = np.array([0, -1], np.int64)
    for a in range(na):
        i, p = sa[a]
        bh[:] = -1
        bt[:] = -1
        bmeta[0], bmeta[1] = 0, -1
        for b in range(nb):
            j, q = sb[b]
            for r in range(m):
                code = (a * nb + b) * m + r
                hv, hp = inf, -1
                for pp in range(p + 1):
                    sr = r - int(pp < p)
                    if sr < 0:
                        continue
                    key = ((pp * m + p) * nb + b) * m + sr
                    val, src = query(ah, at, apool, ameta, key, LA[pp, p, i], inf, counters)
                    if val < hv:
                        hv, hp = val, src
                xv, xp = inf, -1
                if fc[p, q]:
                    xv, xp = hv, hp
                    for qq in range(q + 1):
                        key = (qq * n + q) * m + r
                        val, src = query(bh, bt, bpool, bmeta, key, LB[qq, q, j], inf, counters)
                        val += int(qq < q)
                        if val < xv:
                            xv, xp = val, src
                    if i == p == j == q == r == 0:
                        xv, xp = 1, -1
                X[code], parents[code] = xv, xp
                if trace:
                    H[code] = hv
                # Insert only after H and X have both been evaluated.
                if xv < inf:
                    for dest in range(p, m):
                        key = ((p * m + dest) * nb + b) * m + r
                        apool = insert(ah, at, apool, ameta, key, i, xv, code, counters)
                if min(xv, hv) < inf:
                    val, src = (xv, code) if xv <= hv else (hv, hp)
                    for dest in range(q, n):
                        key = (q * n + dest) * m + r
                        bpool = insert(bh, bt, bpool, bmeta, key, j, val, src, counters)
    return X, parents, counters, H


def solve(pre, method, trace=False):
    args = tuple(pre[k] for k in ('sa', 'sb', 'LA', 'LB', 'fc'))
    raw = baseline(*args) if method == 'baseline' else improved(*args, trace)
    return decode(pre, method, raw, trace)


def decode(pre, method, raw, trace=False):
    """Output reconstruction, timed separately by the external runner."""
    X, parents, counters, H = raw
    m, n = pre['fc'].shape
    na, nb = len(pre['sa']), len(pre['sb'])
    names = BASE_COUNTERS if method == 'baseline' else WINDOW_COUNTERS
    counts = dict(zip(names, map(int, counters)))
    counts['total'] = int(counters.sum(dtype=np.int64))
    k = None
    indices_a, indices_b, coupling = [], [], []
    if na and nb:
        terminal = X[-m:]
        finite = [r for r in range(m) if terminal[r] < n + 1]
        if finite:
            r = min(finite, key=lambda r: (max(r + 1, int(terminal[r])), r))
            k = max(r + 1, int(terminal[r]))
            code = ((na - 1) * nb + nb - 1) * m + r
            path = []
            while code >= 0:
                pair = code // m
                a, b = pair // nb, pair % nb
                path.append((int(pre['sa'][a, 1]), int(pre['sb'][b, 1])))
                code = int(parents[code])
            for p, q in reversed(path):
                if not indices_a or indices_a[-1] != p:
                    indices_a.append(p)
                if not indices_b or indices_b[-1] != q:
                    indices_b.append(q)
                pair = [len(indices_a) - 1, len(indices_b) - 1]
                if not coupling or coupling[-1] != pair:
                    coupling.append(pair)
            if pre['swapped']:
                indices_a, indices_b = indices_b, indices_a
                coupling = [c[::-1] for c in coupling]
    result = dict(status='optimal' if k is not None else 'infeasible', k=k, method=method,
                  indices_A=indices_a, indices_B=indices_b, coupling=coupling,
                  group_a=pre['group_a'] | {'k': k}, group_b=pre['group_b'], group_c=counts)
    if trace:
        result.update(X=X, H=H, parents=parents)
    return result
