"""Preprocessing for the CPS-2F dynamic program (Chapter 3 and Section 5.4 of the thesis).

Extended curves, the cutoffs of the fidelity tests, and the active single-curve
states, in O(m^2 m*) time per curve. Comparisons with a threshold use leq, with
tolerance TOL = 1e-10; extended_curve and ball_segment_interval use their own
tolerances (1e-9, 1e-10 and 1e-24) as defined in their modules.
"""
import common  # noqa: F401  (sets single-threaded execution)
import numpy as np
from numba import njit
from curve_algorithms import ball_segment_interval, TOL
from cps_paper_algorithms import extended_curve


@njit(cache=True)
def leq(a, b):
    return a <= b + TOL


@njit(cache=True)
def endpoint_mask(X, P, delta):
    result = np.empty((len(X), len(P)), np.bool_)
    for i in range(len(X)):
        for p in range(len(P)):
            result[i, p] = leq(np.linalg.norm(X[i] - P[p]), delta)
    return result


@njit(cache=True)
def cutoffs(P, X, delta):
    """Cutoffs of the fidelity tests (Section 5.4.2 of the thesis).

    L[p, q, j] is the smallest index i such that the subcurve X[i..j] of the
    extended curve is within Fréchet distance delta of the segment P[p]P[q], or
    -1 if there is no such i.
    """
    m, h = len(P), len(X)
    L = np.full((m, m, h), -1, np.int32)
    pos = np.empty(h, np.int32)
    val = np.empty(h, np.float64)
    starts = np.empty(h, np.int32)
    calls = np.int64(0)
    for p in range(m):
        for q in range(p, m):
            head = tail = sh = st = b = 0
            for j in range(h):
                lo, hi = ball_segment_interval(P[p], P[q], X[j], delta)
                calls += 1
                if not np.isfinite(lo) or not leq(lo, hi):
                    head = tail = sh = st = 0
                    b = j + 1
                    continue
                while tail > head and val[tail - 1] <= lo:
                    tail -= 1
                pos[tail], val[tail] = j, lo
                tail += 1
                while head < tail and not leq(val[head], hi):
                    b = pos[head] + 1
                    head += 1
                if leq(lo, 0.):
                    starts[st] = j
                    st += 1
                while sh < st and starts[sh] < b:
                    sh += 1
                if leq(1., hi) and sh < st:
                    L[p, q, j] = starts[sh]
    return L, calls


@njit(cache=True)
def active_states(mask, L):
    """States (i, p) on a path from the first to the last state of the single-curve
    graph, found by a forward and a backward sweep without enumerating edges."""
    h, m = mask.shape
    forward = np.zeros((h, m), np.bool_)
    backward = np.zeros((h, m), np.bool_)
    latest = np.full(m, -1, np.int32)
    earliest = np.full(m, h, np.int32)
    for i in range(h):
        for p in range(m):
            if not mask[i, p]:
                continue
            ok = i == 0 and p == 0
            for pp in range(p + 1):
                lo = L[pp, p, i]
                if lo >= 0 and latest[pp] >= lo:
                    ok = True
            forward[i, p] = ok
            if ok:
                latest[p] = i
    for i in range(h - 1, -1, -1):
        for p in range(m - 1, -1, -1):
            if not mask[i, p]:
                continue
            ok = (i == h - 1 and p == m - 1) or earliest[p] <= i
            backward[i, p] = ok
            if ok:
                for pp in range(p + 1):
                    lo = L[pp, p, i]
                    if lo >= 0:
                        earliest[pp] = min(earliest[pp], lo)
    return forward & backward, forward, backward


@njit(cache=True)
def chain_edge_counts(active, L):
    """Active edges by original start/end pin, including identity edges."""
    h, m = active.shape
    prefix = np.zeros((h + 1, m), np.int64)
    for i in range(h):
        for p in range(m):
            prefix[i + 1, p] = prefix[i, p] + active[i, p]
    E = np.zeros((m, m), np.int64)
    for j in range(h):
        for q in range(m):
            if active[j, q]:
                for p in range(q + 1):
                    lo = L[p, q, j]
                    if lo >= 0:
                        E[p, q] += prefix[j + 1, p] - prefix[lo, p]
                    # Holding a chain state is a combinatorial identity edge.
                    # chain_graph inserts it unconditionally for active states.
                    # A sphere-root rounding error can make the zero-segment
                    # interval empty even though the endpoint mask accepts it.
                    if p == q and lo < 0:
                        E[p, q] += 1
    return E


@njit(cache=True)
def product_counts(EA, EB, fc, aa, bb):
    m, n = fc.shape
    configurations = np.int64(0)
    same = np.int64(0)
    advance = np.int64(0)
    for p in range(m):
        for q in range(n):
            if fc[p, q]:
                configurations += aa[p] * bb[q]
                for pp in range(p + 1):
                    for qq in range(q + 1):
                        if fc[pp, qq]:
                            edges = EA[pp, p] * EB[qq, q]
                            if pp == p:
                                same += edges
                            else:
                                advance += edges
    return configurations, same - configurations, advance


def prepare(A, B, d1, d2, d3):
    A, B = np.ascontiguousarray(A, dtype=float), np.ascontiguousarray(B, dtype=float)
    if min(len(A), len(B)) < 2 or A.shape[1] != B.shape[1]:
        raise ValueError('Two curves with at least two vertices in the same dimension are required')
    swapped = len(A) > len(B)
    if swapped:
        A, B, d1, d2 = B, A, d2, d1
    AX, at = extended_curve(A, d1)
    BX, bt = extended_curve(B, d2)
    fa, fb, fc = endpoint_mask(AX, A, d1), endpoint_mask(BX, B, d2), endpoint_mask(A, B, d3)
    LA, ca = cutoffs(A, AX, d1)
    LB, cb = cutoffs(B, BX, d2)
    aa, af, ab = active_states(fa, LA)
    bb, bf, bback = active_states(fb, LB)
    EA, EB = chain_edge_counts(aa, LA), chain_edge_counts(bb, LB)
    valid, same, advance = product_counts(EA, EB, fc, aa.sum(axis=0), bb.sum(axis=0))
    m, n = len(A), len(B)
    group_a = dict(m=m, n=n, m_star=len(AX), n_star=len(BX),
                   active_A=int(aa.sum()), active_B=int(bb.sum()), valid_active_configurations=int(valid),
                   chain_edges_A=int(EA.sum()), chain_edges_B=int(EB.sum()),
                   product_edges_same_A_pin=int(same), product_edges_advance_A_pin=int(advance))
    return dict(A=A, B=B, AX=AX, BX=BX, at=at, bt=bt, fa=fa, fb=fb, fc=fc,
                LA=LA, LB=LB, aa=aa, bb=bb, af=af, ab=ab, bf=bf, bback=bback,
                sa=np.asarray(np.argwhere(aa), dtype=np.int64),
                sb=np.asarray(np.argwhere(bb), dtype=np.int64), EA=EA, EB=EB,
                d=(d1, d2, d3), swapped=swapped, tolerance=float(TOL), group_a=group_a,
                group_b=dict(ball_segment_interval=int(ca + cb),
                             point_to_point_distances=len(AX)*m + len(BX)*n + m*n))
