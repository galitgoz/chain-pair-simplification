"""The synthetic illustration of Section 7.4 of the thesis: five pairs of planar
curves with 14 vertices each, the number of auxiliary points added to each
curve, and a sampled lower bound on the packedness of each curve.

    python synthetic.py

prints Table 7.5 and writes figures/cpacked_auxiliary_points_demo.pdf (Figure 7.7).
Only the auxiliary-point construction is run; no simplification is computed.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt                      # noqa: E402
import numpy as np                                   # noqa: E402
from matplotlib.lines import Line2D                  # noqa: E402
from matplotlib.patches import Circle                # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / 'src'))
from cps_paper_algorithms import EPS, extended_curve     # noqa: E402

CFG = dict(seed=20260924, n_vertices=14, extent=2.0, noise_sigma=0.018,
           pair_offset=[0.018, -0.060], alpha=0.5,
           circle_vertices={'Open arc': 7, 'Nearly circular': 8, 'Spiral': 7,
                            'Dense crossings': 7, 'Repeated backtracking': 6},
           arc_angles=[np.deg2rad(225), np.deg2rad(-15)], arc_left_tail=1.4,
           backtrack_positions=[-1.0, 1.0, -0.91, 0.91, -0.82, 0.82, -0.73,
                                0.73, -0.64, 0.64, -0.55, 0.55, -0.46, 0.46],
           backtrack_angle=np.deg2rad(-20), backtrack_wiggle=0.012,
           shape_controls={
               'Nearly circular': [[-1, -.05], [-.88, .55], [-.45, .97], [.1, 1.1],
                                   [.6, .96], [.94, .5], [1, .02], [.87, -.43], [.48, -.68], [.08, -.75],
                                   [-.28, -.61], [-.5, -.3], [-.55, .05], [-.37, .36]],
               'Spiral': [[0, 1.3], [.95, .75], [.95, -.65], [0, -1.2], [-.95, -.45],
                          [-.75, .72], [.3, 1.08], [.86, .35], [.52, -.68], [-.2, -.8],
                          [-.7, -.13], [-.34, .59], [.29, .6], [.53, -.1]],
               'Dense crossings': [[-.95, .46], [.98, .68], [-.76, -.08], [.53, -.77],
                                   [.64, .97], [-.44, .10], [.84, -.38], [-.52, -.62], [-.03, .98],
                                   [.77, -.81], [-.34, .92], [-.19, -.68], [-.66, .43], [.83, .04]]},
           frame_padding=0.10, center_edge_subdivisions=4, center_grid_side=13,
           radius_count=100, radius_min_fraction=0.005, radius_max_fraction=1.5)
ORDER = ('Open arc', 'Nearly circular', 'Spiral', 'Dense crossings', 'Repeated backtracking')
NAMES = ('Open arc', 'Inward curl', 'Polygonal spiral', 'Dense crossings', 'Repeated backtracking')
BLUE, ORANGE = '#0072B2', '#D55E00'


def make_inputs(cfg):
    """Curve A of each pair, scaled to a bounding box with longest side 2, and its perturbation B."""
    n = cfg['n_vertices']
    angles = np.linspace(*cfg['arc_angles'], n)
    arc = np.column_stack((np.cos(angles), np.sin(angles)))
    left_tail = (arc[:, 0] < 0) & (arc[:, 1] < 0)
    arc[left_tail, 1] *= cfg['arc_left_tail']
    raw = {'Open arc': arc}
    raw.update({name: np.asarray(points, float) for name, points in cfg['shape_controls'].items()})
    longitudinal = np.asarray(cfg['backtrack_positions'])
    transverse = cfg['backtrack_wiggle'] * np.sin(np.arange(n) * 1.7)
    angle = cfg['backtrack_angle']
    direction = np.array([np.cos(angle), np.sin(angle)])
    normal = np.array([-np.sin(angle), np.cos(angle)])
    raw['Repeated backtracking'] = longitudinal[:, None] * direction + transverse[:, None] * normal
    rng = np.random.default_rng(cfg['seed'])
    pairs = {}
    for name, P in raw.items():
        midpoint = (P.max(0) + P.min(0)) / 2
        A = (P - midpoint) * cfg['extent'] / np.ptp(P, axis=0).max()
        B = A + np.asarray(cfg['pair_offset']) + rng.normal(0, cfg['noise_sigma'], A.shape)
        pairs[name] = dict(A=A, B=B, circle_vertex=cfg['circle_vertices'][name])
    return {name: pairs[name] for name in ORDER}


def circle_intersections(P, radius, center):
    """Points where the circle of the given radius around the vertex P[center] crosses P."""
    found = []
    for edge, (a, b) in enumerate(zip(P[:-1], P[1:])):
        v = b - a
        aa = float(v @ v)
        q = a - P[center]
        middle = -float(q @ v) / aa
        slack = radius ** 2 - float((q + middle * v) @ (q + middle * v))
        if slack < -1e-10:
            continue
        half = np.sqrt(max(0.0, slack) / aa)
        for t in (middle - half, middle + half):
            if EPS < t < 1 - EPS:
                found.append((edge + t, a + t * v))
    found.sort(key=lambda item: item[0])
    points, previous = [], -np.inf
    for parameter, x in found:
        if parameter - previous > 1e-10:
            points.append(x)
            previous = parameter
    return np.array(points)


def sampled_packedness(P):
    """Lower bound on the packedness of P: the maximum of len(P in D(x, r)) / r over sampled balls.
    Centers: the vertices, four points on each edge, and a 13 x 13 grid on the bounding box.
    Radii: 100 values, geometrically spaced between 0.005 and 1.5 times the diagonal of the box."""
    fractions = np.arange(CFG['center_edge_subdivisions']) / CFG['center_edge_subdivisions']
    along = (P[:-1, None, :] + fractions[None, :, None] * np.diff(P, axis=0)[:, None, :]).reshape(-1, 2)
    gx = np.linspace(P[:, 0].min(), P[:, 0].max(), CFG['center_grid_side'])
    gy = np.linspace(P[:, 1].min(), P[:, 1].max(), CFG['center_grid_side'])
    centers = np.unique(np.vstack([P, along, np.array(np.meshgrid(gx, gy)).reshape(2, -1).T]), axis=0)
    radii = np.linalg.norm(np.ptp(P, axis=0)) * np.geomspace(CFG['radius_min_fraction'], CFG['radius_max_fraction'],
                                                             CFG['radius_count'])
    lengths = np.zeros((len(centers), len(radii)))
    for a, b in zip(P[:-1], P[1:]):
        v = b - a
        aa = float(v @ v)
        q = a - centers
        middle = -(q @ v) / aa
        perpendicular = q + middle[:, None] * v
        slack = radii[None, :] ** 2 - np.sum(perpendicular ** 2, axis=1)[:, None]
        half = np.sqrt(np.maximum(slack, 0) / aa)
        low, high = np.maximum(0, middle[:, None] - half), np.minimum(1, middle[:, None] + half)
        lengths += np.where(slack >= 0, np.maximum(0, high - low), 0) * np.sqrt(aa)
    return float((lengths / radii[None, :]).max())


def measure(pairs):
    for pair in pairs.values():
        for key, delta in (('A', 'delta1'), ('B', 'delta2')):
            P = pair[key]
            pair[delta] = CFG['alpha'] * float(np.linalg.norm(np.diff(P, axis=0), axis=1).mean())
            X, parameters = extended_curve(P, pair[delta])
            pair['extended_' + key] = len(X)
            pair['added_' + key] = int((np.abs(parameters - np.round(parameters)) > 1e-10).sum())
            pair['c_' + key] = sampled_packedness(P)
        pair['c_pair'] = max(pair['c_A'], pair['c_B'])
        pair['marked'] = circle_intersections(pair['A'], pair['delta1'], pair['circle_vertex'])
    return pairs


def table(pairs):
    n = CFG['n_vertices']
    print('Table 7.5: auxiliary construction for the five synthetic pairs, m = n = 14\n')
    print(f"{'Geometry':22} {'c_pair':>7} {'a_A/m':>6} {'a_B/n':>6} {'added to A':>11} {'added to B':>11}")
    for name, pair in zip(NAMES, pairs.values()):
        print(f"{name:22} {pair['c_pair']:7.2f} {pair['added_A'] / n:6.2f} {pair['added_B'] / n:6.2f} "
              f"{pair['added_A']:11} {pair['added_B']:11}")
    last = list(pairs.values())[-1]
    print(f"\nRepeated backtracking: sampled packedness {last['c_pair']:.6f}; upper bound for a 14-vertex curve: {2 * (n - 1)}")


def figure(pairs):
    width_mm, height_mm = 166, 70
    plt.rcdefaults()
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8, 'mathtext.fontset': 'dejavusans',
                         'pdf.fonttype': 42, 'ps.fonttype': 42,
                         'figure.facecolor': 'white', 'axes.facecolor': 'white'})
    fig = plt.figure(figsize=(width_mm / 25.4, height_mm / 25.4))
    left, right, gap = 0.012, 0.012, 0.017
    panel_width = (1 - left - right - 4 * gap) / 5
    panel_height = panel_width * width_mm / height_mm
    axes = [fig.add_axes([left + i * (panel_width + gap), .40, panel_width, panel_height]) for i in range(5)]
    titles = ['Open\narc', 'Inward\ncurl', 'Polygonal\nspiral', 'Dense\ncrossings', 'Repeated\nbacktracking']
    for ax, (name, pair), title in zip(axes, pairs.items(), titles):
        for key, color in (('A', BLUE), ('B', ORANGE)):
            P = pair[key]
            ax.plot(P[:, 0], P[:, 1], '-o', color=color, lw=.7, markersize=2.1,
                    markeredgecolor='white', markeredgewidth=.3, zorder=2)
        ax.set_aspect('equal', adjustable='box')
        ax.set_box_aspect(1)
        ax.set_xticks([])
        ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_color('#dddddd')
            spine.set_linewidth(.5)
        center = pair['A'][pair['circle_vertex']]
        ax.add_patch(Circle(center, pair['delta1'], fill=False, edgecolor='0.4', ls='--', lw=.65, zorder=3))
        ax.scatter(*center, c='black', s=9, zorder=6)
        marked = pair['marked']
        ax.scatter(marked[:, 0], marked[:, 1], s=11, facecolors='white', edgecolors='black', linewidths=.55, zorder=5)
        points = np.vstack([pair['A'], pair['B'], center - pair['delta1'], center + pair['delta1']])
        low, high = points.min(0), points.max(0)
        mid, half = (low + high) / 2, (high - low).max() / 2 * (1 + CFG['frame_padding'])
        ax.set(xlim=(mid[0] - half, mid[0] + half), ylim=(mid[1] - half, mid[1] + half))
        ax.set_title(title + '\n' + rf"$\hat c_{{\mathrm{{pair}}}}={pair['c_pair']:.2f}$", fontsize=8, pad=5, linespacing=1.15)
        label = f'{len(marked)} intersections' + ('\n(overlapping)' if name == 'Repeated backtracking' else '')
        ax.text(.5, -.12, rf"$|A^*|={pair['extended_A']}$" + '\n' + rf"$|B^*|={pair['extended_B']}$" + '\n' + label,
                transform=ax.transAxes, ha='center', va='top', fontsize=8, linespacing=1.4)
    legend = [Line2D([], [], color=BLUE, marker='o', ms=2.5, lw=.7, label='A'),
              Line2D([], [], color=ORANGE, marker='o', ms=2.5, lw=.7, label='B'),
              Line2D([], [], color='.4', ls='--', lw=.65, label=r'Fidelity circle ($\delta_1$)'),
              Line2D([], [], color='black', marker='o', ls='', ms=3, label='Center on A'),
              Line2D([], [], color='black', marker='o', mfc='white', ls='', ms=3.3, label='Intersections on A')]
    fig.legend(handles=legend, loc='lower center', bbox_to_anchor=(.5, .015), ncol=5, frameon=False,
               fontsize=8, handlelength=1.5, columnspacing=.9)
    (HERE / 'figures').mkdir(exist_ok=True)
    fig.savefig(HERE / 'figures/cpacked_auxiliary_points_demo.pdf')
    plt.close(fig)
    print('\nwrote figures/cpacked_auxiliary_points_demo.pdf')


if __name__ == '__main__':
    data = measure(make_inputs(CFG))
    table(data)
    figure(data)
