"""Figures 7.1 to 7.6 of the thesis, drawn from the recorded results only.
No solver is called.

    python figures.py

writes to figures/:

    thesis_coupling.pdf            Figure 7.1  coupling achieved by IC; increase of k under coupling
    thesis_coupling_pairs_v2.pdf   Figure 7.2  achieved coupling and output size on individual pairs
    exp_examples.pdf               Figure 7.3  example outputs: IC and CPS-2F; CPS-2F and CPS-3F
    thesis_examples_pairs.pdf      Figure 7.4  the pairs H7 and H15: output of IC and of CPS-2F
    thesis_alpha_sweep.pdf         Figure 7.5  vertices removed as a function of alpha
    thesis_extended_curves.pdf     Figure 7.6  size of the extended curves; packedness

The data of each figure is computed by the function data_<name> below and
drawn by plot_<name>.
"""
import csv
import logging
import math

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt                      # noqa: E402
import numpy as np                                   # noqa: E402
from matplotlib.ticker import MaxNLocator            # noqa: E402

import report                                        # noqa: E402
from report import ALPHAS, HERE, METHODS, removed, select, summary    # noqa: E402

OUT = HERE / 'figures'
logging.getLogger('fontTools').setLevel(logging.ERROR)
STYLES = [('o', '-', '#56B4E9'), ('s', '--', '#E69F00'), ('^', '-.', '#0072B2'), ('D', ':', '#D55E00')]
EXAMPLES = ('H7', 'H15')
METHOD_EXAMPLES = (('AL031854__AL011991', 0.5, 'IC'), ('AL031854__AL011991', 0.5, 'CPS-2F'),
                   ('EP111954__EP021984', 1.0, 'CPS-2F'), ('EP111954__EP021984', 1.0, 'CPS-3F'))


def style():
    plt.rcdefaults()
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8, 'axes.labelsize': 8,
                         'axes.titlesize': 9, 'legend.fontsize': 7, 'pdf.fonttype': 42, 'ps.fonttype': 42,
                         'axes.spines.top': False, 'axes.spines.right': False,
                         'axes.facecolor': 'white', 'savefig.facecolor': 'white'})


def save(fig, name):
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / (name + '.pdf'))
    plt.close(fig)
    print('wrote', (OUT / (name + '.pdf')).relative_to(HERE))


# ------------------------------------------------------------------ Figure 7.1

def data_coupling(thesis, pairs):
    """Left: d_dF(outputs of IC) / delta3 at alpha = 0.5, counted in intervals (a, a + 0.25].
    Right: for each alpha, the number of pairs with k(CPS-2F) - k(IC) = 0, 1, 2."""
    ratio = np.array([thesis[p, 0.5, 'IC']['dDF'] / pairs[p]['delta3'] for p in pairs])
    edges = np.arange(math.floor(ratio.min() / .25), math.ceil(ratio.max() / .25) + 1) * .25
    hist = np.bincount(np.digitize(ratio, edges, right=True) - 1, minlength=len(edges) - 1)
    gaps = [report.counts((thesis[p, a, 'CPS-2F']['k'] - thesis[p, a, 'IC']['k'] for p in pairs), (0, 1, 2))
            for a in ALPHAS]
    return dict(bin_edges=edges.tolist(), counts=hist.tolist(), gaps=gaps)


def plot_coupling(data):
    style()
    fig, (left, right) = plt.subplots(1, 2, figsize=(15 / 2.54, 7.5 / 2.54))
    edges, counts = np.array(data['bin_edges']), np.array(data['counts'])
    below = edges[1:] <= 1
    left.bar(edges[:-1][below], counts[below], width=.25, align='edge',
             color='white', edgecolor='.15', linewidth=.5, hatch='////')
    left.bar(edges[:-1][~below], counts[~below], width=.25, align='edge',
             color='#56B4E9', edgecolor='.15', linewidth=.5)
    left.axvline(1, color='black', ls='--', lw=.9, label='Coupling threshold')
    left.set(title=r'Coupling achieved by IC ($\alpha=0.5$)', xlabel=r'Achieved coupling / $\delta_3$',
             ylabel='Pairs', xlim=(min(.5, edges[0] - .1), edges[-1] + .1), ylim=(0, max(counts) * 1.25))
    left.set_xticks(np.arange(1, math.ceil(edges[-1]) + 1))
    left.yaxis.set_major_locator(MaxNLocator(integer=True, nbins=5))
    left.legend(frameon=False, loc='upper right', fontsize=6.5)
    x, w = np.arange(4), .24
    for gap, color, hatch in [(0, '#0072B2', ''), (1, '#56B4E9', '//'), (2, '#F0E442', 'xx')]:
        v = [g[gap] for g in data['gaps']]
        bars = right.bar(x + (gap - 1) * w, v, w * .92, color=color, edgecolor='.15',
                         linewidth=.5, hatch=hatch, label=f'+{gap}')
        right.bar_label(bars, labels=[str(n) for n in v], padding=2, fontsize=6.1)
    right.set_xticks(x, ['0.25', '0.5', '1', '2'])
    right.set(title=r'Increase of $k$ under coupling', xlabel=r'Fidelity multiplier $\alpha$',
              ylabel='Pairs', ylim=(0, 2400))
    right.yaxis.set_major_locator(MaxNLocator(integer=True, nbins=5))
    right.legend(ncol=3, frameon=False, loc='upper center', bbox_to_anchor=(.5, -.30),
                 handlelength=1.1, columnspacing=1.1)
    fig.subplots_adjust(left=.085, right=.985, top=.88, bottom=.29, wspace=.40)
    save(fig, 'thesis_coupling')


# ------------------------------------------------------------------ Figure 7.2

def data_pairs(thesis, pairs):
    """IC and CPS-2F at alpha = 0.5 on the pairs P1..P14 and H1..H33: output size k and
    achieved coupling d_dF(outputs) / delta3."""
    rows = {}
    with (HERE / 'results/protein_coupling.csv').open(newline='') as f:
        for r in csv.DictReader(f):
            entry = rows.setdefault(r['alias'], dict(alias=r['alias'], pair=r['pair'], group='protein'))
            entry[r['method']] = dict(k=int(r['k']), ratio=float(r['output_dDF']) / float(r['delta3']))
    for name, p in pairs.items():
        if p['alias']:
            rows[p['alias']] = dict(alias=p['alias'], pair=name, group='hurricane', **{
                m: dict(k=thesis[name, 0.5, m]['k'], ratio=thesis[name, 0.5, m]['dDF'] / p['delta3'])
                for m in ('IC', 'CPS-2F')})
    ordered = sorted(rows.values(), key=lambda r: (r['group'] != 'protein', int(r['alias'][1:])))
    assert [r['alias'] for r in ordered] == [f'P{i}' for i in range(1, 15)] + [f'H{i}' for i in range(1, 34)]
    for r in ordered:
        r['gap'] = r['CPS-2F']['k'] - r['IC']['k']
    return ordered


def plot_pairs(rows):
    style()
    protein = [p for p in rows if p['group'] == 'protein']
    hurricanes = [p for p in rows if p['group'] == 'hurricane']
    groups = [('Proteins (14 pairs)', protein)] + [
        (f'Hurricanes (H{1 + i * 11}-H{11 + i * 11})', hurricanes[i * 11:(i + 1) * 11]) for i in range(3)]
    fig, axes = plt.subplots(4, 2, figsize=(15 / 2.54, 16.5 / 2.54))
    fig.subplots_adjust(left=.10, right=.985, bottom=.075, top=.90, hspace=1.02, wspace=.32)
    ymax = max(p[m]['ratio'] for p in rows for m in ('IC', 'CPS-2F'))
    kmax = max(p[m]['k'] for p in rows for m in ('IC', 'CPS-2F'))
    for row, (title, points) in enumerate(groups):
        left, right = axes[row]
        x, w = np.arange(len(points)), .38
        for method, offset, color in [('IC', -w / 2, '#56B4E9'), ('CPS-2F', w / 2, '#0072B2')]:
            left.bar(x + offset, [p[method]['ratio'] for p in points], w, color=color, label=method, zorder=3)
            right.bar(x + offset, [p[method]['k'] for p in points], w, color=color, zorder=3)
        left.axhline(1, color='black', ls='--', lw=.9, label='Coupling threshold', zorder=4)
        left.set(title='Achieved coupling', ylabel=r'Coupling / $\delta_3$', ylim=(0, ymax * 1.18))
        right.set(title='Output size', ylabel=r'$k$', ylim=(0, kmax + 3))
        for i, p in enumerate(points):
            if p['gap'] in (1, 2):
                right.annotate(f"+{p['gap']}", (i + w / 2, p['CPS-2F']['k']), xytext=(0, 3),
                               textcoords='offset points', ha='center', fontsize=7)
        for ax in (left, right):
            ax.set_xticks(x, [p['alias'] for p in points], fontsize=5.2 if row == 0 else 6.1)
            ax.tick_params(axis='y', labelsize=7)
            ax.yaxis.set_major_locator(MaxNLocator(integer=True, nbins=4))
            ax.set_axisbelow(True)
            ax.grid(axis='y', color='.88', lw=.5)
            ax.margins(x=.02)
        fig.text(.54, left.get_position().y1 + .048, title, ha='center', fontsize=9, weight='bold')
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower center', bbox_to_anchor=(.5, .012), ncol=3, frameon=False)
    save(fig, 'thesis_coupling_pairs_v2')


# ------------------------------------------------------------------ Figure 7.3

def data_method_examples(thesis, pairs):
    """Four panels: a pair, a threshold and a method each. The dotted segment joins the two
    output vertices that realize the discrete Frechet distance between the outputs: for IC, the
    pair of output vertices at that distance; for the CPS methods, the bottleneck of the
    returned coupling."""
    tracks = np.load(HERE / 'data/thesis_hurricane_tracks.npz')
    panels = []
    for name, alpha, method in METHOD_EXAMPLES:
        p, e = pairs[name], thesis[name, alpha, method]
        A, B = (np.asarray(tracks[t], float) for t in name.split('__'))
        U, V = A[e['indices_A']], B[e['indices_B']]
        if method == 'IC':
            distances = np.linalg.norm(U[:, None] - V[None], axis=2)
            hits = np.argwhere(np.isclose(distances, e['dDF'], rtol=1e-12, atol=1e-9))
            assert len(hits) == 1, name
            i, j = hits[0]
        else:
            path = np.asarray(e['coupling'], dtype=int)
            distances = np.linalg.norm(U[path[:, 0]] - V[path[:, 1]], axis=1)
            assert np.isclose(distances.max(), e['dDF'], rtol=1e-12, atol=1e-9), name
            i, j = path[np.argmax(distances)]
        panels.append(dict(pair=name, alpha=alpha, method=method, A=A, B=B, output_A=U, output_B=V,
                           kA=e['kA'], kB=e['kB'], k=e['k'], dDF=e['dDF'], delta3=p['delta3'],
                           delta1=alpha * p['mean_edge_A'], delta2=alpha * p['mean_edge_B'],
                           segment=np.array([U[i], V[j]])))
    return panels


def plot_method_examples(panels):
    style()
    fig, axes = plt.subplots(2, 2, figsize=(15 / 2.54, 13.4 / 2.54))
    for ax, r, letter in zip(axes.flat, panels, 'abcd'):
        for curve, output, color, marker, line, label in [(r['A'], r['output_A'], '#0072B2', 'o', '-', 'A'),
                                                          (r['B'], r['output_B'], '#D55E00', 's', '--', 'B')]:
            ax.plot(curve[:, 0], curve[:, 1], color=color, lw=.65, alpha=.35, linestyle=line, label=f'{label} input')
            ax.plot(output[:, 0], output[:, 1], color=color, marker=marker, ms=2.3,
                    markerfacecolor='white' if label == 'B' else color, markeredgewidth=.55, lw=1.05,
                    linestyle=line, label=f"{label}' output")
        ax.plot(r['segment'][:, 0], r['segment'][:, 1], color='black', ls=':', lw=1.05, label='Output coupling bottleneck')
        ax.set_title(f"({letter}) {r['pair']}, \u03b1 = {r['alpha']:g}\n{r['method']}: "
                     + rf"$|A'|={r['kA']},\ |B'|={r['kB']},\ k={r['k']}$"
                     + '\n' + rf"$d_{{\mathrm{{dF}}}}={r['dDF']:.2f}$ km; $\delta_3={r['delta3']:.2f}$ km"
                     + '\n' + rf"$\delta_1={r['delta1']:.2f}$ km; $\delta_2={r['delta2']:.2f}$ km", fontsize=7.5, pad=8)
        ax.set_aspect('equal', adjustable='datalim')
        ax.set_xlabel('Basin-frame x (km)')
        ax.set_ylabel('Basin-frame y (km)')
        ax.tick_params(labelsize=7)
        ax.ticklabel_format(axis='both', style='plain', useOffset=False)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower center', bbox_to_anchor=(.5, .005), frameon=False, ncol=3,
               fontsize=7, columnspacing=1.2, handlelength=2.5)
    fig.subplots_adjust(left=.105, right=.99, top=.84, bottom=.145, hspace=.95, wspace=.40)
    save(fig, 'exp_examples')


# ------------------------------------------------------------------ Figure 7.4

def data_examples(thesis, pairs):
    """Input tracks and returned simplifications of IC and CPS-2F at alpha = 0.5."""
    tracks = np.load(HERE / 'data/thesis_hurricane_tracks.npz')
    by_alias = {p['alias']: name for name, p in pairs.items() if p['alias']}
    examples = []
    for alias in EXAMPLES:
        name = by_alias[alias]
        A, B = (np.asarray(tracks[t], float) for t in name.split('__'))
        panels = []
        for method in ('IC', 'CPS-2F'):
            e = thesis[name, 0.5, method]
            panels.append(dict(method=method, k=e['k'], ratio=e['dDF'] / pairs[name]['delta3'], input_A=A, input_B=B,
                               output_A=A[e['indices_A']], output_B=B[e['indices_B']]))
        examples.append(dict(alias=alias, pair=name, panels=panels))
    return examples


def plot_examples(examples):
    style()
    fig, axes = plt.subplots(2, 2, figsize=(15 / 2.54, 13.4 / 2.54))
    for row, example in enumerate(examples):
        for ax, panel in zip(axes[row], example['panels']):
            for side, color, marker, line in [('A', '#0072B2', 'o', '-'), ('B', '#D55E00', 's', '--')]:
                curve, output = panel['input_' + side], panel['output_' + side]
                ax.plot(curve[:, 0], curve[:, 1], color=color, lw=.65, alpha=.35, ls=line, label=side + ' input')
                ax.plot(output[:, 0], output[:, 1], color=color, marker=marker, ms=2.3,
                        markerfacecolor='white' if side == 'B' else color, markeredgewidth=.55,
                        lw=1.05, ls=line, label=side + "' output")
            ax.set_title(example['alias'] + ': ' + panel['method'] + '\n'
                         + rf"$k={panel['k']}$; achieved coupling / $\delta_3={panel['ratio']:.2f}$",
                         fontsize=7.7, pad=8)
            ax.set_aspect('equal', adjustable='datalim')
            ax.set_xlabel('Basin-frame x (km)')
            ax.set_ylabel('Basin-frame y (km)')
            ax.tick_params(labelsize=7)
            ax.ticklabel_format(axis='both', style='plain', useOffset=False)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower center', bbox_to_anchor=(.5, .018), ncol=4, frameon=False,
               fontsize=7, columnspacing=1.2, handlelength=2.2)
    fig.subplots_adjust(left=.115, right=.985, top=.89, bottom=.14, hspace=.72, wspace=.43)
    save(fig, 'thesis_examples_pairs')


# ------------------------------------------------------------------ Figure 7.5

def data_sweep(timed, thesis, pairs):
    """Percentage of vertices removed: median and quartiles over the pairs, per method and alpha."""
    protein = {m: [summary(removed(r['kA'], r['kB'], r['m'], r['n']) for r in select(timed, 'protein', a, m))
                   for a in ALPHAS] for m in METHODS}
    hurricane = {m: [summary(removed(thesis[p, a, m]['kA'], thesis[p, a, m]['kB'], pairs[p]['m'], pairs[p]['n'])
                             for p in pairs) for a in ALPHAS] for m in METHODS}
    return dict(protein=protein, hurricane=hurricane)


def plot_sweep(data):
    style()
    fig, axes = plt.subplots(1, 2, figsize=(15 / 2.54, 7 / 2.54), sharey=True)
    for ax, group, title in zip(axes, ('protein', 'hurricane'), ('Proteins (14 pairs)', 'Hurricanes (2,222 pairs)')):
        for method, (marker, line, color) in zip(METHODS, STYLES):
            stats = data[group][method]
            ax.fill_between(ALPHAS, [s['q1'] for s in stats], [s['q3'] for s in stats], color=color, alpha=.12, linewidth=0)
            ax.plot(ALPHAS, [s['median'] for s in stats], marker=marker, ls=line, color=color,
                    markerfacecolor='white', ms=5.5 if method in ('IC', 'ID') else 4, lw=1.2, label=method)
        ax.set_xscale('log', base=2)
        ax.set_xticks(ALPHAS, ['0.25', '0.5', '1', '2'])
        ax.set(xlim=(.21, 2.4), ylim=(0, 100), title=title, xlabel=r'Fidelity multiplier $\alpha$')
        ax.set_yticks([0, 20, 40, 60, 80, 100])
        ax.grid(axis='y', color='.88', lw=.5)
    axes[0].set_ylabel('Vertices removed (%)')
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower center', bbox_to_anchor=(.5, .005), ncol=4, frameon=False)
    fig.subplots_adjust(left=.105, right=.985, top=.88, bottom=.29, wspace=.17)
    save(fig, 'thesis_alpha_sweep')


# ------------------------------------------------------------------ Figure 7.6

def data_extended(timed, thesis, pairs):
    """Each distinct input curve at alpha = 0.5: vertices m, extended vertices m*, packedness c."""
    pack = report.track_packedness()
    return dict(
        protein=[dict(curve=name, vertices=m, extended_vertices=e, c=report.packedness(P))
                 for name, (m, e, P) in report.protein_chains(timed).items()],
        hurricane=[dict(curve=name, vertices=m, extended_vertices=e, c=pack[name])
                   for name, (m, e) in report.hurricane_tracks(thesis, pairs, 0.5).items()])


def plot_extended(data):
    style()
    fig, (left, right) = plt.subplots(1, 2, figsize=(15 / 2.54, 7 / 2.54))
    all_m = [p['vertices'] for group in data.values() for p in group]
    lo, hi = min(12, .85 * min(all_m)), max(100, 1.08 * max(all_m))
    x = np.linspace(lo, hi, 200)
    left.plot(x, x + 2 * x * (x - 1), color='black', lw=1, label='Worst case')
    left.plot(x, 3 * x, color='.35', lw=.9, ls=':', label=r'$3m$')
    for group, label, marker, color in [('protein', 'Proteins', 's', '#CC79A7'), ('hurricane', 'Hurricanes', 'o', '#009E73')]:
        p = data[group]
        left.scatter([r['vertices'] for r in p], [r['extended_vertices'] for r in p],
                     s=11, marker=marker, zorder=3, facecolors='none', edgecolors=color, lw=.7, label=label)
        right.scatter([r['c'] for r in p], [r['extended_vertices'] / r['vertices'] for r in p],
                      s=11, marker=marker, zorder=3, facecolors='none', edgecolors=color, lw=.7)
    left.set_xscale('log')
    left.set_yscale('log')
    left.set(xlim=(lo, hi), ylim=(20, max(25000, 1.05 * (hi + 2 * hi * (hi - 1)))), xlabel=r'$m$', ylabel=r'$m^\ast$')
    left.set_xticks([15, 25, 50, 80], ['15', '25', '50', '80'])
    left.minorticks_off()
    left.set_yticks([100, 1000, 10000])
    right.set_xscale('log')
    right.set_xticks([2, 3, 5, 10, 17], ['2', '3', '5', '10', '17'])
    right.minorticks_off()
    right.set(xlim=(1.8, 19), ylim=(0, 6.5), xlabel=r'Packedness $c$', ylabel=r'$m^\ast/m$')
    right.set_yticks([0, 1, 2, 3, 4, 5, 6])
    right.grid(axis='y', color='.9', lw=.5)
    handles, labels = left.get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower center', bbox_to_anchor=(.5, .02), ncol=4,
               frameon=False, columnspacing=1.3, handletextpad=.4)
    fig.subplots_adjust(left=.10, right=.985, top=.96, bottom=.29, wspace=.36)
    save(fig, 'thesis_extended_curves')


if __name__ == '__main__':
    timed, pairs = report.load_timed(), report.load_pairs()
    print('Reading results/thesis_hurricanes_outputs.jsonl.gz ...')
    thesis = report.load_thesis(indices=True)
    plot_coupling(data_coupling(thesis, pairs))
    plot_pairs(data_pairs(thesis, pairs))
    plot_method_examples(data_method_examples(thesis, pairs))
    plot_examples(data_examples(thesis, pairs))
    plot_sweep(data_sweep(timed, thesis, pairs))
    plot_extended(data_extended(timed, thesis, pairs))
