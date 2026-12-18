"""
Mosaic of failure rate vs time for all 500 fibers of one petal (nevis-v2).
Port of bao_jr/dr3-matterhorn-checks/all-fibers-vs-time/plot_petal_mosaic.py.

Each panel: fiber failure rate (red), survey avg (gray), model prediction
(dark dashed), CCD swaps for the petal, masked windows from
nevis-v2test/unique_badfibers_time-dependent.txt (gold).
Panel title: fiber, exact NSIG; red bold = flagged (NSIG <= -4);
"[L]" = in the current bad list ("[L*]" always masked).

Usage:  python plot_petal_mosaic.py --petal 0 [--tracer LRG] [--lrgveto]
        python plot_petal_mosaic.py --all [--tracer LRG] [--lrgveto]
Output: petal_mosaic/<tracer>[_lrgveto]_petal<N>_mosaic.{png,pdf}

Authors: James Rohlf and Claude Opus 5.5
Last revised: 2026-12-10
"""
import argparse
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from timeplot_common import TracerObs, binned, decorate, year_axis, read_badlist, TRACER_COLOR

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'petal_mosaic')
NBINS, NCOL, NROW = 32, 5, 100

ap = argparse.ArgumentParser()
ap.add_argument('--petal', type=int, default=0)
ap.add_argument('--all', action='store_true')
ap.add_argument('--tracer', default='LRG')
ap.add_argument('--lrgveto', action='store_true')
args = ap.parse_args()
os.makedirs(OUT, exist_ok=True)

o = TracerObs(args.tracer, veto=args.lrgveto)
bad = read_badlist()
bins = np.linspace(o.mjd.min(), o.mjd.max() + 1, NBINS + 1)
bc = 0.5 * (bins[:-1] + bins[1:])
sf, se = o.survey(bins)
col = TRACER_COLOR[args.tracer]

for petal in (range(10) if args.all else [args.petal]):
    fibers = range(500 * petal, 500 * (petal + 1))
    nflag = sum(f in o.flagged for f in fibers)
    fig, axes = plt.subplots(NROW, NCOL, figsize=(NCOL * 2.5, NROW * 2.0), squeeze=False, sharex=True)
    fig.suptitle(f'nevis-v2 {o.name} petal {petal} - all 500 fibers - failure rate vs time   '
                 f'({nflag} flagged)\nred title = flagged NSIG<=-4 | [L] in current bad list, [L*] always masked | '
                 'gray: survey avg | dark dashed: model | CCD swaps b/r/z = blue/red/purple | gold: masked window',
                 fontsize=10, y=1.002)
    for i, fib in enumerate(fibers):
        ax = axes[i // NCOL, i % NCOL]
        mjd, fail, pfail = o.get(fib)
        ns = o.nsig.get(fib, np.nan)
        win = bad.get(fib)
        lt = '' if win is None else (' [L*]' if not win else ' [L]')
        isflag = fib in o.flagged
        ax.set_title(f'fib {fib}' + (f' σ={ns:.1f}' if np.isfinite(ns) else '') + lt, fontsize=5, pad=2,
                     color='red' if isflag else 'black', fontweight='bold' if isflag else 'normal')
        ax.tick_params(labelsize=4)
        if len(mjd) < 5:
            ax.text(0.5, 0.5, 'no data', ha='center', va='center', transform=ax.transAxes,
                    fontsize=5, color='gray')
            continue
        f, e, m = binned(mjd, fail, pfail, bins)
        ok = np.isfinite(f)
        sok = np.isfinite(sf) & ok
        ax.fill_between(bc[sok], (sf - se)[sok], (sf + se)[sok], color='k', alpha=0.10, lw=0)
        ax.plot(bc[sok], sf[sok], color='k', lw=0.5, alpha=0.25)
        ax.plot(bc[ok], m[ok], color='k', lw=0.8, ls='--', alpha=0.55)
        ax.errorbar(bc[ok], f[ok], yerr=e[ok], fmt='o-', color=col, ms=1.8, lw=0.9,
                    capsize=1.0, elinewidth=0.5)
        ax.set_ylim(bottom=0)
        ax.set_ylabel('fail', fontsize=4)
        decorate(ax, petal, bins[0], bins[-1], windows=win, lw_swap=0.7, label_swaps=False)
    for c in range(NCOL):
        year_axis(axes[0, c], bins[0], bins[-1], fs=4, length=6)
    axes[0, 0].set_xlim(bins[0], bins[-1])
    fig.tight_layout()
    stem = os.path.join(OUT, f'{args.tracer}{o.tag}_petal{petal}_mosaic')
    fig.savefig(stem + '.png', dpi=100, bbox_inches='tight')
    fig.savefig(stem + '.pdf', bbox_inches='tight')
    plt.close(fig)
    print('saved', stem + '.{png,pdf}', flush=True)
