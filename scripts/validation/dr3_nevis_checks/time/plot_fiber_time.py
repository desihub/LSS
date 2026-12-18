"""
Failure rate vs time for single fibers, one panel per tracer (nevis-v2).
Port of bao_jr/dr3-matterhorn-checks/all-fibers-vs-time/plot_fiber_time_v2.py.

Per panel: fiber failure rate in time bins (binomial errors), survey-average
failure rate (gray band), model prediction 1 - mean(P_MODEL) (dark dashed),
CCD swaps for the fiber's petal (b blue, r red, z purple), and the fiber's
masked windows in nevis-v2test/unique_badfibers_time-dependent.txt (gold).
Panel title: n obs, failures, exact Krolewski NSIG (red if flagged <= -4).

Usage:
  python plot_fiber_time.py FIBER [FIBER ...] [--tracers LRG ELG QSO BGS] [--lrgveto]
  python plot_fiber_time.py --flagged LRG [--lrgveto]   # every fiber flagged for LRG
Output: fiber_time/fiber<N>_time.png

Authors: James Rohlf and Claude Opus 5.5
Last revised: 2026-12-10
"""
import argparse
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from timeplot_common import (TracerObs, TRACER_COLOR, binned, decorate, year_axis,
                             read_badlist)

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'fiber_time')
NBINS = 32

ap = argparse.ArgumentParser()
ap.add_argument('fibers', nargs='*', type=int)
ap.add_argument('--tracers', nargs='+', default=['LRG', 'ELG', 'QSO', 'BGS'])
ap.add_argument('--lrgveto', action='store_true')
ap.add_argument('--flagged', default=None, help='plot every fiber flagged for this tracer')
args = ap.parse_args()
os.makedirs(OUT, exist_ok=True)

obs = {}
for t in args.tracers:
    print(f'loading {t} ...', flush=True)
    obs[t] = TracerObs(t, veto=args.lrgveto)
fibers = list(args.fibers)
if args.flagged:
    ref = obs.get(args.flagged) or TracerObs(args.flagged, veto=args.lrgveto)
    fibers += sorted(ref.flagged, key=lambda f: ref.nsig.get(f, 0))
bad = read_badlist()

# shared time bins across the survey (all tracers)
lo = min(o.mjd.min() for o in obs.values())
hi = max(o.mjd.max() for o in obs.values())
bins = np.linspace(lo, hi + 1, NBINS + 1)
bc = 0.5 * (bins[:-1] + bins[1:])
survey = {t: o.survey(bins) for t, o in obs.items()}

for fib in fibers:
    petal = fib // 500
    win = bad.get(fib)
    status = ('not in bad list' if win is None else
              'bad list: ALWAYS masked' if not win else
              f'bad list: {len(win)} masked window(s) (gold)')
    fig, axes = plt.subplots(len(obs), 1, figsize=(11, 3.1 * len(obs)), sharex=True, squeeze=False)
    axes = axes[:, 0]
    for ax, (t, o) in zip(axes, obs.items()):
        mjd, fail, pfail = o.get(fib)
        ns = o.nsig.get(fib, np.nan)
        isflag = fib in o.flagged
        ax.set_title(f'{o.name}   n={len(mjd)}  fail={int(fail.sum())}   NSIG={ns:.2f}'
                     + ('  FLAGGED' if isflag else ''), fontsize=10, pad=3,
                     color='red' if isflag else 'black')
        if len(mjd) < 5:
            ax.text(0.5, 0.5, 'no data', ha='center', va='center', transform=ax.transAxes)
            continue
        f, e, m = binned(mjd, fail, pfail, bins)
        ok = np.isfinite(f)
        sf, se = survey[t]
        sok = np.isfinite(sf) & ok
        ax.fill_between(bc[sok], (sf - se)[sok], (sf + se)[sok], color='k', alpha=0.10, lw=0)
        ax.plot(bc[sok], sf[sok], color='k', lw=0.8, alpha=0.3, label='survey avg')
        ax.plot(bc[ok], m[ok], color='k', lw=1.4, ls='--', alpha=0.7, label='model 1-<P_MODEL>')
        c = TRACER_COLOR[t]
        ax.errorbar(bc[ok], f[ok], yerr=e[ok], fmt='o-', color=c, ms=4, lw=1.5, capsize=3,
                    elinewidth=1, label=f'fiber {fib}  mean={fail.mean():.3f}')
        ax.axhline(fail.mean(), color=c, lw=0.8, ls='--', alpha=0.5)
        ax.set_ylim(bottom=0)
        ax.set_ylabel('failure rate')
        ax.legend(fontsize=8, loc='upper left')
        decorate(ax, petal, bins[0], bins[-1], windows=win)
    axes[-1].set_xlabel('MJD (LASTNIGHT)')
    axes[-1].set_xlim(bins[0], bins[-1])
    year_axis(axes[0], bins[0], bins[-1])
    fig.suptitle(f'nevis-v2 fiber {fib} (petal {petal}) - failure rate vs time  [{NBINS} bins]   {status}\n'
                 'gray: survey avg | dark dashed: model | CCD swaps: blue=b, red=r, purple=z | gold: masked window',
                 fontsize=11, y=1.0)
    fig.tight_layout()
    fn = os.path.join(OUT, f'fiber{fib}_time.png')
    fig.savefig(fn, dpi=120, bbox_inches='tight')
    plt.close(fig)
    print('saved', fn, flush=True)
