#!/usr/bin/env python
"""Single focal plane, all nights combined: each fibre coloured by its LRG
redshift-failure rate (1 - success fraction): blue = good (below the survey
mean, which is white), red = bad (above), capped at --vmax.  Krolewski-flagged fibres
(../perfiber/flagged_<T>{tag}.txt) are outlined in black.

Usage: python focalplane_failrate.py [--tracer LRG] [--lrgveto] [--vmax 0.05]
"""
import argparse
import os
import numpy as np
import fitsio
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import desimodel.io

HERE = os.path.dirname(os.path.abspath(__file__))
PERFIBER = os.path.join(HERE, '..', 'perfiber')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--tracer', default='LRG')
    ap.add_argument('--lrgveto', action='store_true')
    ap.add_argument('--vmax', type=float, default=0.05)
    a = ap.parse_args()
    stem = f'{a.tracer}{"_lrgveto" if a.lrgveto else ""}'

    d = fitsio.read(os.path.join(PERFIBER, f'obs_{stem}.fits'),
                    columns=['FIBER', 'SUCCESS'])
    n = np.bincount(d['FIBER'], minlength=5000)
    nf = np.bincount(d['FIBER'], weights=~d['SUCCESS'].astype(bool), minlength=5000)
    rate = np.where(n > 0, nf / np.maximum(n, 1), np.nan)
    kflag = np.loadtxt(os.path.join(PERFIBER, f'flagged_{stem}.txt'),
                       usecols=0, dtype=int, comments='#')

    fp = desimodel.io.load_focalplane()[0]
    fp = fp[(fp['DEVICE_TYPE'] == 'POS') & (fp['FIBER'] >= 0)]
    fib = np.asarray(fp['FIBER'])
    x, y = np.asarray(fp['OFFSET_X']), np.asarray(fp['OFFSET_Y'])
    r = rate[fib]
    obs = np.isfinite(r)

    fig, ax = plt.subplots(figsize=(11, 10))
    ax.scatter(x[~obs], y[~obs], s=14, c='none', edgecolors='#cccccc', lw=0.5)
    tot = 1 - d['SUCCESS'].mean()
    sc = ax.scatter(x[obs], y[obs], s=14, c=r[obs], cmap='RdBu_r',
                    norm=TwoSlopeNorm(vmin=0, vcenter=tot, vmax=a.vmax), lw=0)
    k = np.isin(fib, kflag)
    ax.scatter(x[k], y[k], s=40, c='none', edgecolors='k', lw=1.0)
    for p in range(10):
        m = fp['PETAL'] == p
        th = np.arctan2(y[m].mean(), x[m].mean())
        ax.text(440 * np.cos(th), 440 * np.sin(th), f'P{p}', ha='center',
                va='center', fontsize=12)
    cb = fig.colorbar(sc, ax=ax, shrink=0.8, extend='max')
    cb.set_label('failure rate (all nights)')
    ax.set_title(f'{a.tracer}{" (LRG veto)" if a.lrgveto else ""} failure rate per fibre, '
                 f'all nights ({len(d):,} obs; mean {tot:.2%}).\n'
                 f'Black ring = {len(kflag)} Krolewski-flagged fibres; '
                 f'open grey = no obs\nblue = below survey mean (white), red = above; capped at {a.vmax:.0%}')
    ax.set_aspect('equal')
    ax.set_xlim(-470, 470)
    ax.set_ylim(-470, 470)
    ax.set_xlabel('focal-plane x [mm]')
    ax.set_ylabel('focal-plane y [mm]')
    for ext in ('png', 'pdf'):
        out = os.path.join(HERE, f'focalplane_failrate_{stem}.{ext}')
        fig.savefig(out, dpi=150, bbox_inches='tight')
        print('wrote', out)
    print(f'fibres with obs {obs.sum()}; rate median {np.nanmedian(r):.4f}; '
          f'> {a.vmax:.0%}: {(r > a.vmax).sum()}')


if __name__ == '__main__':
    main()
