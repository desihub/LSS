#!/usr/bin/env python
"""Full-focal-plane LRG failure maps, one panel per night, 10 nights per row,
all nights in one multi-page PDF (chronological).

Each panel: all 10 petals for that night (LASTNIGHT).
  grey dot = fibre observed that night
  red dot  = failure that night on a Krolewski-flagged fibre
             (../perfiber/flagged_<T>{tag}.txt; bigger = more failures)
  blue dot (--other-nsig X) = any *other* fibre with >= --other-minfail
             failures that night AND per-fibre-night NSIG <= X, where
             NSIG = norm.ppf(P(K >= k)), K = sum of Bernoulli(1 - P_MODEL_i)
             over that fibre's observations that night (exact
             Poisson-binomial; normalises the failure count by the number
             of observations and their TSNR2-based expected failure rates).
Reads petalnight_<T>{tag}.txt (from petalnight.py) and ../perfiber/obs_*.fits.

Usage: python petalnight_grid.py [--tracer LRG] [--lrgveto] [--rows 6]
                                 [--first N]   (only the first N nights, for tests)
"""
import argparse
import os
import numpy as np
import fitsio
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import io
from PIL import Image
from scipy.stats import norm
import desimodel.io

HERE = os.path.dirname(os.path.abspath(__file__))
PERFIBER = os.path.join(HERE, '..', 'perfiber')
NCOL = 10


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--tracer', default='LRG')
    ap.add_argument('--lrgveto', action='store_true')
    ap.add_argument('--rows', type=int, default=6, help='rows per page')
    ap.add_argument('--first', type=int, default=0)
    ap.add_argument('--nights', default='', help='comma-separated LASTNIGHTs to plot only')
    ap.add_argument('--tag', default='', help='extra output-name suffix')
    ap.add_argument('--minfail', type=int, default=1,
                    help='red dot needs >= this many failures that night')
    ap.add_argument('--other-nsig', type=float, default=None,
                    help='blue dots: non-flagged fibre-nights with NSIG <= this')
    ap.add_argument('--other-minfail', type=int, default=3,
                    help='blue dots also need >= this many failures that night')
    a = ap.parse_args()
    stem = f'{a.tracer}{"_lrgveto" if a.lrgveto else ""}'

    t = np.genfromtxt(os.path.join(HERE, f'petalnight_{stem}.txt'), names=[
        'NIGHT', 'PETAL', 'N', 'NFAIL', 'EXP_FAIL', 'FAILRATE', 'EXP_RATE',
        'NTILE', 'NSIG'], dtype=None)
    d = fitsio.read(os.path.join(PERFIBER, f'obs_{stem}.fits'),
                    columns=['LASTNIGHT', 'FIBER', 'SUCCESS', 'P_MODEL'])
    nights = np.unique(d['LASTNIGHT'])
    if a.first:
        nights = nights[:a.first]
    if a.nights:
        nights = np.array(sorted(int(x) for x in a.nights.split(',')))

    fp = desimodel.io.load_focalplane()[0]
    fp = fp[(fp['DEVICE_TYPE'] == 'POS') & (fp['FIBER'] >= 0)]
    fx = np.full(5000, np.nan)
    fy = np.full(5000, np.nan)
    fx[fp['FIBER']] = fp['OFFSET_X']
    fy[fp['FIBER']] = fp['OFFSET_Y']

    # per (night, fibre) counts
    key = d['LASTNIGHT'].astype(np.int64) * 10000 + d['FIBER']
    u, inv = np.unique(key, return_inverse=True)
    nobs = np.bincount(inv)
    nfail = np.bincount(inv, weights=~d['SUCCESS'].astype(bool)).astype(int)
    un, uf = u // 10000, u % 10000
    kflag = np.loadtxt(os.path.join(PERFIBER, f'flagged_{stem}.txt'),
                       usecols=0, dtype=int, comments='#')

    # per-fibre-night significance (only where it can matter)
    fn_nsig = np.zeros(len(u))
    blue = np.zeros(len(u), bool)
    if a.other_nsig is not None:
        o = np.argsort(inv, kind='stable')
        q = (1 - d['P_MODEL'].astype(np.float64))[o]
        gst = np.concatenate([[0], np.cumsum(nobs)[:-1]])
        cand = np.where((nfail >= a.other_minfail) & ~np.isin(uf, kflag))[0]
        for g in cand:
            qs = q[gst[g]:gst[g] + nobs[g]]
            pmf = np.zeros(len(qs) + 1)
            pmf[0] = 1.0
            for x in qs:
                pmf[1:] = pmf[1:] * (1 - x) + pmf[:-1] * x
                pmf[0] *= (1 - x)
            fn_nsig[g] = norm.ppf(max(pmf[nfail[g]:].sum(), 1e-300))
        blue = (fn_nsig <= a.other_nsig) & (nfail >= a.other_minfail) & ~np.isin(uf, kflag)
        lfn = os.path.join(HERE, f'fibrenights_other_{stem}_nsig{abs(a.other_nsig):g}.txt')
        with open(lfn, 'w') as fh:
            fh.write(f'# non-flagged fibre-nights with >= {a.other_minfail} failures and '
                     f'NSIG <= {a.other_nsig}\n# NIGHT FIBER N_OBS N_FAIL EXP_FAIL NSIG\n')
            for g in np.where(blue)[0]:
                fh.write(f'{un[g]} {uf[g]} {nobs[g]} {nfail[g]} '
                         f'{q[gst[g]:gst[g] + nobs[g]].sum():.3f} {fn_nsig[g]:.2f}\n')
        print(f'blue fibre-nights: {blue.sum()} on {len(np.unique(uf[blue]))} fibres -> {lfn}')
    st = np.searchsorted(un, nights)
    en = np.searchsorted(un, nights, side='right')

    tk = {(r['NIGHT'], r['PETAL']): r for r in t}

    out = os.path.join(HERE, f'petalnight_grid_{stem}'
                       f'{"_min%d" % a.minfail if a.minfail > 1 else ""}'
                       f'{"_other%g" % abs(a.other_nsig) if a.other_nsig is not None else ""}'
                       f'{"_first%d" % a.first if a.first else ""}{a.tag}.pdf')
    per_page = NCOL * a.rows
    npage = int(np.ceil(len(nights) / per_page))
    pages = []
    if True:
        for pg in range(npage):
            fig, axs = plt.subplots(a.rows, NCOL, figsize=(20, 2.15 * a.rows + 0.6))
            axs = np.atleast_2d(axs)
            for j, ax in enumerate(axs.flat):
                ax.set_xlim(-430, 430)
                ax.set_ylim(-430, 430)
                ax.set_aspect('equal')
                ax.set_xticks([])
                ax.set_yticks([])
                i = pg * per_page + j
                if i >= len(nights):
                    ax.axis('off')
                    continue
                nt = nights[i]
                ntot = ftot = 0
                for p in range(10):
                    r = tk.get((nt, p))
                    if r is not None:
                        ntot += r['N']
                        ftot += r['NFAIL']
                ax.scatter(fx, fy, s=0.15, c='#e6e6e6', lw=0, zorder=1)
                f = uf[st[i]:en[i]]
                nf = nfail[st[i]:en[i]]
                kf = np.isin(f, kflag) & (nf >= a.minfail)
                bf = blue[st[i]:en[i]]
                ax.scatter(fx[f[~kf & ~bf]], fy[f[~kf & ~bf]], s=0.4, c='#8c8c8c',
                           lw=0, zorder=2)
                ax.scatter(fx[f[bf]], fy[f[bf]], s=6 + 4 * np.minimum(nf[bf], 4),
                           c='#1f5fd6', lw=0, zorder=5)
                ax.scatter(fx[f[kf]], fy[f[kf]], s=6 + 4 * np.minimum(nf[kf], 4),
                           c='#d62728', lw=0, zorder=4)
                nk = int(nf[kf].sum())
                s = str(nt)
                bl = f'  B:{int(bf.sum())}' if a.other_nsig is not None else ''
                ax.set_title(f'{s[:4]}-{s[4:6]}-{s[6:]}  {ftot}/{ntot}  K:{nk}{bl}',
                             fontsize=7, pad=2)
            fig.suptitle(f'{a.tracer}{" (LRG veto)" if a.lrgveto else ""} '
                         f'per night (LASTNIGHT), page {pg+1}/{npage}.  '
                         f'grey = fibre observed; red dot = >= {a.minfail} failure(s) that night on one of the '
                         f'{len(kflag)} Krolewski-flagged fibres (bigger = more failures); '
                         'title = all failures/obs, K = failures at red dots'
                         + (f'\nblue dot = other fibre with >= {a.other_minfail} failures that night '
                            f'and per-fibre-night NSIG <= {a.other_nsig:g} (exact Poisson-binomial '
                            'vs TSNR2 model); B = number of blue dots'
                            if a.other_nsig is not None else ''),
                         fontsize=10)
            fig.subplots_adjust(left=0.01, right=0.99, top=1 - (0.85 if a.other_nsig is not None else 0.5) / (2.15 * a.rows + 0.6),
                                bottom=0.01, wspace=0.03, hspace=0.18)
            buf = io.BytesIO()
            fig.savefig(buf, format='png', dpi=180)
            plt.close(fig)
            buf.seek(0)
            pages.append(Image.open(buf).convert('RGB'))
            print(f'page {pg+1}/{npage}', flush=True)
    pages[0].save(out, save_all=True, append_images=pages[1:], resolution=180)
    print('wrote', out, f'({len(nights)} nights)')


if __name__ == '__main__':
    main()
