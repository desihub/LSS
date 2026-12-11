"""
Shared helpers for the nevis-v2 per-fiber time plots (ported from
bao_jr/dr3-matterhorn-checks/all-fibers-vs-time).

Inputs are the per-observation tables written by perfiber/perfiber.py
(obs_<TRACER>[_lrgveto].fits: FIBER, LASTNIGHT, SUCCESS, P_MODEL, ...), i.e.
datcomb_*_spec_zdone after cut_specdat(fibstatusbits=[13,14]) and, for LRG with
--lrgveto, lrg_mask == 0.  Time = LASTNIGHT (no per-tile MJD in the spec files).
Model prediction = 1 - mean(P_MODEL): the TSNR2 model is fitted on the same
observations, so no global rescaling is applied.

Authors: James Rohlf and Claude Opus 5.5
Last revised: 2026-12-10
"""
import os
import datetime
import numpy as np
import fitsio

PERFIBER = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'perfiber')
BADLIST = '/global/cfs/cdirs/desi/survey/catalogs/DA3/LSS/nevis-v2test/unique_badfibers_time-dependent.txt'
MJD_EPOCH = datetime.date(1858, 11, 17)

# tracer label -> obs-file stem
STEM = {'LRG': 'LRG', 'ELG': 'ELG_LOPnotqso', 'QSO': 'QSO', 'BGS': 'BGS_BRIGHT', 'LGE': 'LGE'}
TRACER_COLOR = {'BGS': 'forestgreen', 'LRG': 'firebrick', 'ELG': 'steelblue',
                'QSO': 'darkorange', 'LGE': 'saddlebrown'}


def date_to_mjd(yyyymmdd):
    s = str(int(yyyymmdd))
    d = datetime.date(int(s[:4]), int(s[4:6]), int(s[6:8]))
    return (d - MJD_EPOCH).days


def nights_to_mjd(nights):
    n = np.asarray(nights).astype(np.int64)
    d = np.array([f'{x // 10000:04d}-{(x // 100) % 100:02d}-{x % 100:02d}' for x in np.unique(n)],
                 dtype='datetime64[D]')
    mjd_u = (d - np.datetime64('1858-11-17')).astype(np.int64)
    return mjd_u[np.searchsorted(np.unique(n), n)].astype(np.float64)


# CCD swaps per petal (same table as the matterhorn plots)
CCD_SWAPS_ALL = {
    0: [(20260106, 'r', 'sta-dieid164')],
    1: [(20220613, 'b', 'sn22805'), (20230727, 'b', 'STA31230'),
        (20231129, 'z', 'M1-27'), (20241119, 'r', 'sta-dieid159')],
    2: [(20201113, 'r', 'M1-28')],
    3: [(20250514, 'z', 'M1-02-1')],
    4: [(20221108, 'b', 'sn22822'), (20221108, 'r', 'M1-12')],
    5: [(20210622, 'b', 'sn22817'), (20221108, 'z', 'Mosaic-3')],
    6: [],
    7: [(20240724, 'r', 'M1-35'), (20251007, 'r', 'dieid390'), (20251007, 'z', 'M1-35')],
    8: [(20230507, 'b', 'sn17986')],
    9: [(20210615, 'r', 'M1-22-1'), (20260429, 'r', 'sta-dieid395')],
}
CCD_SWAPS_ALL = {p: [(date_to_mjd(n), ch, lab) for n, ch, lab in v] for p, v in CCD_SWAPS_ALL.items()}
CHAN_COLOR = {'b': 'royalblue', 'r': 'crimson', 'z': 'darkorchid'}
YEARS = range(2021, 2028)
MJD_YEAR = {yr: (datetime.date(yr, 1, 1) - MJD_EPOCH).days for yr in YEARS}
MJD_MONTH = [(datetime.date(yr, mo, 1) - MJD_EPOCH).days for yr in YEARS for mo in range(1, 13)]


def read_badlist():
    """{fiber: [(mjd_start, mjd_end), ...]}; [] = always masked."""
    out = {}
    for ln in open(BADLIST):
        f = ln.split()
        if not f:
            continue
        dates = [int(x) for x in f[1:]]
        if len(dates) % 2:          # open-ended last window -> to end of survey
            dates.append(20991231)
        out[int(f[0])] = [(date_to_mjd(a), date_to_mjd(b)) for a, b in zip(dates[::2], dates[1::2])]
    return out


class TracerObs:
    """Per-observation table for one tracer, sorted by fiber, with a fiber index."""

    def __init__(self, label, veto=False):
        self.label = label
        tag = '_lrgveto' if (veto and label in ('LRG', 'LGE')) else ''
        self.tag = tag
        stem = STEM[label] + tag
        d = fitsio.read(f'{PERFIBER}/obs_{stem}.fits', columns=['FIBER', 'LASTNIGHT', 'SUCCESS', 'P_MODEL'])
        o = np.argsort(d['FIBER'], kind='stable')
        d = d[o]
        self.fiber = d['FIBER'].astype(np.int32)
        self.mjd = nights_to_mjd(d['LASTNIGHT'])
        self.fail = ~d['SUCCESS'].astype(bool)
        self.pfail = 1 - d['P_MODEL'].astype(np.float64)
        b = np.searchsorted(self.fiber, np.arange(5001))
        self.index = np.c_[b[:-1], b[1:]]
        pf = np.loadtxt(f'{PERFIBER}/perfiber_{stem}.txt')
        self.nsig = dict(zip(pf[:, 0].astype(int), pf[:, 8]))
        self.flagged = set(np.atleast_2d(np.loadtxt(f'{PERFIBER}/flagged_{stem}.txt'))[:, 0].astype(int))
        self.name = STEM[label] + (' (lrg_mask==0)' if tag else '')

    def get(self, fib):
        s, e = self.index[fib]
        return self.mjd[s:e], self.fail[s:e], self.pfail[s:e]

    def survey(self, bins):
        n = np.histogram(self.mjd, bins=bins)[0].astype(float)
        k = np.histogram(self.mjd, bins=bins, weights=self.fail.astype(float))[0]
        with np.errstate(invalid='ignore', divide='ignore'):
            f = np.where(n >= 10, k / n, np.nan)
        return f, np.sqrt(f * (1 - f) / np.maximum(n, 1))


def binned(mjd, fail, pfail, bins, nmin=3):
    """Per-bin fiber failure rate, binomial error, model failure rate."""
    i = np.digitize(mjd, bins) - 1
    nb = len(bins) - 1
    ok = (i >= 0) & (i < nb)
    n = np.bincount(i[ok], minlength=nb).astype(float)
    k = np.bincount(i[ok], weights=fail[ok].astype(float), minlength=nb)
    mp = np.bincount(i[ok], weights=pfail[ok], minlength=nb)
    with np.errstate(invalid='ignore', divide='ignore'):
        f = np.where(n >= nmin, k / n, np.nan)
        m = np.where(n >= nmin, mp / n, np.nan)
    return f, np.sqrt(f * (1 - f) / np.maximum(n, 1)), m


def decorate(ax, petal, vmin, vmax, windows=None, lw_swap=1.2, label_swaps=True, fs=7):
    """Year lines, CCD swaps for the petal, shaded bad-list windows."""
    for mjd_yr in MJD_YEAR.values():
        if vmin < mjd_yr < vmax:
            ax.axvline(mjd_yr, color='lightgray', lw=0.6, ls=':')
    for a, b in (windows or []):
        ax.axvspan(max(a, vmin), min(b, vmax), color='gold', alpha=0.18, lw=0, zorder=0)
    for mjd_swap, ch, lab in CCD_SWAPS_ALL.get(petal, []):
        if vmin < mjd_swap < vmax:
            ax.axvline(mjd_swap, color=CHAN_COLOR[ch], lw=lw_swap, ls='--', alpha=0.9)
            if label_swaps:
                ax.text(mjd_swap + 5, 0.97, f'{ch}:{lab}', fontsize=fs, color=CHAN_COLOR[ch],
                        rotation=90, va='top', transform=ax.get_xaxis_transform())


def year_axis(ax, xmin, xmax, fs=8, length=12):
    ax2 = ax.twiny()
    yv = [v for v in MJD_YEAR.values() if xmin <= v <= xmax]
    ax2.set_xticks(yv)
    ax2.set_xticklabels([str(y) for y, v in MJD_YEAR.items() if xmin <= v <= xmax], fontsize=fs)
    ax2.tick_params(axis='x', which='major', direction='in', length=length)
    ax2.set_xticks([m for m in MJD_MONTH if xmin <= m <= xmax], minor=True)
    ax2.tick_params(axis='x', which='minor', direction='in', length=length / 2.4)
    ax2.set_xlim(xmin, xmax)   # after set_xticks, which can widen the limits
    return ax2
