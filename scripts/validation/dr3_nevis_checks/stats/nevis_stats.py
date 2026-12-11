"""
Basic catalog stats for nevis-v2, computed directly from the
redshift catalogs (datcomb_{dark,dark1b,bright}_spec_zdone.fits), NOT from
LSScats full/full_noveto (see Ashley's note: unique-target selection in
full_noveto prefers unobserved-reachable over bad-fiber observations, which
effectively applies the old bad-fiber mask).

Cut applied:
    LSS.common_tools.cut_specdat(dz, fibstatusbits=[13, 14])
i.e. ZWARN != 999999, no NODATA / BAD_SPECQA / BAD_PETALQA in ZWARN_MTL,
and COADD_FIBERSTATUS bits 13,14 clear.  No bad-fiber or petal-night masks.

Success = LSS goodz_infull definitions (no Z<1.5 cap for LRG here since this
is per-observation Redrock Z):
    LRG, LGE : ZWARN==0 & DELTACHI2>15
    ELG*     : o2c > 0.9
    BGS*     : ZWARN==0 & DELTACHI2>40
    QSO      : ZWARN==0 (Redrock only; QSO afterburner Z not in spec files)
The data-team GOOD_Z_* flag rate is also reported, with agreement.

Usage:  python nevis_stats.py [dark|dark1b|bright ...]
Writes: stats_<prog>.txt next to this script.

Authors: James Rohlf and Claude Opus 5.5
Last revised: 2026-12-10
"""
import os
import sys
import numpy as np
import fitsio

sys.path.insert(0, os.environ.get('LSS_PY', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '..', 'py')))
from LSS.common_tools import cut_specdat
from desitarget.targetmask import desi_mask, bgs_mask

BASE = '/global/cfs/cdirs/desi/survey/catalogs/DA3/LSS'
VER = 'nevis-v2'
OUTDIR = os.path.dirname(os.path.abspath(__file__))

COMMON = ['TARGETID', 'TILEID', 'LASTNIGHT', 'FIBER', 'LOCATION',
          'COADD_FIBERSTATUS', 'DESI_TARGET', 'BGS_TARGET', 'ZWARN',
          'ZWARN_MTL', 'Z', 'ZERR', 'DELTACHI2', 'SPECTYPE', 'OII_FLUX',
          'OII_FLUX_IVAR', 'TSNR2_LRG', 'TSNR2_ELG', 'TSNR2_QSO',
          'TSNR2_BGS', 'COADD_EXPTIME', 'COADD_NUMEXP']
NEVIS_EXTRA = ['GOOD_SPEC', 'GOOD_Z_LRG', 'GOOD_Z_ELG', 'GOOD_Z_QSO',
               'GOOD_Z_BGS']
STATCOLS = ['Z', 'ZERR', 'DELTACHI2', 'TSNR2_LRG', 'TSNR2_ELG', 'TSNR2_QSO',
            'TSNR2_BGS', 'COADD_EXPTIME']


def tracer_selection(prog, d):
    dt, bt = d['DESI_TARGET'], d['BGS_TARGET']
    if prog == 'bright':
        return {
            'BGS_BRIGHT': (bt & bgs_mask['BGS_BRIGHT']) > 0,
            'BGS_FAINT': (bt & bgs_mask['BGS_FAINT']) > 0,
            'BGS_ANY': (dt & desi_mask['BGS_ANY']) > 0,
        }
    qso = (dt & desi_mask['QSO']) > 0
    sel = {
        'LRG': (dt & desi_mask['LRG']) > 0,
        'ELG_LOPnotqso': ((dt & desi_mask['ELG_LOP']) > 0) & ~qso,
        'ELGnotqso': ((dt & desi_mask['ELG']) > 0) & ~qso,
        'QSO': qso,
    }
    if prog == 'dark1b':
        sel['LGE'] = (dt & desi_mask['LGE']) > 0
    return {k: v for k, v in sel.items() if v.sum() > 0}


def success(tracer, d):
    if tracer in ('LRG', 'LGE'):
        return (d['ZWARN'] == 0) & (d['DELTACHI2'] > 15)
    if tracer.startswith('ELG'):
        with np.errstate(divide='ignore', invalid='ignore'):
            o2c = (np.log10(d['OII_FLUX'] * np.sqrt(d['OII_FLUX_IVAR']))
                   + 0.2 * np.log10(d['DELTACHI2']))
        return np.nan_to_num(o2c, nan=-99) > 0.9
    if tracer.startswith('BGS'):
        return (d['ZWARN'] == 0) & (d['DELTACHI2'] > 40)
    if tracer == 'QSO':
        return d['ZWARN'] == 0


def goodz_col(tracer):
    if tracer in ('LRG', 'LGE'):
        return 'GOOD_Z_LRG'
    if tracer.startswith('ELG'):
        return 'GOOD_Z_ELG'
    if tracer.startswith('BGS'):
        return 'GOOD_Z_BGS'
    return 'GOOD_Z_QSO'


def key(d):
    # structured (TARGETID, TILEID) key; TARGETID*1e5+TILEID overflows int64
    # for TARGETID >~ 9e13 and produced spurious "duplicates"
    k = np.empty(len(d), dtype=[('t', 'i8'), ('l', 'i8')])
    k['t'] = d['TARGETID']
    k['l'] = d['TILEID']
    return k


def load(ver, prog):
    fn = f'{BASE}/{ver}/datcomb_{prog}_spec_zdone.fits'
    cols = COMMON + NEVIS_EXTRA
    d = fitsio.read(fn, columns=cols)
    nraw = len(d)
    k = key(d)
    _, cnt = np.unique(k, return_counts=True)
    ndup = int((cnt > 1).sum())
    ntid_neg = int((d['TARGETID'] < 0).sum())
    dc = cut_specdat(d, fibstatusbits=[13, 14])
    return d, dc, dict(nraw=nraw, ndupkeys=ndup, ndupextra=int((cnt - 1).sum()),
                       ntid_neg=ntid_neg, ncut=len(dc))


def fmt_stat(a):
    a = a[np.isfinite(a)].astype('f8')
    if len(a) == 0:
        return 'n/a'
    return f'{a.mean():12.5g} {a.std():12.5g} {a.min():12.5g} {a.max():12.5g}'


def block(out, label, d, tracer, ver):
    s = success(tracer, d)
    n = len(d)
    out(f'    {label}: N={n:,}  unique TARGETID={len(np.unique(d["TARGETID"])):,}  '
        f'tiles={len(np.unique(d["TILEID"])):,}  nights={len(np.unique(d["LASTNIGHT"])):,}')
    if n == 0:
        return
    out(f'      LASTNIGHT {d["LASTNIGHT"].min()} - {d["LASTNIGHT"].max()}   '
        f'fibers={len(np.unique(d["FIBER"])):,}')
    line = f'      success rate (LSS def) = {s.mean():.4f}'
    if ver.startswith('nevis'):
        g = d[goodz_col(tracer)].astype(bool)
        line += (f'   {goodz_col(tracer)} = {g.mean():.4f}   agree={np.mean(g == s):.4f}'
                 f'   GOOD_SPEC = {d["GOOD_SPEC"].astype(bool).mean():.4f}')
    out(line)
    st = np.char.strip(d['SPECTYPE'].astype(str))
    out('      SPECTYPE: ' + '  '.join(f'{t}={np.mean(st == t):.4f}'
                                       for t in ('GALAXY', 'QSO', 'STAR')))
    out(f'      {"col":14s} {"mean":>12s} {"std":>12s} {"min":>12s} {"max":>12s}   (successes only for Z/ZERR)')
    for c in STATCOLS:
        a = d[c][s] if c in ('Z', 'ZERR') else d[c]
        out(f'      {c:14s} {fmt_stat(a)}')


def run(prog):
    lines = []

    def out(x=''):
        print(x, flush=True)
        lines.append(x)

    v = VER
    raw, d, m = load(v, prog)
    out(f'#### {v} / {prog}')
    out(f'  raw rows={m["nraw"]:,}  after cut_specdat(fibstatusbits=[13,14])={m["ncut"]:,} '
        f'({m["ncut"]/m["nraw"]:.4f})  TARGETID<0 rows={m["ntid_neg"]:,}  '
        f'dup (TARGETID,TILEID) keys={m["ndupkeys"]:,} (extra rows {m["ndupextra"]:,})')
    fs = raw['COADD_FIBERSTATUS'].astype(np.int64)
    out('  COADD_FIBERSTATUS bit fractions (raw): ' + '  '.join(
        f'{b}:{np.mean((fs & 2**b) > 0):.2e}' for b in range(31)
        if np.any((fs & 2**b) > 0)))
    out(f'  GOOD_SPEC fraction: raw={raw["GOOD_SPEC"].astype(bool).mean():.4f}  '
        f'after cut={d["GOOD_SPEC"].astype(bool).mean():.4f}')
    del raw
    for tracer, sel in tracer_selection(prog, d).items():
        out()
        out('=' * 100)
        out(f'  {prog} / {tracer}')
        out('=' * 100)
        block(out, v, d[sel], tracer, v)

    with open(os.path.join(OUTDIR, f'stats_{prog}.txt'), 'w') as f:
        f.write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    for prog in (sys.argv[1:] or ['dark', 'dark1b', 'bright']):
        run(prog)
