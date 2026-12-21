"""
Which nevis-v2 rows have GOOD_SPEC == False, per program and tracer (raw
datcomb_*_spec_zdone, before cut_specdat), and why.

Cause assigned in order: NODATA (ZWARN_MTL), BAD_SPECQA|BAD_PETALQA
(ZWARN_MTL), COADD_FIBERSTATUS bit 13/14, other COADD_FIBERSTATUS bits,
none of these.
Writes goodspec_false.txt (markdown table).

Authors: James Rohlf and Claude Opus 5.5
Last revised: 2026-12-10
"""
import os
import sys
import numpy as np
import fitsio
from desitarget.targetmask import desi_mask, bgs_mask, zwarn_mask

BASE = '/global/cfs/cdirs/desi/survey/catalogs/DA3/LSS/nevis-v2'
HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ['LRG', 'LGE', 'ELG_LOPnotqso', 'ELGnotqso', 'QSO',
         'BGS_BRIGHT', 'BGS_FAINT', 'BGS_ANY']


def tracers(prog, d):
    dt, bt = d['DESI_TARGET'], d['BGS_TARGET']
    if prog == 'bright':
        return {'BGS_BRIGHT': (bt & bgs_mask['BGS_BRIGHT']) > 0,
                'BGS_FAINT': (bt & bgs_mask['BGS_FAINT']) > 0,
                'BGS_ANY': (dt & desi_mask['BGS_ANY']) > 0}
    q = (dt & desi_mask['QSO']) > 0
    s = {'LRG': (dt & desi_mask['LRG']) > 0,
         'ELG_LOPnotqso': ((dt & desi_mask['ELG_LOP']) > 0) & ~q,
         'ELGnotqso': ((dt & desi_mask['ELG']) > 0) & ~q,
         'QSO': q}
    if prog == 'dark1b':
        s['LGE'] = (dt & desi_mask['LGE']) > 0
    return s


rows = []
for prog in ['dark', 'dark1b', 'bright']:
    d = fitsio.read(f'{BASE}/datcomb_{prog}_spec_zdone.fits',
                    columns=['DESI_TARGET', 'BGS_TARGET', 'GOOD_SPEC', 'ZWARN',
                             'ZWARN_MTL', 'COADD_FIBERSTATUS'])
    zm = d['ZWARN_MTL'].astype(np.int64)
    fs = d['COADD_FIBERSTATUS'].astype(np.int64)
    nodata = (zm & zwarn_mask['NODATA']) != 0
    badqa = (zm & zwarn_mask.mask('BAD_SPECQA|BAD_PETALQA')) != 0
    fs1314 = (fs & (2**13 | 2**14)) != 0
    cut = nodata | badqa | fs1314 | (d['ZWARN'] == 999999)   # what cut_specdat removes
    bad = ~d['GOOD_SPEC'].astype(bool)
    cause = np.full(len(d), 'none', dtype='U8')
    rest = bad.copy()
    for name, m in [('nodata', nodata), ('badqa', badqa), ('fs1314', fs1314), ('fsother', fs != 0)]:
        cause[rest & m] = name
        rest &= ~m
    for t, sel in tracers(prog, d).items():
        b = sel & bad
        r = dict(tracer=t, prog=prog, N=sel.sum(), nbad=b.sum(),
                 cut=(b & cut).sum(), survive=(b & ~cut).sum())
        for c in ['nodata', 'badqa', 'fs1314', 'fsother', 'none']:
            r[c] = (b & (cause == c)).sum()
        rows.append(r)
        print(r, flush=True)

rows.sort(key=lambda r: (ORDER.index(r['tracer']), ['dark', 'dark1b', 'bright'].index(r['prog'])))
hdr = ('| Tracer | Program | Rows (raw) | GOOD_SPEC=False | Frac | Removed by cut_specdat | '
       'Survive cut | NODATA | BAD_SPEC/PETALQA | Fiberstatus 13/14 | Other fiberstatus | None of these |')
out = [hdr, '|' + '---|' * 12]
for r in rows:
    out.append(f"| {r['tracer']} | {r['prog']} | {r['N']:,} | {r['nbad']:,} | {r['nbad']/r['N']:.4f} | "
               f"{r['cut']:,} | {r['survive']:,} | {r['nodata']:,} | {r['badqa']:,} | {r['fs1314']:,} | "
               f"{r['fsother']:,} | {r['none']:,} |")
open(os.path.join(HERE, 'goodspec_false.txt'), 'w').write('\n'.join(out) + '\n')
print('\n'.join(out))
