"""
Complete summary of data-team GOOD_Z_* vs LSS success for every tracer and
program in nevis-v2, with each disagreement assigned to one cause.

Rows: datcomb_{prog}_spec_zdone.fits after cut_specdat(fibstatusbits=[13,14]);
QSO rows additionally matched to the zcatalog afterburner columns.

Causes (each disagreeing row counted once):
  LRG/LGE/ELG/BGS, in order: star (SPECTYPE=='STAR'); z out of range
      (Z <= 0.001, or Z >= 1.5 LRG/LGE, Z >= 0.8 BGS); fiberstatus not in {0,8};
      other.
  QSO, in order: fiberstatus not in {0,8} (LSS rejects, GOOD_Z_QSO accepts
      bit 20); Redrock-only low-z (selected by SPECTYPE=QSO alone, no MgII,
      QN<=0.99); other.

LSS success: LRG/LGE ZWARN==0 & DELTACHI2>15 & Z<1.5; ELG o2c>0.9;
BGS ZWARN==0 & DELTACHI2>40; QSO = qso_catalog_maker QSO-target branch
(SPECTYPE==QSO | IS_QSO_MGII | max C_* > 0.99, OBJTYPE==TGT, fiberstatus 0/8).

Writes goodz_summary.txt (markdown table) in this directory.
Optional --zmin Z: restrict every tracer to Redrock Z > zmin before
comparing (writes goodz_summary_zgt<Z>.txt).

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

HERE = os.path.dirname(os.path.abspath(__file__))
L = '/global/cfs/cdirs/desi/survey/catalogs/DA3/LSS/nevis-v2'
ZC = '/global/cfs/cdirs/desi/spectro/redux/nevis/zcatalog/v2/main'
COLS = ['TARGETID', 'TILEID', 'COADD_FIBERSTATUS', 'ZWARN', 'ZWARN_MTL', 'Z', 'DELTACHI2',
        'DESI_TARGET', 'BGS_TARGET', 'SPECTYPE', 'OII_FLUX', 'OII_FLUX_IVAR',
        'GOOD_Z_LRG', 'GOOD_Z_ELG', 'GOOD_Z_BGS', 'GOOD_Z_QSO']
PROGS = {'dark': ['LRG', 'ELG_LOPnotqso', 'ELGnotqso', 'QSO'],
         'dark1b': ['LRG', 'LGE', 'ELG_LOPnotqso', 'ELGnotqso', 'QSO'],
         'bright': ['BGS_BRIGHT', 'BGS_FAINT', 'BGS_ANY']}


def qso_inputs(prog, d):
    zp = 'dark' if prog == 'dark1b' else prog   # dark1b tiles live in the dark zcatalog
    m = fitsio.FITS(f'{ZC}/ztile-main-{zp}-cumulative.fits')[1]
    dt = m.read(columns=['DESI_TARGET'])['DESI_TARGET']
    rows = np.where((dt & desi_mask['QSO']) > 0)[0]
    a = m.read(columns=['TARGETID', 'TILEID', 'OBJTYPE'], rows=rows)
    e = fitsio.read(f'{ZC}/ztile-main-{zp}-cumulative-extra.fits',
                    columns=['SPECTYPE', 'IS_QSO_MGII', 'C_LYA', 'C_CIV', 'C_CIII', 'C_MgII',
                             'C_Hbeta', 'C_Halpha'], rows=rows)
    qn = np.nan_to_num(np.max(np.vstack([e[c] for c in ('C_LYA', 'C_CIV', 'C_CIII', 'C_MgII',
                                                        'C_Hbeta', 'C_Halpha')]), axis=0), nan=0) > 0.99
    rr = np.char.strip(e['SPECTYPE'].astype(str)) == 'QSO'
    mg = e['IS_QSO_MGII'].astype(bool)
    tgt = np.char.strip(a['OBJTYPE'].astype(str)) == 'TGT'
    ka = np.empty(len(a), dtype=[('t', 'i8'), ('l', 'i8')]); ka['t'], ka['l'] = a['TARGETID'], a['TILEID']
    kd = np.empty(len(d), dtype=[('t', 'i8'), ('l', 'i8')]); kd['t'], kd['l'] = d['TARGETID'], d['TILEID']
    o = np.argsort(ka)
    pos = np.clip(np.searchsorted(ka[o], kd), 0, len(ka) - 1)
    assert np.all(ka[o][pos] == kd)
    i = o[pos]
    return rr[i], mg[i], qn[i], tgt[i]


def main(progs, zmin=None):
    tag = '' if zmin is None else f'_zgt{zmin:g}'
    for prog in progs:
        rows = []
        tracers = PROGS[prog]
        d = fitsio.read(f'{L}/datcomb_{prog}_spec_zdone.fits', columns=COLS)
        d = cut_specdat(d, fibstatusbits=[13, 14])
        fs = d['COADD_FIBERSTATUS'].astype(np.int64)
        goodfs = (fs == 0) | (fs == 8)
        star = np.char.strip(d['SPECTYPE'].astype(str)) == 'STAR'
        z = d['Z']
        dt, bt = d['DESI_TARGET'], d['BGS_TARGET']
        qso_t = (dt & desi_mask['QSO']) > 0
        with np.errstate(all='ignore'):
            o2c = np.nan_to_num(np.log10(d['OII_FLUX'] * np.sqrt(d['OII_FLUX_IVAR']))
                                + 0.2 * np.log10(d['DELTACHI2']), nan=-99)
        if 'QSO' in tracers:
            dq = d[qso_t]
            rr, mg, qn, tgt = qso_inputs(prog, dq)
        for tr in tracers:
            if tr in ('LRG', 'LGE'):
                sel = (dt & desi_mask[tr]) > 0
                lss = (d['ZWARN'] == 0) & (d['DELTACHI2'] > 15) & (z < 1.5)
                gz, zmax = d['GOOD_Z_LRG'], 1.5
            elif tr.startswith('ELG'):
                sel = ((dt & desi_mask['ELG_LOP' if tr == 'ELG_LOPnotqso' else 'ELG']) > 0) & ~qso_t
                lss, gz, zmax = o2c > 0.9, d['GOOD_Z_ELG'], np.inf
            elif tr.startswith('BGS'):
                sel = ((bt & bgs_mask[tr]) > 0) if tr != 'BGS_ANY' else ((dt & desi_mask['BGS_ANY']) > 0)
                lss = (d['ZWARN'] == 0) & (d['DELTACHI2'] > 40)
                gz, zmax = d['GOOD_Z_BGS'], 0.8
            if tr == 'QSO':
                l = (rr | mg | qn) & tgt & goodfs[qso_t]
                g = dq['GOOD_Z_QSO'].astype(bool)
                f20 = ~goodfs[qso_t]
                rrl = rr & ~mg & ~qn
                if zmin is not None:
                    mz = dq['Z'] > zmin
                    l, g, f20, rrl = l[mz], g[mz], f20[mz], rrl[mz]
                dis = l != g
                c_fs = dis & f20
                c_rr = dis & ~f20 & rrl
                c_star = c_zw = np.zeros(len(l), bool)
                c_ot = dis & ~c_fs & ~c_rr
                n, ls, gs = len(l), l.mean(), g.mean()
                nl, ng = np.sum(l & ~g), np.sum(~l & g)
            else:
                if zmin is not None:
                    sel = sel & (z > zmin)
                l, g = lss[sel], gz[sel].astype(bool)
                dis = l != g
                c_star = dis & star[sel]
                c_zw = dis & ~c_star & ((z[sel] <= 0.001) | (z[sel] >= zmax))
                c_fs = dis & ~c_star & ~c_zw & ~goodfs[sel]
                c_rr = np.zeros(len(l), bool)
                c_ot = dis & ~c_fs & ~c_star & ~c_zw
                n, ls, gs = sel.sum(), l.mean(), g.mean()
                nl, ng = np.sum(l & ~g), np.sum(~l & g)
            rows.append((tr, prog, int(n), float(ls), float(gs), float(1 - dis.mean()), int(dis.sum()),
                         int(nl), int(ng), int(c_star.sum()), int(c_zw.sum()), int(c_fs.sum()),
                         int(c_rr.sum()), int(c_ot.sum())))
            print(rows[-1], flush=True)
        np.save(os.path.join(HERE, f'goodz_rows_{prog}{tag}.npy'), np.array(rows, dtype=object))
    rows = []
    for prog in PROGS:
        fn = os.path.join(HERE, f'goodz_rows_{prog}{tag}.npy')
        if os.path.exists(fn):
            rows += [tuple(r) for r in np.load(fn, allow_pickle=True)]

    lines = ['**Success rates**', '',
             '| Tracer | Program | Rows | LSS success | GOOD_Z_* success | Agreement | Disagree | LSS yes, GOOD_Z no | LSS no, GOOD_Z yes |',
             '|---|---|---|---|---|---|---|---|---|']
    for r in rows:
        lines.append(f'| {r[0]} | {r[1]} | {r[2]:,} | {r[3]:.5f} | {r[4]:.5f} | {100 * r[5]:.3f}% | '
                     f'{r[6]:,} | {r[7]:,} | {r[8]:,} |')
    lines += ['', '**Causes of disagreement** (each disagreeing row counted once)', '',
              '| Tracer | Program | Disagree | Star | z out of range | Fiberstatus bit 20 | Redrock-only low-z QSO | Other |',
              '|---|---|---|---|---|---|---|---|']
    for r in rows:
        lines.append(f'| {r[0]} | {r[1]} | {r[6]:,} | {r[9]:,} | {r[10]:,} | {r[11]:,} | {r[12]:,} | {r[13]:,} |')
    open(os.path.join(HERE, f'goodz_summary{tag}.txt'), 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    args = sys.argv[1:]
    zmin = None
    if '--zmin' in args:
        i = args.index('--zmin')
        zmin = float(args[i + 1])
        del args[i:i + 2]
    main(args or list(PROGS), zmin)
