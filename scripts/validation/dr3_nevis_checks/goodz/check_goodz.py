"""
Check the data-team GOOD_Z_* flags in nevis-v2 against the LSS definitions.

Part A -- QSO (dark, QSO targets):
  Recompute the LSS QSO success independently, following
  LSS.qso_cat_utils.qso_catalog_maker (QSO-target branch) + goodz_infull:
      QSO_MASKBITS > 0  with bits from
          SPECTYPE == 'QSO'          (Redrock, REDSHIFTS spectype)
          IS_QSO_MGII
          max(C_LYA, C_CIV, C_CIII, C_MgII, C_Hbeta, C_Halpha) > 0.99
          IS_QSO_QN_NEW_RR & (QN > 0.99)
      then zeroed if OBJTYPE != 'TGT' or COADD_FIBERSTATUS not in {0, 8}
  from the raw zcatalog columns in
      redux/nevis/zcatalog/v2/main/ztile-main-dark-cumulative{,-extra}.fits
  and compare with GOOD_Z_QSO in (i) that zcatalog and (ii) the LSS
  datcomb_dark_spec_zdone.fits (matched on TARGETID, TILEID).

Part B -- LRG / BGS_BRIGHT disagreements in datcomb after
  cut_specdat(fibstatusbits=[13,14]), split by cause:
      Z >= 1.5 (LRG cap in both goodz_infull and GOOD_Z_LRG)
      COADD_FIBERSTATUS not in {0, 8}   (data-team fiberstatus requirement)
      other

Writes goodz_report.txt and example TARGETID lists in this directory.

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
from desispec.maskbits import fibermask

HERE = os.path.dirname(os.path.abspath(__file__))
ZC = '/global/cfs/cdirs/desi/spectro/redux/nevis/zcatalog/v2/main'
LSSD = '/global/cfs/cdirs/desi/survey/catalogs/DA3/LSS/nevis-v2'
lines = []


def out(x=''):
    print(x, flush=True)
    lines.append(str(x))


def skey(tid, tile):
    k = np.empty(len(tid), dtype=[('t', 'i8'), ('l', 'i8')])
    k['t'] = tid
    k['l'] = tile
    return k


def bits_of(fs):
    fs = fs.astype(np.int64)
    names = {b: n for n, b in [(n, int(np.log2(fibermask.mask(n)))) for n in fibermask.names()]}
    return '  '.join(f'{b}({names.get(b, "?")}):{np.sum((fs & 2**b) > 0):,}'
                     for b in range(31) if np.any((fs & 2**b) > 0))


def part_a():
    out('=' * 90)
    out('PART A: GOOD_Z_QSO vs independent LSS QSO selection (dark, QSO targets)')
    out('=' * 90)
    m = fitsio.FITS(f'{ZC}/ztile-main-dark-cumulative.fits')[1]
    dt = m.read(columns=['DESI_TARGET'])['DESI_TARGET']
    rows = np.where((dt & desi_mask['QSO']) > 0)[0]
    out(f'ztile-main-dark-cumulative rows={len(dt):,}  QSO targets={len(rows):,}')
    a = m.read(columns=['TARGETID', 'TILEID', 'LASTNIGHT', 'FIBER', 'COADD_FIBERSTATUS',
                        'OBJTYPE', 'Z_BEST', 'SPECTYPE_BEST'], rows=rows)
    e = fitsio.read(f'{ZC}/ztile-main-dark-cumulative-extra.fits',
                    columns=['TARGETID', 'TILEID', 'Z', 'ZWARN', 'SPECTYPE', 'DELTACHI2',
                             'IS_QSO_MGII', 'IS_QSO_QN_NEW_RR', 'C_LYA', 'C_CIV', 'C_CIII',
                             'C_MgII', 'C_Hbeta', 'C_Halpha', 'Z_NEW', 'GOOD_Z_QSO', 'Z_QSO'],
                    rows=rows)
    assert np.all(a['TARGETID'] == e['TARGETID']) and np.all(a['TILEID'] == e['TILEID'])

    qn = np.max(np.vstack([e[c] for c in ('C_LYA', 'C_CIV', 'C_CIII', 'C_MgII', 'C_Hbeta',
                                         'C_Halpha')]), axis=0)
    qn = np.nan_to_num(qn, nan=0) > 0.99
    spec_qso = np.char.strip(e['SPECTYPE'].astype(str)) == 'QSO'
    mgii = e['IS_QSO_MGII'].astype(bool)
    newrr = e['IS_QSO_QN_NEW_RR'].astype(bool) & qn
    maskbits = (spec_qso * 2 + mgii * 4 + qn * 8 + newrr * 16).astype(int)
    fs = a['COADD_FIBERSTATUS'].astype(np.int64)
    objt = np.char.strip(a['OBJTYPE'].astype(str))
    goodfs = (fs == 0) | (fs == fibermask.RESTRICTED)
    bad = (objt != 'TGT') | ~goodfs
    maskbits[bad] = 0
    lss = maskbits > 0
    zlss = np.where(newrr, e['Z_NEW'], e['Z'])
    lss &= np.isfinite(zlss) & (zlss != 999999) & (zlss != 1e20)
    gz = e['GOOD_Z_QSO'].astype(bool)

    out(f'LSS success={lss.mean():.5f}   GOOD_Z_QSO={gz.mean():.5f}   agree={np.mean(lss == gz):.6f}')
    out(f'   LSS only (pass LSS, fail GOOD_Z_QSO): {np.sum(lss & ~gz):,}')
    out(f'   GOOD_Z_QSO only:                      {np.sum(~lss & gz):,}')
    both = lss & gz
    dzq = np.abs(zlss[both] - e['Z_QSO'][both])
    out(f'   among both-success: Z_QSO == LSS z for {np.mean(dzq < 1e-6):.6f};  max |dz|={dzq.max() if len(dzq) else 0:.3g}')
    zb = a['Z_BEST'][both]
    out(f'   Z_BEST == Z_QSO for {np.mean(np.abs(zb - e["Z_QSO"][both]) < 1e-6):.6f} of both-success QSO targets')

    for lab, sel in (('LSS_only', lss & ~gz), ('GOODZ_only', ~lss & gz)):
        if sel.sum() == 0:
            continue
        out(f'   {lab}: fiberstatus bits: {bits_of(fs[sel])}')
        out(f'   {lab}: OBJTYPE: {dict(zip(*np.unique(objt[sel], return_counts=True)))}')
        out(f'   {lab}: maskbits(before fs/objtype zeroing) spectype={np.sum(spec_qso[sel])} '
            f'mgii={np.sum(mgii[sel])} qn>0.99={np.sum(qn[sel])}')
        ex = np.c_[a['TARGETID'][sel], a['TILEID'][sel], a['LASTNIGHT'][sel], a['FIBER'][sel],
                   fs[sel], spec_qso[sel], mgii[sel], qn[sel]]
        np.savetxt(os.path.join(HERE, f'qso_{lab}_examples.txt'), ex[:200],
                   header='TARGETID TILEID LASTNIGHT FIBER COADD_FIBERSTATUS RR_QSO MGII QN099',
                   fmt='%d')
        out(f'   first examples ({lab}): ' + ', '.join(str(t) for t in a['TARGETID'][sel][:10]))

    # (ii) datcomb GOOD_Z_QSO vs zcatalog GOOD_Z_QSO, same rows
    d = fitsio.read(f'{LSSD}/datcomb_dark_spec_zdone.fits',
                    columns=['TARGETID', 'TILEID', 'DESI_TARGET', 'GOOD_Z_QSO', 'Z_QSO', 'Z_BEST'])
    d = d[(d['DESI_TARGET'] & desi_mask['QSO']) > 0]
    ka, kd = skey(a['TARGETID'], a['TILEID']), skey(d['TARGETID'], d['TILEID'])
    ia, idd = np.argsort(ka), np.argsort(kd)
    ka_s, kd_s = ka[ia], kd[idd]
    pos = np.searchsorted(ka_s, kd_s)
    pos = np.clip(pos, 0, len(ka_s) - 1)
    hit = ka_s[pos] == kd_s
    out(f'datcomb dark QSO-target rows={len(d):,}  matched in ztile={hit.sum():,}')
    zi = ia[pos[hit]]
    dd = d[idd][hit]
    out(f'   datcomb GOOD_Z_QSO == ztile GOOD_Z_QSO: {np.mean(dd["GOOD_Z_QSO"] == gz[zi]):.6f}')
    out(f'   datcomb GOOD_Z_QSO == independent LSS:  {np.mean(dd["GOOD_Z_QSO"] == lss[zi]):.6f}')


def part_b():
    out()
    out('=' * 90)
    out('PART B: GOOD_Z_LRG / GOOD_Z_BGS vs LSS definition, after cut_specdat(fibstatusbits=[13,14])')
    out('=' * 90)
    cols = ['TARGETID', 'TILEID', 'FIBER', 'LASTNIGHT', 'COADD_FIBERSTATUS', 'ZWARN', 'ZWARN_MTL',
            'Z', 'DELTACHI2', 'DESI_TARGET', 'BGS_TARGET', 'GOOD_Z_LRG', 'GOOD_Z_BGS', 'QAFIBERSTATUS']
    for prog, tracer, gcol in (('dark', 'LRG', 'GOOD_Z_LRG'), ('dark1b', 'LGE', 'GOOD_Z_LRG'),
                               ('bright', 'BGS_BRIGHT', 'GOOD_Z_BGS')):
        d = fitsio.read(f'{LSSD}/datcomb_{prog}_spec_zdone.fits', columns=cols)
        d = cut_specdat(d, fibstatusbits=[13, 14])
        if tracer == 'BGS_BRIGHT':
            d = d[(d['BGS_TARGET'] & bgs_mask['BGS_BRIGHT']) > 0]
            lss = (d['ZWARN'] == 0) & (d['DELTACHI2'] > 40)
        else:
            d = d[(d['DESI_TARGET'] & desi_mask[tracer]) > 0]
            lss = (d['ZWARN'] == 0) & (d['DELTACHI2'] > 15) & (d['Z'] < 1.5)
        gz = d[gcol].astype(bool)
        fs = d['COADD_FIBERSTATUS'].astype(np.int64)
        badfs = ~((fs == 0) | (fs == fibermask.RESTRICTED))
        diff = lss != gz
        out(f'{prog} {tracer}: N={len(d):,}  LSS (incl. z<1.5 for LRG)={lss.mean():.5f}  {gcol}={gz.mean():.5f}  '
            f'disagree={diff.sum():,} ({diff.mean():.5f})')
        out(f'   LSS-pass & {gcol}-fail: {np.sum(lss & ~gz):,}   of which COADD_FIBERSTATUS not in {{0,8}}: '
            f'{np.sum(lss & ~gz & badfs):,}   other: {np.sum(lss & ~gz & ~badfs):,}')
        out(f'   {gcol}-pass & LSS-fail: {np.sum(~lss & gz):,}')
        out(f'   rows with COADD_FIBERSTATUS not in {{0,8}} after cut_specdat: {badfs.sum():,} '
            f'({badfs.mean():.5f}); success among them (LSS def) = {lss[badfs].mean() if badfs.any() else np.nan:.4f}')
        out(f'   their bits: {bits_of(fs[badfs])}')
        out(f'   LSS success if those rows were also cut: {lss[~badfs].mean():.5f}  '
            f'(vs {gcol} on same rows {gz[~badfs].mean():.5f}, agree {np.mean(lss[~badfs] == gz[~badfs]):.6f})')
        other = lss & ~gz & ~badfs
        if other.any():
            out('   unexplained examples: ' + ', '.join(str(t) for t in d['TARGETID'][other][:10]))


if __name__ == '__main__':
    part_a()
    part_b()
    with open(os.path.join(HERE, 'goodz_report.txt'), 'w') as f:
        f.write('\n'.join(lines) + '\n')
