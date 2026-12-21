"""
Per-fiber redshift-success test (Krolewski method, analytic) on nevis-v2.

Reads the redshift catalogs datcomb_{prog}_spec_zdone.fits, applies
LSS.common_tools.cut_specdat(dz, fibstatusbits=[13,14]) and NO masks.

Per observation i: success s_i (LSS goodz_infull definition:
    LRG/LGE ZWARN==0 & DELTACHI2>15 & Z<1.5;  ELG o2c>0.9;
    BGS ZWARN==0 & DELTACHI2>40;  QSO = LSS QSO selection, see qso_lss_success) and model
probability p_i = empirical success rate vs TSNR2_<tracer> (fitted here,
100 quantile bins, linear interpolation).  Per fiber:

    P_low   = P(S <= sum s_i)  for S ~ Poisson-binomial(p_i), computed EXACTLY
              by DFT of the characteristic function (replaces Krolewski's
              3M-draw Monte Carlo; no sampling noise)
    NSIG    = norm.ppf(P_low)            <- same definition as Krolewski n_sig_sim
    NSIG_GAUSS = (sum s_i - sum p_i) / sqrt(sum p_i (1 - p_i))   (reference only;
              over-states significance when expected failures are few)
Flag NSIG <= -4 with n_obs >= 10.  The exact tail is computed only for fibers
with NSIG_GAUSS <= -2.5 (Gaussian over-states deficits when p > 0.5, so no
other fiber can reach -4); the rest keep NSIG = NSIG_GAUSS (EXACT=0).  Numerical floor: P_low = 1e-10 -> NSIG = -6.36;
fibers at the floor are reported as <= floor (use NSIG_GAUSS to rank them).

Usage:  python perfiber.py TRACER [TRACER ...] [--lrgveto] [--resume]
        --resume: skip tracers whose krolewski_*.txt and .png exist; otherwise restart
        from the obs_*.fits + model_*.txt checkpoint if present (skips the datcomb read)
        --lrgveto (LRG/LGE): apply the LRG imaging veto first (common_tools.add_veto_col
        left join on TARGETID, keep lrg_mask == 0); outputs get suffix _lrgveto and
        krolewski_<TRACER>_lrgveto.txt (FIBER raw_success_rate model_prediction_success_rate Nsigma)
        TRACER in LRG, ELG_LOPnotqso, QSO, LGE, BGS_BRIGHT
Writes (in this directory):
    obs_<TRACER>.fits        reduced per-observation table (reused by later tests)
    perfiber_<TRACER>.txt    per-fiber table
    flagged_<TRACER>.txt     flagged fibers
    model_<TRACER>.txt       success-vs-TSNR2 model
    perfiber_<TRACER>.png    plots

Authors: James Rohlf and Claude Opus 5.5
Last revised: 2026-12-10 (v2: LRG z<1.5 cap, LSS QSO selection)
"""
import os
import sys
import numpy as np
import fitsio
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, os.environ.get('LSS_PY', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '..', 'py')))
from LSS.common_tools import cut_specdat, add_veto_col
from desitarget.targetmask import desi_mask, bgs_mask

BASE = '/global/cfs/cdirs/desi/survey/catalogs/DA3/LSS/nevis-v2'
BADLIST = '/global/cfs/cdirs/desi/survey/catalogs/DA3/LSS/nevis-v2test/unique_badfibers_time-dependent.txt'
HERE = os.path.dirname(os.path.abspath(__file__))
SCRATCH = os.environ.get('NEVIS_CHECKS_SCRATCH',
                         os.path.join(os.environ.get('PSCRATCH', '/tmp'), 'dr3-nevis-checks', 'perfiber'))
os.makedirs(SCRATCH, exist_ok=True)
NSIG_CUT, NMIN = -4.0, 10

CFG = {   # tracer: (program, tsnr2 column)
    'LRG': ('dark', 'TSNR2_LRG'),
    'ELG_LOPnotqso': ('dark', 'TSNR2_ELG'),
    'QSO': ('dark', 'TSNR2_QSO'),
    'LGE': ('dark1b', 'TSNR2_LRG'),
    'BGS_BRIGHT': ('bright', 'TSNR2_BGS'),
}
COLS = ['TARGETID', 'TILEID', 'LASTNIGHT', 'FIBER', 'LOCATION', 'COADD_FIBERSTATUS',
        'DESI_TARGET', 'BGS_TARGET', 'ZWARN', 'ZWARN_MTL', 'Z', 'DELTACHI2',
        'OII_FLUX', 'OII_FLUX_IVAR', 'TSNR2_LRG', 'TSNR2_ELG', 'TSNR2_QSO', 'TSNR2_BGS']


def select(tracer, d):
    dt = d['DESI_TARGET']
    if tracer == 'LRG':
        return (dt & desi_mask['LRG']) > 0
    if tracer == 'LGE':
        return (dt & desi_mask['LGE']) > 0
    if tracer == 'QSO':
        return (dt & desi_mask['QSO']) > 0
    if tracer == 'ELG_LOPnotqso':
        return ((dt & desi_mask['ELG_LOP']) > 0) & ((dt & desi_mask['QSO']) == 0)
    if tracer == 'BGS_BRIGHT':
        return (d['BGS_TARGET'] & bgs_mask['BGS_BRIGHT']) > 0


ZC = '/global/cfs/cdirs/desi/spectro/redux/nevis/zcatalog/v2/main'


def qso_lss_success(d, prog):
    """LSS QSO success (qso_catalog_maker QSO-target branch + goodz_infull),
    recomputed from the raw zcatalog afterburner columns and matched to the
    datcomb rows on (TARGETID, TILEID):
        SPECTYPE=='QSO' | IS_QSO_MGII | max(C_*) > 0.99,  OBJTYPE=='TGT'.
    The COADD_FIBERSTATUS requirement of qso_catalog_maker is NOT applied here:
    fiberstatus QA is handled for all tracers by cut_specdat, so a QA-flagged
    observation is not counted as a redshift failure for QSO only."""
    m = fitsio.FITS(f'{ZC}/ztile-main-{prog}-cumulative.fits')[1]
    dt = m.read(columns=['DESI_TARGET'])['DESI_TARGET']
    rows = np.where((dt & desi_mask['QSO']) > 0)[0]
    a = m.read(columns=['TARGETID', 'TILEID', 'OBJTYPE'], rows=rows)
    e = fitsio.read(f'{ZC}/ztile-main-{prog}-cumulative-extra.fits',
                    columns=['SPECTYPE', 'IS_QSO_MGII', 'C_LYA', 'C_CIV', 'C_CIII', 'C_MgII',
                             'C_Hbeta', 'C_Halpha'], rows=rows)
    qn = np.nan_to_num(np.max(np.vstack([e[c] for c in ('C_LYA', 'C_CIV', 'C_CIII', 'C_MgII',
                                                        'C_Hbeta', 'C_Halpha')]), axis=0), nan=0)
    ok = ((np.char.strip(e['SPECTYPE'].astype(str)) == 'QSO') | e['IS_QSO_MGII'].astype(bool)
          | (qn > 0.99)) & (np.char.strip(a['OBJTYPE'].astype(str)) == 'TGT')
    ka = np.empty(len(a), dtype=[('t', 'i8'), ('l', 'i8')])
    ka['t'], ka['l'] = a['TARGETID'], a['TILEID']
    kd = np.empty(len(d), dtype=[('t', 'i8'), ('l', 'i8')])
    kd['t'], kd['l'] = d['TARGETID'], d['TILEID']
    o = np.argsort(ka)
    pos = np.clip(np.searchsorted(ka[o], kd), 0, len(ka) - 1)
    hit = ka[o][pos] == kd
    print(f'[QSO] matched {hit.sum():,} / {len(d):,} datcomb rows to zcatalog', flush=True)
    assert hit.all(), 'unmatched QSO rows'
    return ok[o][pos]


def success(tracer, d, prog=None):
    if tracer in ('LRG', 'LGE'):
        return (d['ZWARN'] == 0) & (d['DELTACHI2'] > 15) & (d['Z'] < 1.5)
    if tracer.startswith('ELG'):
        with np.errstate(divide='ignore', invalid='ignore'):
            o2c = (np.log10(d['OII_FLUX'] * np.sqrt(d['OII_FLUX_IVAR']))
                   + 0.2 * np.log10(d['DELTACHI2']))
        return np.nan_to_num(o2c, nan=-99) > 0.9
    if tracer.startswith('BGS'):
        return (d['ZWARN'] == 0) & (d['DELTACHI2'] > 40)
    if tracer == 'QSO':
        return qso_lss_success(d, prog)


def fit_model(t, s, nbin=100):
    edges = np.unique(np.quantile(t, np.linspace(0, 1, nbin + 1)))
    idx = np.clip(np.searchsorted(edges, t, side='right') - 1, 0, len(edges) - 2)
    n = np.bincount(idx, minlength=len(edges) - 1)
    k = np.bincount(idx, weights=s, minlength=len(edges) - 1)
    cen = np.bincount(idx, weights=t, minlength=len(edges) - 1) / np.maximum(n, 1)
    rate = k / np.maximum(n, 1)
    p = np.interp(t, cen, rate)
    return np.clip(p, 1e-4, 1 - 1e-4), cen, rate, n


def poibin_lower_tail(p, k):
    """Exact P(S <= k), S = sum of Bernoulli(p_i), via DFT-CF (Hong 2013)."""
    n = len(p)
    if k >= n:
        return 1.0
    w = 2 * np.pi / (n + 1)
    z = np.exp(1j * w * np.arange(n + 1))
    # log prod_j (1 - p_j + p_j z_l), chunked over j for memory
    logphi = np.zeros(n + 1, dtype=complex)
    for a in range(0, n, 1000):
        pj = p[a:a + 1000, None]
        logphi += np.log(1 - pj + pj * z[None, :]).sum(axis=0)
    full = np.exp(logphi)
    pmf = np.real(np.fft.fft(full)) / (n + 1)
    pmf = np.clip(pmf, 0, None)
    return float(min(1.0, pmf[:k + 1].sum()))


def read_badlist():
    out = {}
    for ln in open(BADLIST):
        f = ln.split()
        if f:
            out[int(f[0])] = [int(x) for x in f[1:]]
    return out


def run(tracer, veto=False, resume=False):
    prog, tcol = CFG[tracer]
    tag = '_lrgveto' if veto else ''
    out_final = [os.path.join(HERE, f'krolewski_{tracer}{tag}.txt'),
                 os.path.join(HERE, f'perfiber_{tracer}{tag}.png')]
    big = os.path.join(SCRATCH, f'obs_{tracer}{tag}.fits')
    model_fn = os.path.join(HERE, f'model_{tracer}{tag}.txt')
    if resume and all(os.path.exists(f) and os.path.getsize(f) > 0 for f in out_final):
        print(f'[{tracer}{tag}] resume: outputs exist, skipping', flush=True)
        return
    if resume and os.path.exists(big) and os.path.exists(model_fn):
        # stage 1 checkpoint: per-observation table (cut, veto, success, model p)
        print(f'[{tracer}{tag}] resume: loading {big}', flush=True)
        d = fitsio.read(big)
        s, t, p = d['SUCCESS'].astype(bool), d['TSNR2'].astype('f8'), d['P_MODEL'].astype('f8')
        cen, rate, nb = np.loadtxt(model_fn, unpack=True)
        print(f'[{tracer}] N obs={len(d):,}  success={s.mean():.4f}', flush=True)
    else:
        d, s, t, p, cen, rate = stage1(tracer, prog, tcol, tag, veto, big, model_fn)
    perfiber_stage(tracer, prog, tcol, tag, veto, d, s, p, cen, rate)


def stage1(tracer, prog, tcol, tag, veto, big, model_fn):
    print(f'[{tracer}] reading {prog} ...', flush=True)
    d = fitsio.read(f'{BASE}/datcomb_{prog}_spec_zdone.fits', columns=COLS)
    d = cut_specdat(d, fibstatusbits=[13, 14])
    d = d[select(tracer, d)]
    if veto:
        # LRG imaging veto: left join lrg_mask on TARGETID (DA3 = DR9 imaging,
        # targetsDR9v1.1.1), keep lrg_mask == 0 (unmatched rows get -1 -> dropped)
        tarver = 'targetsDR9v3.0.0' if tracer == 'LGE' else 'targetsDR9v1.1.1'
        n0 = len(d)
        d = add_veto_col(d, tracer, tracer_mask='lrg', tarver=tarver).as_array()
        nm = np.sum(d['lrg_mask'] < 0)
        d = d[d['lrg_mask'] == 0]
        print(f'[{tracer}] lrg veto ({tarver}): {n0:,} -> {len(d):,} obs '
              f'({1 - len(d) / n0:.4f} removed; {nm:,} with no mask match)', flush=True)
    s = success(tracer, d, prog)
    t = d[tcol].astype('f8')
    good_t = np.isfinite(t) & (t > 0)
    print(f'[{tracer}] N obs={len(d):,}  success={s.mean():.4f}  bad TSNR2 rows dropped={np.sum(~good_t):,}',
          flush=True)
    d, s, t = d[good_t], s[good_t], t[good_t]
    p, cen, rate, nb = fit_model(t, s)
    np.savetxt(model_fn, np.c_[cen, rate, nb], header=f'{tcol}_bin_mean success_rate n', fmt='%.6g')

    # reduced per-observation table for later tests (= resume checkpoint)
    obs = np.zeros(len(d), dtype=[('TARGETID', 'i8'), ('TILEID', 'i4'), ('LASTNIGHT', 'i4'),
                                  ('FIBER', 'i4'), ('PETAL', 'i2'), ('LOCATION', 'i4'),
                                  ('Z', 'f8'), ('TSNR2', 'f4'), ('SUCCESS', 'bool'), ('P_MODEL', 'f8')])
    for c in ('TARGETID', 'TILEID', 'LASTNIGHT', 'FIBER', 'LOCATION', 'Z'):
        obs[c] = d[c]
    obs['PETAL'] = d['FIBER'] // 500
    obs['TSNR2'], obs['SUCCESS'], obs['P_MODEL'] = t, s, p
    # large table -> pscratch (home quota), symlinked here; write-then-rename so
    # an interrupted write never leaves a truncated checkpoint
    tmp = big + '.tmp'
    fitsio.write(tmp, obs, clobber=True)
    os.replace(tmp, big)
    link = os.path.join(HERE, os.path.basename(big))
    if not os.path.lexists(link):
        os.symlink(big, link)
    return obs, s, t, p, cen, rate


def perfiber_stage(tracer, prog, tcol, tag, veto, d, s, p, cen, rate):
    # per-fiber
    fib = d['FIBER']
    nf = 5000
    n = np.bincount(fib, minlength=nf)
    ns = np.bincount(fib, weights=s, minlength=nf)
    sp = np.bincount(fib, weights=p, minlength=nf)
    var = np.bincount(fib, weights=p * (1 - p), minlength=nf)
    has = n > 0
    nsig_g = np.full(nf, np.nan)
    nsig_g[has] = (ns[has] - sp[has]) / np.sqrt(var[has])
    # exact Poisson-binomial lower tail per fiber
    from scipy.stats import norm
    order_f = np.argsort(fib, kind='stable')
    bounds = np.r_[0, np.cumsum(n)]
    psort = p[order_f]
    # Exact tail only where it can matter: with success rates > 0.5 the
    # Gaussian approximation over-states (never under-states) the deficit, so
    # fibers with NSIG_GAUSS > -2.5 cannot reach NSIG <= -4.  They keep the
    # Gaussian value (EXACT=0).
    plow = np.full(nf, np.nan)
    exact = has & (nsig_g <= -2.5)
    plow[has] = norm.cdf(nsig_g[has])
    for f in np.where(exact)[0]:
        plow[f] = poibin_lower_tail(psort[bounds[f]:bounds[f + 1]], int(ns[f]))
    PFLOOR = 1e-10   # DFT-CF absolute accuracy ~1e-13
    nsig = np.full(nf, np.nan)
    nsig[has] = norm.ppf(np.clip(plow[has], PFLOOR, 1 - 1e-16))
    print(f'[{tracer}] exact tail computed for {exact.sum()} fibers', flush=True)
    fibers = np.arange(nf)
    flag = has & (n >= NMIN) & (nsig <= NSIG_CUT)

    bad = read_badlist()
    inlist = np.isin(fibers, list(bad))
    always = np.isin(fibers, [f for f, v in bad.items() if not v])

    hdr = 'FIBER PETAL N_OBS N_SUC FRAC_SUC SUM_P EXP_FRAC P_LOW NSIG NSIG_GAUSS EXACT IN_BADLIST'
    rows = np.c_[fibers[has], fibers[has] // 500, n[has], ns[has], ns[has] / n[has],
                 sp[has], sp[has] / n[has], plow[has], nsig[has], nsig_g[has], exact[has], inlist[has]]
    np.savetxt(os.path.join(HERE, f'perfiber_{tracer}{tag}.txt'), rows, header=hdr,
               fmt=['%d', '%d', '%d', '%d', '%.5f', '%.2f', '%.5f', '%.3e', '%.3f', '%.3f', '%d', '%d'])
    order = np.lexsort((nsig_g[flag], nsig[flag]))
    ff = fibers[flag][order]
    np.savetxt(os.path.join(HERE, f'flagged_{tracer}{tag}.txt'),
               np.c_[ff, ff // 500, n[ff], ns[ff] / n[ff], sp[ff] / n[ff], nsig[ff], nsig_g[ff], inlist[ff]],
               header='FIBER PETAL N_OBS FRAC_SUC EXP_FRAC NSIG NSIG_GAUSS IN_BADLIST  (NSIG floor -6.36)',
               fmt=['%d', '%d', '%d', '%.4f', '%.4f', '%.2f', '%.2f', '%d'])

    # compact Krolewski-style table requested for the veto runs
    np.savetxt(os.path.join(HERE, f'krolewski_{tracer}{tag}.txt'),
               np.c_[fibers[has], ns[has] / n[has], sp[has] / n[has], nsig[has]],
               header='FIBER raw_success_rate model_prediction_success_rate Nsigma',
               fmt=['%d', '%.5f', '%.5f', '%.3f'])

    nflag = flag.sum()
    print(f'[{tracer}] fibers with data={has.sum():,}  flagged (nsig<={NSIG_CUT}, n>={NMIN})={nflag}  '
          f'of which in current list={np.sum(flag & inlist)}  NOT in list={np.sum(flag & ~inlist)}', flush=True)
    print(f'[{tracer}] listed fibers with data={np.sum(inlist & has)}  of those flagged={np.sum(inlist & flag)}  '
          f'listed always-masked not flagged={np.sum(always & has & ~flag)}', flush=True)
    print(f'[{tracer}] median nsig={np.nanmedian(nsig[has & (n >= NMIN)]):.2f}  '
          f'(Gaussian n_sigma would flag {np.sum(has & (n >= NMIN) & (nsig_g <= NSIG_CUT))})', flush=True)

    # plots
    fig, ax = plt.subplots(2, 2, figsize=(14, 9))
    a = ax[0, 0]
    a.plot(cen, rate, '.-', ms=3)
    a.set_xlabel(tcol); a.set_ylabel('success rate'); a.set_title(f'{tracer}: model (success vs {tcol})')
    a = ax[0, 1]
    ok = has & (n >= NMIN)
    a.scatter(fibers[ok], nsig[ok], s=2, c='0.5', label='fibers')
    a.scatter(fibers[ok & inlist], nsig[ok & inlist], s=10, marker='^', facecolors='none',
              edgecolors='tab:orange', label='in current bad list')
    a.scatter(fibers[flag], nsig[flag], s=8, c='k', label=f'flagged (nsig<={NSIG_CUT:g})')
    a.axhline(NSIG_CUT, color='r', lw=0.8, ls='--')
    for b in range(1, 10):
        a.axvline(500 * b, color='0.85', lw=0.5)
    a.set_xlabel('FIBER'); a.set_ylabel('n_sigma'); a.set_title(f'{tracer}: per-fiber n_sigma (exact tail; floor -6.4)')
    a.legend(fontsize=8, loc='lower left')
    a = ax[1, 0]
    a.hist(nsig[ok], bins=np.linspace(-8, 6, 71), histtype='step', color='k', label='all')
    a.hist(nsig[ok & ~inlist], bins=np.linspace(-8, 6, 71), histtype='step', color='tab:blue',
           label='not in bad list')
    xx = np.linspace(-6, 6, 200)
    a.plot(xx, ok.sum() * 0.2 * np.exp(-xx ** 2 / 2) / np.sqrt(2 * np.pi), 'r:', label='N(0,1)')
    a.set_yscale('log'); a.set_ylim(0.5, None)
    a.set_xlabel('n_sigma'); a.legend(fontsize=8); a.set_title('n_sigma distribution (n_obs>=10)')
    a = ax[1, 1]
    a.scatter(sp[ok] / n[ok], ns[ok] / n[ok], s=2, c='0.5')
    a.scatter(sp[flag] / n[flag], ns[flag] / n[flag], s=8, c='k')
    lo = min((ns[ok] / n[ok]).min(), (sp[ok] / n[ok]).min())
    a.plot([lo, 1], [lo, 1], 'r-', lw=0.8)
    a.set_xlabel('expected success fraction'); a.set_ylabel('observed success fraction')
    a.set_title('per-fiber observed vs model')
    fig.suptitle(f'nevis-v2 {prog} {tracer}{" (lrg_mask==0)" if veto else ""}: {nflag} flagged fibers  '
                 f'({np.sum(flag & ~inlist)} not in nevis-v2test bad list)')
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, f'perfiber_{tracer}{tag}.png'), dpi=110)
    plt.close(fig)


if __name__ == '__main__':
    args = sys.argv[1:]
    veto = '--lrgveto' in args
    resume = '--resume' in args
    args = [a for a in args if a not in ('--lrgveto', '--resume')]
    for tr in (args or list(CFG)):
        if veto and tr not in ('LRG', 'LGE'):
            print(f'--lrgveto only applies to LRG/LGE; skipping {tr}')
            continue
        run(tr, veto=veto, resume=resume)
