"""
Build nevis_stats.pdf from the stats_{dark,dark1b,bright}.txt files written by
nevis_stats.py.  Re-run after nevis_stats.py to refresh.

Authors: James Rohlf and Claude Opus 5.5
Last revised: 2026-12-10
"""
import os
import re
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

HERE = os.path.dirname(os.path.abspath(__file__))
PROGS = ['dark', 'dark1b', 'bright']
GOODZ = {'LRG': 'GOOD_Z_LRG', 'LGE': 'GOOD_Z_LRG', 'QSO': 'GOOD_Z_QSO'}


def parse(prog):
    txt = open(os.path.join(HERE, f'stats_{prog}.txt')).read().splitlines()
    cat, tracers, cur = {}, [], None
    for ln in txt:
        m = re.search(r'raw rows=([\d,]+)\s+after cut_specdat.*?=([\d,]+) \(([\d.]+)\)\s+'
                      r'TARGETID<0 rows=([\d,]+)\s+dup .*?keys=([\d,]+)', ln)
        if m:
            cat.update(raw=m[1], cut=m[2], frac=m[3], sky=m[4], dup=m[5])
        m = re.search(r'GOOD_SPEC fraction: raw=([\d.]+)\s+after cut=([\d.]+)', ln)
        if m:
            cat.update(gs_raw=m[1], gs_cut=m[2])
        m = re.match(rf'\s+{prog} / (\S+)', ln)
        if m:
            cur = {'tracer': m[1], 'cols': []}
            tracers.append(cur)
            continue
        if cur is None:
            continue
        m = re.search(r'N=([\d,]+)\s+unique TARGETID=([\d,]+)\s+tiles=([\d,]+)\s+nights=([\d,]+)', ln)
        if m:
            cur.update(N=m[1], utid=m[2], tiles=m[3], nights=m[4])
            cat.update(tiles=m[3], nights=m[4])
        m = re.search(r'LASTNIGHT (\d+) - (\d+)\s+fibers=([\d,]+)', ln)
        if m:
            cur.update(n0=m[1], n1=m[2], fibers=m[3])
            cat.update(n0=m[1], n1=m[2])
        m = re.search(r'success rate \(LSS def\) = ([\d.]+)\s+(GOOD_Z_\w+) = ([\d.]+)\s+agree=([\d.]+)', ln)
        if m:
            cur.update(suc=m[1], gzname=m[2], gz=m[3], agree=m[4])
        m = re.search(r'GALAXY=([\d.]+)\s+QSO=([\d.]+)\s+STAR=([\d.]+)', ln)
        if m:
            cur.update(gal=m[1], qso=m[2], star=m[3])
        m = re.match(r'\s+(Z|ZERR|DELTACHI2|TSNR2_\w+|COADD_EXPTIME)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s*$', ln)
        if m:
            cur['cols'].append(list(m.groups()))
    return cat, tracers


def table_page(pdf, title, header, rows, notes=None, colw=None, fs=8, rowh=0.034):
    fig = plt.figure(figsize=(11, 8.5))
    fig.text(0.05, 0.94, title, fontsize=15, weight='bold')
    top = 0.91
    if notes:
        fig.text(0.05, top, '\n'.join(notes), fontsize=8.5, va='top')
        top -= 0.022 * len(notes) + 0.02
    h = rowh * (len(rows) + 1)
    ax = fig.add_axes([0.04, top - h, 0.92, h])
    ax.axis('off')
    t = ax.table(cellText=rows, colLabels=header, loc='upper center',
                 cellLoc='center', colWidths=colw, bbox=[0, 0, 1, 1])
    t.auto_set_font_size(False)
    t.set_fontsize(fs)
    for (r, c), cell in t.get_celld().items():
        if r == 0:
            cell.set_facecolor('#dde4ee')
            cell.set_text_props(weight='bold')
        elif r % 2 == 0:
            cell.set_facecolor('#f5f5f5')
    pdf.savefig(fig)
    plt.close(fig)


def main():
    data = {p: parse(p) for p in PROGS}
    out = os.path.join(HERE, 'nevis_stats.pdf')
    with PdfPages(out) as pdf:
        # page 1: catalog level
        hdr = ['Program', 'Raw rows', 'After cut', 'Kept frac', 'Sky rows\n(TARGETID<0)',
               'Dup (TID,TILE)', 'GOOD_SPEC\nafter cut', 'Tiles', 'Nights', 'LASTNIGHT range']
        rows = [[p, c['raw'], c['cut'], c['frac'], c['sky'], c['dup'], c['gs_cut'],
                 c['tiles'], c['nights'], f"{c['n0']} - {c['n1']}"]
                for p, (c, _) in data.items()]
        notes = [
            'Source: DA3/LSS/nevis-v2/datcomb_{dark,dark1b,bright}_spec_zdone.fits (redshift catalogs, one row per TARGETID x TILEID coadd).',
            'Cut: LSS.common_tools.cut_specdat(dz, fibstatusbits=[13,14]) -- ZWARN != 999999; no NODATA / BAD_SPECQA / BAD_PETALQA in ZWARN_MTL;',
            '        COADD_FIBERSTATUS bits 13, 14 clear.  NO bad-fiber, petal-night or spike masks applied.',
            'Most removed rows are sky fibers (TARGETID < 0).  No duplicate (TARGETID, TILEID) rows in any program.',
            'Bright program ends 20260111; dark and dark1b run to 20260414.',
        ]
        table_page(pdf, 'nevis-v2 redshift catalogs: catalog-level stats', hdr, rows, notes, fs=8.5,
                   colw=[0.07, 0.10, 0.10, 0.07, 0.11, 0.09, 0.09, 0.07, 0.07, 0.17], rowh=0.05)

        # page 2: per-tracer summary
        hdr = ['Program', 'Tracer', 'N obs', 'Unique\nTARGETID', 'Fibers', 'Success\n(LSS def)',
               'GOOD_Z_*', 'GOOD_Z_*\nflag', 'Agree', 'GALAXY', 'QSO', 'STAR', 'Mean z\n(succ.)']
        rows = []
        for p, (_, trs) in data.items():
            for t in trs:
                zmean = next((c[1] for c in t['cols'] if c[0] == 'Z'), '')
                rows.append([p, t['tracer'], t['N'], t['utid'], t['fibers'], t['suc'], t['gz'],
                             t['gzname'], t['agree'], t['gal'], t['qso'], t['star'],
                             f'{float(zmean):.3f}'])
        notes = [
            'Tracer selection by DESI_TARGET / BGS_TARGET bits (ELG_LOPnotqso = ELG_LOP & ~QSO; ELGnotqso = ELG & ~QSO).',
            'Success (LSS goodz_infull): LRG, LGE: ZWARN==0 & DELTACHI2>15 (z<1.5 cap NOT applied);  ELG: o2c > 0.9;',
            '        BGS: ZWARN==0 & DELTACHI2>40;  QSO: Redrock ZWARN==0 only (afterburner Z not in spec files -- placeholder).',
            'GOOD_Z_*: data-team flag in nevis.  "Agree" = fraction of rows where GOOD_Z_* and the LSS definition give the same answer.',
            'GOOD_Z_ELG reproduces o2c>0.9; GOOD_Z_LRG / GOOD_Z_BGS are stricter by 1.5-2.6 / ~1 percentage points; GOOD_Z_QSO is a different criterion.',
            'Max successful z exceeds 6 for LRG, LGE and BGS: a few QSO/star fits pass the DELTACHI2 cut.',
        ]
        table_page(pdf, 'nevis-v2: per-tracer summary', hdr, rows, notes, fs=7.5,
                   colw=[0.06, 0.11, 0.08, 0.08, 0.05, 0.07, 0.07, 0.10, 0.06, 0.07, 0.06, 0.06, 0.07], rowh=0.042)

        # per-program column stats
        for p, (_, trs) in data.items():
            hdr = ['Tracer', 'Column', 'Mean', 'Std', 'Min', 'Max']
            rows = []
            for t in trs:
                for i, c in enumerate(t['cols']):
                    rows.append([t['tracer'] if i == 0 else ''] + c)
            per = 4 * len(trs[0]['cols'])   # 4 tracers per page
            for k in range(0, len(rows), per):
                table_page(pdf, f'nevis-v2 {p}: column stats' + (' (cont.)' if k else ''),
                           hdr, rows[k:k + per],
                           ['Z and ZERR over successes only; other columns over all rows passing the cut.'],
                           colw=[0.16, 0.18, 0.16, 0.16, 0.16, 0.16], fs=7.5, rowh=0.024)
    print('wrote', out)


if __name__ == '__main__':
    main()
