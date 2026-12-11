#!/usr/bin/env python
"""LRG redshift-failure heatmaps per petal per night, plus an interactive viewer.

Input : ../perfiber/obs_<T>{_lrgveto}.fits  (one row per observation after
        cut_specdat; SUCCESS and P_MODEL from perfiber.py, model refitted
        after the LRG veto)
Output: petalnight_<T>{tag}.txt   all petal-nights: N, NFAIL, EXP_FAIL, NSIG
        petalnight_<T>{tag}_<sel>.html  standalone Bokeh viewer:
            top    = heatmap petal x night (colour NSIG or failure rate)
            bottom = focal plane for the chosen night (click a heatmap cell,
                     use the dropdown, or prev/next); each fibre coloured by
                     its failures that night
"Night" = LASTNIGHT of the tile (the spec files carry no per-exposure night).
NSIG    = norm.ppf(P(NFAIL' >= NFAIL)) style lower-tail on successes, exact
          Poisson-binomial when the Gaussian value is <= -2.5 (as in perfiber.py).
          Negative = more failures than the TSNR2 model predicts.

Usage: python petalnight.py [--tracer LRG] [--lrgveto] [--nights 10]
                            [--select worst|first|last|all] [--list N1,N2,...]
"""
import argparse
import json
import os
import numpy as np
import fitsio
from scipy.stats import norm

HERE = os.path.dirname(os.path.abspath(__file__))
PERFIBER = os.path.join(HERE, '..', 'perfiber')
FLOOR = -6.36


def poibin_lower_tail(p, k):
    """Exact P(S <= k), S = sum of Bernoulli(p_i) (Hong 2013 DFT-CF)."""
    n = len(p)
    if k >= n:
        return 1.0
    w = 2 * np.pi / (n + 1)
    z = np.exp(1j * w * np.arange(n + 1))
    logphi = np.zeros(n + 1, dtype=complex)
    for a in range(0, n, 1000):
        pj = p[a:a + 1000, None]
        logphi += np.log(1 - pj + pj * z[None, :]).sum(axis=0)
    pmf = np.clip(np.real(np.fft.fft(np.exp(logphi))) / (n + 1), 0, None)
    return float(min(1.0, pmf[:k + 1].sum()))


def nsig_group(succ, p):
    n = len(p)
    k = int(succ.sum())
    mu = p.sum()
    var = (p * (1 - p)).sum()
    g = (k - mu) / np.sqrt(var) if var > 0 else 0.0
    if g > -2.5:
        return g
    pl = poibin_lower_tail(p.astype(np.float64), k)
    return max(FLOOR, norm.ppf(pl)) if pl > 0 else FLOOR


def petalnight_table(d):
    key = d['LASTNIGHT'].astype(np.int64) * 10 + d['PETAL']
    o = np.argsort(key, kind='stable')
    key, d = key[o], d[o]
    u, st = np.unique(key, return_index=True)
    en = np.append(st[1:], len(key))
    rows = []
    for kk, a, b in zip(u, st, en):
        s = d['SUCCESS'][a:b].astype(bool)
        p = d['P_MODEL'][a:b].astype(np.float64)
        rows.append((kk // 10, kk % 10, b - a, int((~s).sum()), (1 - p).sum(),
                     len(np.unique(d['TILEID'][a:b])), nsig_group(s, p)))
    t = np.array(rows, dtype=[('NIGHT', 'i8'), ('PETAL', 'i4'), ('N', 'i8'),
                              ('NFAIL', 'i8'), ('EXP_FAIL', 'f8'),
                              ('NTILE', 'i4'), ('NSIG', 'f8')])
    return t


def write_table(t, fn):
    with open(fn, 'w') as f:
        f.write('# NIGHT PETAL N NFAIL EXP_FAIL FAILRATE EXP_RATE NTILE NSIG\n')
        for r in t:
            f.write(f"{r['NIGHT']} {r['PETAL']} {r['N']} {r['NFAIL']} "
                    f"{r['EXP_FAIL']:.2f} {r['NFAIL']/r['N']:.4f} "
                    f"{r['EXP_FAIL']/r['N']:.4f} {r['NTILE']} {r['NSIG']:.2f}\n")


def choose_nights(t, how, n, lst):
    nights = np.unique(t['NIGHT'])
    if lst:
        return np.array(sorted(int(x) for x in lst.split(',')))
    if how == 'all':
        return nights
    if how == 'first':
        return nights[:n]
    if how == 'last':
        return nights[-n:]
    # worst: nights containing the most significant petal-night excesses
    worst = {}
    for r in t:
        worst[r['NIGHT']] = min(worst.get(r['NIGHT'], 0), r['NSIG'])
    return np.array(sorted(sorted(worst, key=worst.get)[:n]))


def fiber_night(d, nights):
    m = np.isin(d['LASTNIGHT'], nights)
    d = d[m]
    key = d['LASTNIGHT'].astype(np.int64) * 10000 + d['FIBER']
    u, inv = np.unique(key, return_inverse=True)
    n = np.bincount(inv)
    nf = np.bincount(inv, weights=~d['SUCCESS'].astype(bool)).astype(int)
    ef = np.bincount(inv, weights=1 - d['P_MODEL'].astype(np.float64))
    return u // 10000, u % 10000, n, nf, ef


def build_html(t, d, nights, fn, title):
    from bokeh.plotting import figure, output_file, save
    from bokeh.models import (ColumnDataSource, LinearColorMapper, ColorBar,
                              HoverTool, TapTool, CustomJS, Select, Button,
                              Div, Range1d)
    from bokeh.layouts import column, row
    from bokeh.palettes import RdBu11, Viridis256
    import desimodel.io

    fp = desimodel.io.load_focalplane()[0]
    fp = fp[(fp['DEVICE_TYPE'] == 'POS') & (fp['FIBER'] >= 0)]
    fx = dict(zip(fp['FIBER'], fp['OFFSET_X']))
    fy = dict(zip(fp['FIBER'], fp['OFFSET_Y']))

    snights = [str(x) for x in nights]
    tt = t[np.isin(t['NIGHT'], nights)]
    rate = tt['NFAIL'] / tt['N']
    nsig_c = np.clip(tt['NSIG'], -6, 6)
    hm = ColumnDataSource(dict(
        night=[str(x) for x in tt['NIGHT']], petal=[str(x) for x in tt['PETAL']],
        N=tt['N'], nfail=tt['NFAIL'], exp=np.round(tt['EXP_FAIL'], 1),
        rate=np.round(rate, 4), exprate=np.round(tt['EXP_FAIL'] / tt['N'], 4),
        ntile=tt['NTILE'], nsig=np.round(tt['NSIG'], 2),
        color_val=nsig_c, nsig_c=nsig_c, rate_c=rate))

    pal_div = list(RdBu11)                 # red = negative NSIG (excess failures)
    cmap = LinearColorMapper(palette=pal_div, low=-6, high=6)
    w = max(500, min(1800, 60 * len(snights) + 150))
    ph = figure(title=f'{title}: NSIG per petal-night (red = more failures than model)',
                x_range=snights, y_range=[str(p) for p in range(10)],
                width=w, height=380, tools='tap,hover,xpan,xwheel_zoom,reset,save',
                toolbar_location='above')
    ph.rect('night', 'petal', 1, 1, source=hm, line_color=None,
            fill_color={'field': 'color_val', 'transform': cmap})
    ph.select_one(HoverTool).tooltips = [
        ('night', '@night'), ('petal', '@petal'), ('N obs', '@N'),
        ('N fail', '@nfail (exp @exp)'), ('fail rate', '@rate (exp @exprate)'),
        ('tiles', '@ntile'), ('NSIG', '@nsig')]
    ph.xaxis.major_label_orientation = 1.0
    ph.yaxis.axis_label = 'petal'
    cb = ColorBar(color_mapper=cmap, title='NSIG')
    ph.add_layout(cb, 'right')

    # per-fibre, per-night data for the selected nights
    fn_n, fn_f, fn_N, fn_nf, fn_ef = fiber_night(d, nights)
    allf = {}
    for s in snights:
        allf[s] = {'x': [], 'y': [], 'fiber': [], 'N': [], 'nfail': [],
                   'exp': [], 'color': [], 'size': []}
    for nn, f, N, nf, ef in zip(fn_n, fn_f, fn_N, fn_nf, fn_ef):
        if f not in fx:
            continue
        a = allf[str(nn)]
        a['x'].append(round(float(fx[f]), 2))
        a['y'].append(round(float(fy[f]), 2))
        a['fiber'].append(int(f))
        a['N'].append(int(N))
        a['nfail'].append(int(nf))
        a['exp'].append(round(float(ef), 3))
        a['color'].append('#d62728' if nf > 0 else '#9e9e9e')
        a['size'].append(4 + 3 * min(nf, 4))
    # petal-label positions and per-night petal stats
    pcx = {p: np.mean(fp['OFFSET_X'][fp['PETAL'] == p]) for p in range(10)}
    pcy = {p: np.mean(fp['OFFSET_Y'][fp['PETAL'] == p]) for p in range(10)}
    plab = {s: {'x': [], 'y': [], 'text': [], 'color': []} for s in snights}
    for r in tt:
        s = str(r['NIGHT'])
        plab[s]['x'].append(float(pcx[r['PETAL']]) * 1.25)
        plab[s]['y'].append(float(pcy[r['PETAL']]) * 1.25)
        plab[s]['text'].append(f"P{r['PETAL']} {r['NFAIL']}/{r['N']}  "
                               f"{r['NSIG']:+.1f}σ")
        plab[s]['color'].append('#b2182b' if r['NSIG'] <= -3 else '#333333')

    s0 = snights[0]
    fsrc = ColumnDataSource(dict(allf[s0]))
    lsrc = ColumnDataSource(dict(plab[s0]))
    bg = ColumnDataSource(dict(x=fp['OFFSET_X'], y=fp['OFFSET_Y']))
    pf = figure(title=f'night {s0}', width=720, height=720,
                x_range=Range1d(-480, 480), y_range=Range1d(-480, 480),
                tools='pan,wheel_zoom,reset,save,hover', match_aspect=True)
    pf.scatter('x', 'y', source=bg, size=2, color='#e8e8e8')
    r_f = pf.scatter('x', 'y', source=fsrc, size='size', color='color', alpha=0.85)
    pf.text('x', 'y', 'text', source=lsrc, text_color='color',
            text_font_size='10pt', text_align='center', text_baseline='middle')
    pf.select_one(HoverTool).renderers = [r_f]
    pf.select_one(HoverTool).tooltips = [('fiber', '@fiber'), ('N obs', '@N'),
                                         ('N fail', '@nfail (exp @exp)')]
    pf.xaxis.axis_label = 'focal-plane x [mm]'
    pf.yaxis.axis_label = 'focal-plane y [mm]'

    sel = Select(title='night', value=s0, options=snights, width=160)
    prev = Button(label='◀ prev', width=80)
    nxt = Button(label='next ▶', width=80)
    mode = Select(title='heatmap colour', value='NSIG',
                  options=['NSIG', 'failure rate'], width=160)
    info = Div(text='', width=500)

    show = CustomJS(args=dict(allf=allf, plab=plab, fsrc=fsrc, lsrc=lsrc,
                              pf=pf, hm=hm, info=info), code="""
        const s = cb_obj.value;
        fsrc.data = allf[s]; lsrc.data = plab[s];
        pf.title.text = 'night ' + s;
        const d = hm.data; let nf = 0, n = 0, e = 0;
        for (let i = 0; i < d.night.length; i++)
            if (d.night[i] == s) { nf += d.nfail[i]; n += d.N[i]; e += d.exp[i]; }
        info.text = `<b>${s}</b>: ${nf} failures / ${n} LRG obs `
                  + `(expected ${e.toFixed(1)}), red dots = fibres with ≥1 failure, `
                  + `size ∝ number of failures`;
    """)
    sel.js_on_change('value', show)
    prev.js_on_click(CustomJS(args=dict(sel=sel, opts=snights), code="""
        const i = opts.indexOf(sel.value); if (i > 0) sel.value = opts[i-1];"""))
    nxt.js_on_click(CustomJS(args=dict(sel=sel, opts=snights), code="""
        const i = opts.indexOf(sel.value);
        if (i < opts.length-1) sel.value = opts[i+1];"""))
    hm.selected.js_on_change('indices', CustomJS(args=dict(hm=hm, sel=sel), code="""
        const i = hm.selected.indices[0]; if (i !== undefined) sel.value = hm.data.night[i];"""))
    mode.js_on_change('value', CustomJS(args=dict(hm=hm, cmap=cmap, ph=ph, cb=cb), code="""
        const d = hm.data;
        if (cb_obj.value == 'NSIG') {
            d.color_val = d.nsig_c.slice(); cmap.low = -6; cmap.high = 6;
            cmap.palette = %s; cb.title = 'NSIG';
            ph.title.text = ph.title.text.replace(/:.*/, ': NSIG per petal-night (red = more failures than model)');
        } else {
            d.color_val = d.rate_c.slice(); cmap.low = 0; cmap.high = 0.1;
            cmap.palette = %s; cb.title = 'failure rate';
            ph.title.text = ph.title.text.replace(/:.*/, ': failure rate per petal-night');
        }
        hm.change.emit();
    """ % (json.dumps(pal_div), json.dumps(list(Viridis256)))))

    output_file(fn, title=title)
    save(column(row(mode, sel, prev, nxt, info), ph, pf))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--tracer', default='LRG')
    ap.add_argument('--lrgveto', action='store_true')
    ap.add_argument('--nights', type=int, default=10)
    ap.add_argument('--select', default='worst',
                    choices=['worst', 'first', 'last', 'all'])
    ap.add_argument('--list', default='')
    a = ap.parse_args()
    tag = '_lrgveto' if a.lrgveto else ''
    stem = f'{a.tracer}{tag}'
    d = fitsio.read(os.path.join(PERFIBER, f'obs_{stem}.fits'),
                    columns=['TILEID', 'LASTNIGHT', 'PETAL', 'FIBER',
                             'SUCCESS', 'P_MODEL'])
    print(f'{len(d)} obs, {len(np.unique(d["LASTNIGHT"]))} nights', flush=True)
    tfn = os.path.join(HERE, f'petalnight_{stem}.txt')
    t = petalnight_table(d)
    write_table(t, tfn)
    print(f'wrote {tfn}: {len(t)} petal-nights, '
          f'{(t["NSIG"] <= -4).sum()} with NSIG <= -4', flush=True)
    nights = choose_nights(t, a.select, a.nights, a.list)
    selname = 'list' if a.list else (a.select if a.select == 'all'
                                     else f'{a.select}{a.nights}')
    hfn = os.path.join(HERE, f'petalnight_{stem}_{selname}.html')
    build_html(t, d, nights, hfn, f'{a.tracer}{" (LRG veto)" if a.lrgveto else ""}')
    print(f'wrote {hfn} ({len(nights)} nights: {list(nights)})', flush=True)


if __name__ == '__main__':
    main()
