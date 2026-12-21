#!/usr/bin/env python
"""PDF of the Krolewski per-fibre table: flagged fibres first (sorted by
Nsigma), then the full table (sorted by fibre), 3 blocks per page.
Usage: python make_krolewski_pdf.py [LRG_lrgveto]   (needs module load texlive)"""
import os, subprocess, sys
import numpy as np

stem = sys.argv[1] if len(sys.argv) > 1 else 'LRG_lrgveto'
k = np.loadtxt(f'krolewski_{stem}.txt')
fl = np.genfromtxt(f'flagged_{stem}.txt', comments='#')
fl = fl[np.argsort(fl[:, 5])]
nflag = len(fl)

L = [r'\documentclass[10pt]{article}',
     r'\usepackage[margin=1.6cm]{geometry}\usepackage{longtable,booktabs}',
     r'\begin{document}',
     rf'\section*{{Krolewski per-fibre test: {stem.replace("_", r"\_")}}}',
     r'LRG observations after \texttt{cut\_specdat(fibstatusbits=[13,14])} and the '
     r'LRG imaging veto (\texttt{lrg\_mask == 0}); success = LSS LRG good-z; model = '
     r'success vs TSNR2 (100 quantile bins, refitted after the veto). '
     r'Nsigma = norm.ppf of the exact Poisson-binomial lower tail '
     r'$P(S\le k)$ (floor $-6.36$); flagged = Nsigma $\le -4$ and $N\ge10$. '
     rf'{len(k)} fibres with observations, {nflag} flagged.',
     rf'\subsection*{{Flagged fibres ({nflag}), sorted by Nsigma}}',
     r'\begin{longtable}{rrrrrrc}\toprule',
     r'FIBER & PETAL & N\_OBS & raw success & model success & Nsigma & in bad list\\\midrule\endhead']
for r in fl:
    L.append(f'{int(r[0])} & {int(r[1])} & {int(r[2])} & {r[3]:.4f} & {r[4]:.4f} & '
             f'{r[5]:.2f} & {"yes" if r[7] else "\\textbf{no}"}\\\\')
L += [r'\bottomrule\end{longtable}', r'\newpage',
      r'\subsection*{Full table (all fibres with observations), sorted by fibre}',
      r'{\footnotesize']
hdr = r'FIBER & raw & model & Nsig'
per, blk = 62, 3
fset = set(fl[:, 0].astype(int))
for a in range(0, len(k), per * blk):
    L.append(r'\noindent')
    for b in range(blk):
        rows = k[a + b * per: a + (b + 1) * per]
        if not len(rows):
            break
        L.append(r'\begin{tabular}[t]{rrrr}\toprule ' + hdr + r'\\\midrule')
        for r in rows:
            f = int(r[0])
            s = f'{f} & {r[1]:.4f} & {r[2]:.4f} & {r[3]:.2f}'
            L.append((r'\textbf{' + s.replace(' & ', r'} & \textbf{') + '}' if f in fset else s) + r'\\')
        L.append(r'\bottomrule\end{tabular}\hfill')
    L.append(r'\newpage')
L += ['}', r'Bold = flagged fibre.', r'\end{document}']
tex = f'krolewski_{stem}.tex'
import re
L = [re.sub(r'(?<=[ {])-(?=\d)', '$-$', x) for x in L]
open(tex, 'w').write('\n'.join(L))
for _ in range(2):
    subprocess.run(['pdflatex', '-interaction=nonstopmode', tex],
                   stdout=subprocess.DEVNULL, check=True)
for ext in ('aux', 'log'):
    os.remove(f'krolewski_{stem}.{ext}')
print('wrote', f'krolewski_{stem}.pdf')
