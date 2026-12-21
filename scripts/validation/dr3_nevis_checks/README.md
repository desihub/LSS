# DR3 nevis-v2 redshift / bad-fibre checks

Scripts for the DA3 **nevis-v2** catalogue tests. They work directly from the
redshift catalogues `DA3/LSS/nevis-v2/datcomb_{dark,dark1b,bright}_spec_zdone.fits`
with `LSS.common_tools.cut_specdat(dz, fibstatusbits=[13,14])` and no masks.
LSScats `full_noveto` is not used: it keeps one row per target and prefers an
unobserved reachable target over an observation on a bad fibre, which hides bad
fibres that are already in the mask.

**Outputs** (plots, tables, results README/PDF):
`/global/cfs/cdirs/desi/survey/catalogs/DA3/LSS/nevis-v2/redshift_assessment_plots/`
(https://data.desi.lbl.gov/desi/survey/catalogs/DA3/LSS/nevis-v2/redshift_assessment_plots/)

The mask file being evaluated is
`DA3/LSS/nevis-v2test/unique_badfibers_time-dependent.txt`.

## Environment

```
source /global/cfs/cdirs/desi/software/desi_environment.sh main
```
Scripts import `LSS` from this repository (`../../../../py` relative to each
script); set `LSS_PY=/path/to/LSS/py` to use another checkout.
`perfiber.py --lrgveto` needs the left-join `add_veto_col` in
`py/LSS/common_tools.py`, which raises an error if any input TARGETID is missing
from the mask file. Large per-observation checkpoints go to
`$NEVIS_CHECKS_SCRATCH` (default `$PSCRATCH/dr3-nevis-checks/perfiber`) and are
symlinked next to the script. Run on an interactive node for the datcomb reads
(`perfiber/run_perfiber_interactive.sh`), or with the `.sbatch` files.

## Scripts (run order)

| Folder | Script | What it does |
|---|---|---|
| `stats/` | `nevis_stats.py`, `make_stats_pdf.py` | Test 1: basic catalogue stats per program (rows, cuts, nights, success rates). |
| `goodspec/` | `goodspec_false.py` | Test 1b: rows with `GOOD_SPEC = False`, split by cause, and whether `cut_specdat` removes them. |
| `goodz/` | `goodz_summary.py [--zmin Z]`, `check_goodz.py` | Test 2: data-team `GOOD_Z_*` flags vs the LSS success definitions. |
| `perfiber/` | `perfiber.py TRACER [--lrgveto] [--resume]` | Test 3: per-fibre Krolewski test, exact Poisson-binomial tail vs a TSNR2 success model. Flag NSIG <= -4, N >= 10. Writes `obs_*.fits` (input for everything below), `perfiber_*.txt`, `flagged_*.txt`, `krolewski_*.txt`. |
| `perfiber/` | `make_krolewski_pdf.py [LRG_lrgveto]` | Krolewski table as a PDF (flagged fibres, then all fibres). Needs `module load texlive`. |
| `time/` | `plot_fiber_time.py FIBER... [--lrgveto] [--flagged LRG]` | Per-fibre failure rate vs time for LRG/ELG/QSO/BGS, with CCD swaps and mask-file windows. |
| `time/` | `plot_petal_mosaic.py --petal N \| --all [--lrgveto]` | Same for all 500 fibres of a petal. |
| `petalnight/` | `petalnight.py [--lrgveto]` | Per-petal-per-night NSIG table and an interactive Bokeh viewer. |
| `petalnight/` | `petalnight_grid.py [--lrgveto] [--minfail N] [--other-nsig X]` | One full-focal-plane panel per night, 10 per row, all nights in one PDF. Red = failures on flagged fibres; blue = other fibre-nights with per-night NSIG <= X. |
| `petalnight/` | `focalplane_failrate.py [--lrgveto]` | Single focal plane, fibres coloured by survey-wide failure rate. |

## Statistics

- Model: success rate vs `TSNR2_<tracer>` in 100 quantile bins, linearly
  interpolated; refitted after the LRG veto.
- Per fibre (or per fibre-night): the number of successes S is a sum of
  Bernoulli(p_i). P(S <= observed) is computed exactly from the DFT of the
  characteristic function (Hong 2013), replacing Krolewski's 3M-draw Monte
  Carlo. NSIG = norm.ppf(P), the same definition as Krolewski's `n_sig_sim`.
  Floor -6.36 (P = 1e-10).
