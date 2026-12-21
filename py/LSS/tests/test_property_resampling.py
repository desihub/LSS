import sys
import types
import unittest
from unittest.mock import patch
from pathlib import Path
import runpy
import tempfile

import fitsio
import healpy as hp
import numpy as np
from astropy.table import Table

from LSS.main import cattools
from LSS.property_splits import photometric_regions


class RegionalResamplingTest(unittest.TestCase):
    def test_three_region_sampling_and_normalization(self):
        ras = np.array([0., 120., 240.])
        pix = hp.ang2pix(256, np.full(3, np.pi / 2), np.radians(ras), nest=True)
        des = np.zeros(hp.nside2npix(256), dtype=bool)
        des[pix[[0, 2]]] = True  # Include a northern pixel in the DES mask.
        footprint = types.SimpleNamespace(
            DR9Footprint=lambda *args, **kwargs: types.SimpleNamespace(
                get_imaging_surveys=lambda: (None, None, des)))
        regressis = types.ModuleType('regressis')
        regressis.footprint = footprint

        data = Table({
            'RA': ras, 'DEC': np.zeros(3), 'Z': [.3, .6, .9],
            'WEIGHT': [1., 2., 4.], 'TARGETID': [1, 2, 3],
            'NTILE': [1, 1, 1], 'FRAC_TLOBS_TILES': [1., 1., 1.],
            'PHOTSYS': ['N', 'S', 'S'],
        })
        n = np.array([6, 12, 18])
        rand = Table({
            'RA': np.repeat(ras, n), 'DEC': np.zeros(n.sum()),
            'TARGETID': np.arange(n.sum()), 'TILEID': np.ones(n.sum(), dtype=int),
            'NTILE': np.ones(n.sum(), dtype=int),
            'PHOTSYS': np.repeat(['N', 'S', 'S'], n),
            'FRAC_TLOBS_TILES': np.full(n.sum(), .5),
        })
        with patch.dict(sys.modules, {'regressis': regressis}), \
             patch('LSS.common_tools.write_LSS_scratchcp') as write:
            np.testing.assert_array_equal(photometric_regions(data.as_array()), [0, 1, 2])
            for tracer, force in [('BGS_BRIGHT', True), ('QSO', False)]:
                cattools.mkclusran(rand.copy(), '', 0, rcols=['Z', 'WEIGHT'],
                                   des_resamp=force, tp=tracer,
                                   clus_arrays=[data.as_array()])
                output = write.call_args.args[0]
                for i, ra in enumerate(ras):
                    region = output[output['RA'] == ra]
                    np.testing.assert_array_equal(region['Z'], data['Z'][i])
                    self.assertAlmostEqual(np.sum(region['WEIGHT']) / data['WEIGHT'][i], 3.)
            with self.assertRaisesRegex(ValueError, 'cannot resample DES'):
                cattools.mkclusran(rand.copy(), '', 0, rcols=['Z', 'WEIGHT'],
                                   des_resamp=True, tp='BGS_BRIGHT',
                                   clus_arrays=[data[:2].as_array()])
            cattools.mkclusran(rand[rand['RA'] != 240].copy(), '', 0,
                               rcols=['Z', 'WEIGHT'], des_resamp=True,
                               tp='BGS_BRIGHT', clus_arrays=[data[:2].as_array()])
            output = write.call_args.args[0]
            for i, ra in enumerate(ras[:2]):
                region = output[output['RA'] == ra]
                self.assertAlmostEqual(np.sum(region['WEIGHT']) / data['WEIGHT'][i], 3.)

    def test_subsampling_script_writes_complementary_full_catalogs(self):
        ras = np.repeat([0., 120., 240.], 2)
        des = np.zeros(hp.nside2npix(256), dtype=bool)
        des[hp.ang2pix(256, np.pi / 2, np.radians(240), nest=True)] = True
        regressis = types.ModuleType('regressis')
        regressis.footprint = types.SimpleNamespace(
            DR9Footprint=lambda *args, **kwargs: types.SimpleNamespace(
                get_imaging_surveys=lambda: (None, None, des)))
        full = Table({
            'TARGETID': np.arange(6), 'RA': ras, 'DEC': np.zeros(6),
            'PHOTSYS': ['N', 'N', 'S', 'S', 'S', 'S'],
            'Z_not4clus': np.full(6, .3), 'FLUX_R': [1., 2., 10., 20., 100., 200.],
            'FLUX_G': np.ones(6), 'MW_TRANSMISSION_R': np.ones(6),
            'MW_TRANSMISSION_G': np.ones(6),
        })
        parent = Table({'TARGETID': np.arange(6), 'Z': np.full(6, .3),
                        'WEIGHT': np.ones(6)})
        script = Path(__file__).resolve().parents[3] / 'scripts/mkCat_subsamp.py'
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            indir = root / 'DA2/LSS/loa-v1/LSScats/v2'
            (indir / 'nonKP').mkdir(parents=True)
            fitsio.write(indir / 'BGS_BRIGHT_full_HPmapcut.dat.fits', full.as_array())
            for name, rows in [('NGC', slice(0, 3)), ('SGC', slice(3, 6))]:
                fitsio.write(indir / f'nonKP/BGS_BRIGHT_{name}_clustering.dat.fits',
                             parent[rows].as_array())

            def write(data, filename, **kwargs):
                fitsio.write(filename, np.asarray(data), clobber=True)

            params = types.SimpleNamespace(dchi2=40, zmin=.002, zmax=.6)
            with patch.dict(sys.modules, {'regressis': regressis}), \
                 patch.dict('os.environ', {'SCRATCH': tmp}), \
                 patch('LSS.globals.main', return_value=params), \
                 patch('LSS.common_tools.write_LSS_scratchcp', side_effect=write):
                for half, expected in [('lo', [0, 2, 4]), ('hi', [1, 3, 5])]:
                    cut = f'prop-color-{half}-p50-dz0.1'
                    argv = [str(script), '--input_tracer', 'BGS_BRIGHT', '--basedir', tmp,
                            '--outdir', tmp, '--mkfulldat', 'y', '--ccut', cut]
                    with patch.object(sys, 'argv', argv):
                        runpy.run_path(str(script), run_name='__main__')
                    result = fitsio.read(root / f'BGS_BRIGHT{cut}_full_HPmapcut.dat.fits')
                    np.testing.assert_array_equal(result['TARGETID'], expected)


if __name__ == '__main__':
    unittest.main()
