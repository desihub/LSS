import unittest

import numpy as np

from LSS.property_splits import parse_cut, property_values, select_property


class PropertySplitsTest(unittest.TestCase):
    def setUp(self):
        self.data = np.zeros(13, dtype=[
            ('TARGETID', 'i8'), ('Z_not4clus', 'f8'),
            ('FLUX_R', 'f8'), ('FLUX_G', 'f8'),
            ('MW_TRANSMISSION_R', 'f8'), ('MW_TRANSMISSION_G', 'f8'),
        ])
        self.data['TARGETID'] = np.arange(13)
        self.data['Z_not4clus'] = [
            .05, .05, .05, .05, .05, .05, .15, .15, .15, .15, .05, .05, .25
        ]
        self.data['FLUX_R'] = [1, 2, 3, 10, 20, 30, 2, 4, 6, 8, 2, 4, 99]
        self.data['FLUX_G'] = 1
        self.data['MW_TRANSMISSION_R'] = 1
        self.data['MW_TRANSMISSION_G'] = 1
        self.regions = np.array([0, 0, 0, 1, 1, 1, 0, 0, 2, 2, 0, 2, 0])
        self.parent = np.zeros(10, dtype=[('TARGETID', 'i8'), ('Z', 'f8'), ('WEIGHT', 'f8')])
        self.parent['TARGETID'] = np.arange(10)
        self.parent['Z'] = self.data['Z_not4clus'][:10]
        self.parent['WEIGHT'] = [4, 1, 1, 1, 1, 4, 1, 1, 1, 1]

    def select(self, half, percentile=50):
        return select_property(self.data, self.parent, 'BGS_BRIGHT',
                               f'prop-color-{half}-p{percentile}-dz0.1',
                               self.regions, 0, .2)

    def test_weighted_percentile_per_region_and_redshift(self):
        high, low = self.select('hi'), self.select('lo')
        # The heavy first object in N and heavy last object in SnotDES
        # shift their weighted medians in opposite directions.
        np.testing.assert_array_equal(np.flatnonzero(high[:10]), [0, 1, 2, 5, 7, 9])
        np.testing.assert_array_equal(np.flatnonzero(low[:10]), [3, 4, 6, 8])
        self.assertTrue(high[10])  # full-only object uses its cell's threshold
        self.assertFalse(high[11] or low[11])  # no parent in this region/z cell
        self.assertFalse(high[12] or low[12])  # outside tracer redshift range
        np.testing.assert_array_equal(high[:10] ^ low[:10], True)

    def test_percentile_and_slice_edge(self):
        np.testing.assert_array_equal(np.flatnonzero(self.select('lo', 75)[:3]), [0])
        self.data['Z_not4clus'][6] = .1
        self.parent['Z'][6] = .1
        self.assertTrue(self.select('lo')[6])
        self.parent['Z'][6] -= 2e-9
        with self.assertRaisesRegex(ValueError, 'different split bins'):
            self.select('lo')

    def test_percentile_range(self):
        selected = select_property(
            self.data, self.parent, 'BGS_BRIGHT',
            'prop-color-p25to75-dz0.1', self.regions, 0, .2)
        np.testing.assert_array_equal(
            np.flatnonzero(selected[:10]), [0, 4, 6, 8])
        self.assertTrue(selected[10])
        self.assertFalse(selected[11])
        self.assertFalse(selected[12])
        self.assertEqual(parse_cut('prop-color-range-p25to75-dz0.1'),
                         ('color', 'range', 25.0, 75.0, 0.1))

    def test_ties_and_parent_redshift_mismatch(self):
        self.data['FLUX_R'][1] = self.data['FLUX_R'][0]
        self.parent['WEIGHT'][:3] = 1
        high, low = self.select('hi'), self.select('lo')
        self.assertFalse(high[0])
        self.assertTrue(high[1])
        self.assertTrue(low[0])
        self.assertFalse(low[1])
        self.data['Z_not4clus'][0] = 999999
        with self.assertRaisesRegex(ValueError, 'redshifts do not match'):
            self.select('hi')

    def test_property_definitions_and_invalid_flux(self):
        self.data['MW_TRANSMISSION_R'][0] = .5
        self.data['FLUX_G'][1] = 0
        color, valid = property_values(self.data, 'BGS_BRIGHT', 'color')
        self.assertEqual(color[0], 2)
        self.assertFalse(valid[1])
        luminosity, valid = property_values(self.data, 'BGS_BRIGHT', 'lum')
        self.assertAlmostEqual(luminosity[0], 2.5 * np.log10(2) - 22.5)
        self.assertTrue(valid[0])

    def test_invalid_cut_and_catalogs_raise(self):
        for cut in ['prop-color-hi-p0-dz0.1', 'prop-color-hi-p50-dz0',
                    'prop-color-hi-p100-dz0.1', 'prop-color-high-p50-dz0.1',
                    'prop-color-p75to25-dz0.1', 'prop-color-p25to101-dz0.1']:
            with self.subTest(cut=cut), self.assertRaises(ValueError):
                parse_cut(cut)
        self.parent['TARGETID'][0] = 999
        with self.assertRaisesRegex(ValueError, 'missing'):
            self.select('hi')
        self.parent['TARGETID'][0] = 0
        self.parent['WEIGHT'][0] = 0
        with self.assertRaisesRegex(ValueError, 'weights'):
            self.select('hi')


if __name__ == '__main__':
    unittest.main()
