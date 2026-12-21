import unittest
from unittest.mock import patch

import numpy as np

from LSS import common_tools


def catalog(targetids):
    return np.array([(targetid,) for targetid in targetids],
                    dtype=[('TARGETID', 'i8')])


def masks(rows):
    return np.array(rows, dtype=[('TARGETID', 'i8'), ('lrg_mask', 'i2')])


class TestAddVetoCol(unittest.TestCase):
    def test_matches_repeated_targets_in_input_order(self):
        data = catalog([3, 1, 3, 2])
        mask = masks([(2, 20), (3, 30), (1, 10)])
        with patch.object(common_tools.fitsio, 'read', return_value=mask):
            result = common_tools.add_veto_col(data, 'LRG')
        np.testing.assert_array_equal(result['TARGETID'], [3, 1, 3, 2])
        np.testing.assert_array_equal(result['lrg_mask'], [30, 10, 30, 20])
        self.assertNotIn('lrg_mask', data.dtype.names)

    def test_missing_target_raises_without_writing(self):
        data = catalog([1, 4, 4])
        mask = masks([(1, 10), (2, 20)])
        with patch.object(common_tools.fitsio, 'read', side_effect=[data, mask]), \
                patch.object(common_tools, 'write_LSS_scratchcp') as write:
            with self.assertRaisesRegex(ValueError, '2 input rows.*4'):
                common_tools.add_veto_col('input.fits', 'LRG')
        write.assert_not_called()

    def test_empty_mask_raises_for_nonempty_input(self):
        with patch.object(common_tools.fitsio, 'read', return_value=masks([])):
            with self.assertRaisesRegex(ValueError, '1 input rows.*7'):
                common_tools.add_veto_col(catalog([7]), 'LRG')

    def test_empty_input_succeeds(self):
        with patch.object(common_tools.fitsio, 'read', return_value=masks([])):
            result = common_tools.add_veto_col(catalog([]), 'LRG')
        self.assertEqual(len(result), 0)
        self.assertIn('lrg_mask', result.colnames)

    def test_dr11_can_supply_missing_target(self):
        with patch.object(common_tools.fitsio, 'read',
                          side_effect=[masks([(1, 10)]), masks([(2, 20)])]):
            result = common_tools.add_veto_col(catalog([2, 1]), 'LRG', dr11=True)
        np.testing.assert_array_equal(result['lrg_mask'], [20, 10])


if __name__ == '__main__':
    unittest.main()
