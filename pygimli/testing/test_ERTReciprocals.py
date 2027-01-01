# -*- coding: utf-8 -*-
"""Tests for the processing of normal-reciprocal ERT data."""
import unittest

import numpy as np

import pygimli as pg
from pygimli.physics import ert


class TestERTReciprocals(unittest.TestCase):

    def _createData(self, sign):
        """Normal and reciprocal dipole-dipole data with given signs."""
        rng = np.random.default_rng(0)
        data = ert.createData(elecs=21, schemeName='dd')
        n = data.size()
        abmn = np.array([data[tok] for tok in 'abmn'], dtype=int)
        k = sign * np.abs(np.array(ert.createGeometricFactors(data)))
        r = 100 / k
        dr = rng.standard_normal(n) * (0.02 * np.abs(r) + 2e-4)
        for i, (a, b, m, n_) in enumerate(abmn.T):
            data.createFourPointData(n + i, int(m), int(n_), int(a), int(b))
        # the same noise for all signs
        data['r'] = np.r_[r, r + sign * dr]
        data['k'] = np.r_[k, k]
        data['valid'] = 1
        return data

    def test_negativeResistances(self):
        """Errors must not depend on the sign, which must be kept."""
        n = ert.createData(elecs=21, schemeName='dd').size()
        pos = np.ones(n)
        mixed = np.where(np.arange(n) % 2, 1, -1)

        for rel in [True, False]:
            ref, neg, mix = [
                ert.reciprocalProcessing(self._createData(sign), rel=rel,
                                         maxrec=10, maxerr=10)
                for sign in [pos, -pos, mixed]]

            np.testing.assert_allclose(neg['err'], ref['err'])
            np.testing.assert_allclose(neg['r'], -np.array(ref['r']))
            np.testing.assert_allclose(np.abs(mix['r']), ref['r'])
            # apparent resistivity r*k must stay positive
            self.assertGreater(min(mix['r'] * mix['k']), 0)
            self.assertGreater(min(mix['err']), 0)

    def test_errorIsRelative(self):
        """The estimated error is relative for both kinds of error models."""
        n = ert.createData(elecs=21, schemeName='dd').size()
        for sign in [np.ones(n), -np.ones(n)]:
            data = self._createData(sign)
            for rel in [True, False]:
                out = ert.reciprocalProcessing(data, rel=rel,
                                               maxrec=10, maxerr=10)
                true = 0.02 + 2e-4 / np.abs(out['r'])
                ratio = np.array(out['err']) / true
                self.assertGreater(min(ratio), 0.5)
                self.assertLess(max(ratio), 2)

    def test_oppositeSigns(self):
        """Pairs of opposite sign have a reciprocity above 2: remove them."""
        n = ert.createData(elecs=21, schemeName='dd').size()
        data = self._createData(np.ones(n))
        first = [int(data[tok][0]) for tok in 'abmn']

        def _quadrupoles():
            out = ert.reciprocalProcessing(data, maxrec=1.9, maxerr=10)
            return np.array([out[tok] for tok in 'abmn'], dtype=int).T.tolist()

        self.assertIn(first, _quadrupoles())
        data['r'][n] *= -1  # the reciprocal of the first reading
        self.assertNotIn(first, _quadrupoles())


if __name__ == '__main__':
    unittest.main()
