# This file is part of meas_astrom.
#
# Developed for the LSST Data Management System.
# This product includes software developed by the LSST Project
# (https://www.lsst.org).
# See the COPYRIGHT file at the top-level directory of this distribution
# for details of code ownership.
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.


import unittest

import astropy.table
import numpy as np

import lsst.utils.tests

from lsst.meas.astrom import MatcherProbabilistic, MatchProbabilisticConfig


class MatchProbabilisticConfigTestCase(lsst.utils.tests.TestCase):
    """MatchProbabilisticConfig test case."""
    def setUp(self):
        kwargs = dict(
            columns_ref_meas=["x", "y"],
            columns_target_meas=["x", "y"],
            columns_target_err=["xErr", "yErr"],
            column_ref_order="x",
        )
        self.config_good = MatchProbabilisticConfig(**kwargs)
        configs_bad = {}
        kwargs["columns_target_meas"] = ["x"]
        configs_bad["too_few_target_meas"] = MatchProbabilisticConfig(**kwargs)
        kwargs["columns_target_meas"] = ["x", "y", "z"]
        configs_bad["too_many_target_meas"] = MatchProbabilisticConfig(**kwargs)
        kwargs["columns_target_meas"] = ["x", "y"]
        kwargs["columns_target_err"] = ["xErr"]
        configs_bad["too_few_target_err"] = MatchProbabilisticConfig(**kwargs)
        kwargs["columns_target_err"] = ["xErr", "yErr", "zErr"]
        configs_bad["too_many_target_err"] = MatchProbabilisticConfig(**kwargs)
        self.configs_bad = configs_bad

    def tearDown(self):
        del self.config_good
        del self.configs_bad

    def test_MatchProbabilisticConfig(self):
        for name, config in self.configs_bad.items():
            with self.assertRaises(ValueError, msg=f"expected {name} failure"):
                config.validate()
        self.config_good.validate()


class MatcherProbabilisticTestCase(lsst.utils.tests.TestCase):
    """MatcherProbabilistic test case."""
    error = 0.02/3600

    def match(self, ref, target, **kwargs):
        """Match catalogs with coordinates in degrees, given as dictionaries.

        The errors of the coordinates are ``self.error``, on the sky.
        """
        target["ra_err"] = target["dec_err"] = np.full(len(target["ra"]), self.error)
        columns = [name for name in ref if f"{name}_err" in target]
        config = MatchProbabilisticConfig(
            column_ref_order="order",
            columns_ref_meas=columns,
            columns_target_meas=columns,
            columns_target_err=[f"{name}_err" for name in columns],
            **kwargs
        )
        config.coord_format.column_target_coord1 = "ra"
        config.coord_format.column_target_coord2 = "dec"
        ref["order"] = np.arange(len(ref["ra"]))
        result, _, exceptions = MatcherProbabilistic(config).match(
            astropy.table.Table(ref), astropy.table.Table(target)
        )
        self.assertEqual(exceptions, {})
        return result

    def test_longitude_error(self):
        """Test that chi^2 uses the distance on the sky at any declination."""
        dec = np.array([0.0, -30.0, 60.0, -80.0])
        ra = np.full(len(dec), 30.0)
        offset = 3*self.error/np.cos(np.radians(dec))
        # One candidate each, and a second one that is farther away.
        result = self.match({"ra": ra, "dec": dec}, {"ra": ra + offset, "dec": dec})
        self.assertFloatsAlmostEqual(np.array(result["match_chi2"]), 9.0, rtol=1e-6)
        result = self.match(
            {"ra": ra, "dec": dec},
            {"ra": np.concatenate([ra + offset, ra]), "dec": np.concatenate([dec, dec + 4*self.error])},
        )
        self.assertFloatsEqual(np.array(result["match_row"]), np.arange(len(dec)))
        self.assertFloatsAlmostEqual(np.array(result["match_chi2"]), 9.0, rtol=1e-6)

    def test_longitude_wrap(self):
        """Test matches across zero right ascension."""
        result = self.match(
            {"ra": np.array([0.5*self.error]), "dec": np.array([0.0])},
            {"ra": np.array([360 - 0.5*self.error, 20.5*self.error]), "dec": np.zeros(2)},
        )
        self.assertEqual(result["match_row"][0], 0)
        self.assertFloatsAlmostEqual(result["match_chi2"][0], 1.0, rtol=1e-6)

    def test_finite_min(self):
        """Test that a candidate with too few finite measurements is not
        preferred to a valid one.
        """
        result = self.match(
            {"ra": np.array([30.0]), "dec": np.array([0.0]), "flux": np.array([100.0])},
            {
                "ra": np.array([30.0, 30.0]),
                "dec": np.array([self.error, 0.0]),
                "flux": np.array([101.0, np.nan]),
                "flux_err": np.array([1.0, 1.0]),
            },
            match_n_finite_min=3,
        )
        self.assertEqual(result["match_row"][0], 0)
        self.assertEqual(result["match_n_chi2_finite"][0], 3)
        self.assertFloatsAlmostEqual(result["match_chi2"][0], 2.0, rtol=1e-6)


class MemoryTester(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
