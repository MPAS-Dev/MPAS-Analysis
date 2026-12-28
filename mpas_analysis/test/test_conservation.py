# This software is open source software available under the BSD-3 license.
#
# Copyright (c) 2022 Triad National Security, LLC. All rights reserved.
# Copyright (c) 2022 Lawrence Livermore National Security, LLC. All rights
# reserved.
# Copyright (c) 2022 UT-Battelle, LLC. All rights reserved.
#
# Additional copyright and license information can be found in the LICENSE file
# distributed with this code, or at
# https://raw.githubusercontent.com/MPAS-Dev/MPAS-Analysis/main/LICENSE
"""
Unit tests for the ocean conservation task
"""

import numpy as np
import pytest
import xarray as xr

from mpas_analysis.ocean.conservation import _get_seconds_between_records


@pytest.mark.parametrize(
    'days, expected_days',
    [([1., 2., 3.], [1., 1., 1.]),
     ([31., 59., 90.], [28., 28., 31.]),
     ([1., 2., 4.], [1., 1., 2.])])
def test_seconds_between_records(days, expected_days):
    ds = xr.Dataset(coords={'Time': ('Time', days)})
    dt = _get_seconds_between_records(ds)
    assert dt.dims == ('Time',)
    np.testing.assert_allclose(dt.values, 86400. * np.array(expected_days))


def test_seconds_between_records_needs_two():
    ds = xr.Dataset(coords={'Time': ('Time', [1.])})
    with pytest.raises(ValueError, match='At least 2 records'):
        _get_seconds_between_records(ds)
