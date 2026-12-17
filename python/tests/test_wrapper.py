import datetime

import pytest

import tsyganenkomodels as tm


def test_basic_eval():
    ps = tm.dipole_tilt(datetime.datetime(2001, 1, 1, 2, 3, 4))
    model = tm.T96(pdyn=2.0, dst=-87.0, byimf=2.0, bzimf=-5.0)
    b = model([-5.1, 0.3, 2.8], ps)
    assert (b.x, b.y, b.z) == pytest.approx((61.1783, -1.4612, -40.4497), abs=0.01)
