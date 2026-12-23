# SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from steamdrop import Surface, Tube, balance, film_on_tube, fluid, rose_steam_correlation

WATER = fluid("Water", 40.0)
TUBE = Tube()


def film(tube, steam=40.0):
    return balance(tube, steam, lambda d: film_on_tube(WATER, tube.outer, d))


def test_water_side_is_close_to_dittus_and_boelter():
    # water at 25 degC from the steam tables: 997 kg/m3, 0.890 mPa s, 0.607 W/m/K, Pr 6.13
    re = 997 * 2 * TUBE.inner / 0.890e-3
    assert re == pytest.approx(53_800, rel=0.01)
    assert TUBE.water_side() == pytest.approx(0.023 * re**0.8 * 6.13**0.4 * 0.607 / TUBE.inner, rel=0.2)


def test_a_fixed_coefficient_has_a_closed_form():
    for h in (10, 1e4, 1e7):
        b = balance(TUBE, 40, lambda d, h=h: h * d)
        assert b.overall == pytest.approx(1 / (1 / h + TUBE.resistance()), rel=1e-9)
        assert b.flux == pytest.approx(h * b.subcooling, rel=1e-6)


def test_film_balance_closes_and_scales_as_nusselt():
    b = film(TUBE)
    assert b.flux == pytest.approx(film_on_tube(WATER, TUBE.outer, b.subcooling), rel=1e-6)
    assert b.flux * TUBE.resistance() + b.subcooling == pytest.approx(15, rel=1e-9)
    assert film_on_tube(WATER, 0.02, 16) / film_on_tube(WATER, 0.02, 1) == pytest.approx(8)
    # a tube loses to a vertical plate of its own diameter by 0.729 / 0.943
    plate = replace(Surface(fluid=WATER), subcooling=5.0).film_flux(TUBE.outer)
    assert film_on_tube(WATER, TUBE.outer, 5.0) / plate == pytest.approx(0.729 / 0.943, rel=0.01)


def test_the_published_gains():
    base, limit = film(TUBE), 1 / TUBE.resistance()
    assert limit / base.overall - 1 == pytest.approx(0.53, abs=0.006)
    assert base.overall * TUBE.resistance() == pytest.approx(0.65, abs=0.006)
    good = balance(TUBE, 40, lambda d: rose_steam_correlation(40, d))
    assert base.overall < good.overall < limit
    assert good.overall / base.overall - 1 == pytest.approx(0.44, abs=0.006)
    dirty = replace(TUBE, fouling=1e-4)
    assert 1 / dirty.resistance() / film(dirty).overall - 1 == pytest.approx(0.29, abs=0.006)
    d = np.load(Path(__file__).parent.parent / "docs/condenser_tube.npz")
    for _, h, _, gain in d["simulated"]:
        assert balance(TUBE, 40, lambda x, h=h: h * x).overall / base.overall - 1 == pytest.approx(gain, abs=1e-6)


def test_bad_tubes_are_refused():
    with pytest.raises(ValueError, match="colder"):
        balance(TUBE, 20, lambda d: d)
    with pytest.raises(ValueError, match="turbulent"):
        replace(TUBE, speed=0.05).resistance()
