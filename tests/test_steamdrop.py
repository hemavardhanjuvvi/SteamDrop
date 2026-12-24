# SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
import math

import numpy as np
import pytest

from steamdrop import Surface, Wall, fluid, rose_steam_correlation, size_distribution

STEAM = Surface(sites=2.5e8)


def test_fluid_properties_are_steam_at_100c():
    f = fluid("Water", 100)
    assert f.latent_heat == pytest.approx(2.257e6, rel=0.01)
    assert f.liquid_density == pytest.approx(958, rel=0.01)
    assert f.surface_tension == pytest.approx(0.0589, rel=0.02)
    assert f.gas_constant == pytest.approx(461.5, rel=0.001)


def test_critical_radius_is_the_kelvin_radius():
    s = Surface(subcooling=5)
    f = s.fluid
    assert s.critical_radius == pytest.approx(2 * f.surface_tension * f.temperature / (f.latent_heat * f.liquid_density * 5))  # fmt: skip
    assert Surface(subcooling=1).critical_radius == pytest.approx(5 * s.critical_radius)
    assert s.heat_rate(s.critical_radius) == 0  # a critical drop neither grows nor evaporates


def test_contact_angle_and_cap_volume():
    s = Surface(advancing_deg=120, receding_deg=60)
    assert math.degrees(s.theta) == pytest.approx(90)
    assert s.cap == pytest.approx(2 * math.pi / 3)  # a hemisphere
    assert Surface(advancing_deg=180 - 1e-9, receding_deg=180 - 1e-9).cap == pytest.approx(4 * math.pi / 3, rel=1e-4)
    for bad in (dict(advancing_deg=80, receding_deg=90), dict(advancing_deg=181, receding_deg=10), dict(subcooling=0)):
        with pytest.raises(ValueError):
            Surface(**bad)


def test_departure_radius_balances_gravity_against_hysteresis():
    s = Surface(advancing_deg=100, receding_deg=80)
    r, f = s.departure_radius, s.fluid
    weight = f.liquid_density * 9.80665 * s.cap * r**3
    hold = s.fluid.surface_tension * 2 * r * math.sin(s.theta) * (math.cos(math.radians(80)) - math.cos(math.radians(100)))  # fmt: skip
    assert weight == pytest.approx(hold, rel=1e-12)
    assert Surface(tilt_deg=0).departure_radius == math.inf
    # Less hysteresis, or lower gravity, means drops leave sooner.
    assert Surface(advancing_deg=92, receding_deg=88).departure_radius < r
    assert s.departure_radius < Surface(advancing_deg=100, receding_deg=80, tilt_deg=30).departure_radius


def test_growth_resistances_add_in_series():
    """dr/dt = dT / (rho L (resistance)), with conduction, coating and interface in series."""
    s = Surface(coating_thickness=1e-6, coating_conductivity=0.2)
    a1, a2, a3 = s.growth
    r, th = 5e-6, s.theta
    q = s.heat_rate(r)
    area_cap = 2 * math.pi * r**2 * (1 - math.cos(th))
    area_base = math.pi * (r * math.sin(th)) ** 2
    resistance = (th / (4 * math.pi * r * s.fluid.conductivity * math.sin(th)) + 1 / (s.interface_coefficient * area_cap)
                  + s.coating_thickness / (s.coating_conductivity * area_base))  # fmt: skip
    assert q == pytest.approx(s.subcooling * (1 - s.critical_radius / r) / resistance, rel=1e-12)
    assert s.heat_rate(r) < Surface().heat_rate(r)  # a coating is a resistance in the way


def test_rose_distribution_is_normalised():
    """Rose's law assumes the drops tile the wall: their footprints add up to its whole area."""
    s = STEAM
    m = s.departure_radius
    lo = m * 1e-6
    r = np.geomspace(lo, m, 200001)
    area = np.trapezoid(math.pi * (r * math.sin(s.theta)) ** 2 * s.rose_distribution(r, m), r)
    # Integrating from lo instead of 0 leaves out exactly (lo/m)^(1/3) of the wall.
    assert area == pytest.approx(math.sin(s.theta) ** 2 * (1 - (lo / m) ** (1 / 3)), rel=1e-4)


def test_small_drop_distribution_joins_rose_smoothly():
    s = STEAM
    re = 0.5 / math.sqrt(s.sites)
    assert s.small_distribution(re) == pytest.approx(s.rose_distribution(re), rel=1e-9)
    d = 1e-4
    slope = np.log(s.small_distribution(re * (1 - d)) / s.small_distribution(re * (1 - 2 * d))) / np.log(1 / (1 - d))
    assert slope == pytest.approx(-8 / 3, rel=1e-3)  # Rose's exponent, by construction


@pytest.mark.parametrize("subcooling", [1, 2, 5, 10])
def test_theory_reproduces_rose_s_measured_steam_correlation(subcooling):
    """With 1e12 sites/m2, a figure reported for well promoted surfaces, the population theory
    lands within 40 % of Rose's fit to experiments, over a decade of subcooling."""
    s = Surface(sites=1e12, subcooling=subcooling, advancing_deg=95, receding_deg=85)
    assert s.population_flux() / rose_steam_correlation(100, subcooling) == pytest.approx(1, rel=0.4)
    # And dropwise condensation is worth having: a film on a 0.1 m wall is far worse.
    assert s.film_flux(0.1) < 0.2 * s.population_flux()


# -- the simulated wall ----------------------------------------------------------------------


def test_volume_is_conserved_exactly():
    w = Wall(STEAM, 4e-3, seed=3)
    w.run(8, 1)
    condensed, shed, held = w.balance
    assert condensed == pytest.approx(shed + held, rel=1e-12)
    assert w.counts["born"] - w.counts["merged"] - w.counts["slid"] - w.counts["jumped"] == len(w.drops[0])


def test_no_two_drops_overlap():
    for angle in (80, 90, 140):
        s = Surface(sites=2.5e8, advancing_deg=angle + 5, receding_deg=angle - 5)
        w = Wall(s, 4e-3, seed=3)
        w.run(6)
        x, y, r = w.drops
        dx = x[:, None] - x
        dx -= w.size * np.round(dx / w.size)
        gap = dx**2 + (y[:, None] - y) ** 2
        if math.cos(s.theta) > 0:  # footprints touch first
            limit = ((r[:, None] + r) * math.sin(s.theta)) ** 2
        else:
            gap = gap + (math.cos(s.theta) * (r[:, None] - r)) ** 2
            limit = (r[:, None] + r) ** 2
        np.fill_diagonal(gap, np.inf)
        assert (gap >= limit * (1 - 1e-9)).all()


def test_a_lone_drop_grows_as_the_equation_says():
    """One drop on a bare wall: integrate dr/dt independently and compare."""
    s = Surface(sites=1e6, tilt_deg=0)
    # Sites are placed at random, so a close pair merges early; step finely and stop before it.
    w = Wall(s, 4e-3, seed=5, renucleate=False, dt=0.02)
    w.run(w.dt)  # one step: every site gets its drop, none of them touch
    r0, t0 = w.drops[2].max(), w.time
    radius, elapsed = r0, 0.0
    while w.counts["merged"] == 0 and w.time < 60:  # stop before any two drops meet
        radius, elapsed = w.drops[2].max(), w.time - t0
        w.run(0.1)
    assert elapsed > 0.5 and radius > 100 * r0
    a1, a2, a3 = s.growth
    rc = s.critical_radius
    n = 2_000_000
    r = r0
    h = elapsed / n
    for _ in range(n):  # midpoint rule, far finer than the simulation's own steps
        k = a1 * (1 - rc / r) / (a2 * r + a3)
        mid = r + 0.5 * h * k
        r += h * a1 * (1 - rc / mid) / (a2 * mid + a3)
    assert radius == pytest.approx(r, rel=2e-3)


def test_coverage_settles_at_the_breath_figure_value():
    """Without renucleation the pattern coarsens to a constant coverage near 0.55,
    independent of patch size and seed, as breath-figure experiments find."""
    final = []
    for size, seed in ((15e-3, 1), (15e-3, 2), (30e-3, 1)):
        w = Wall(Surface(sites=2.5e8, tilt_deg=0), size, seed=seed, renucleate=False)
        w.run(w.dt)
        while len(w.drops[0]) > 400:
            w.run(w.time)  # double the elapsed time each round
        final.append(w.coverage)
    assert np.mean(final) == pytest.approx(0.55, abs=0.03)
    assert np.std(final) < 0.01


def test_drops_leave_the_wall_when_they_should():
    s = Surface(sites=2.5e8, advancing_deg=95, receding_deg=85)
    w = Wall(s, 6 * s.departure_radius, seed=1)
    w.run(60, 5)
    assert w.counts["slid"] > 0
    # Nothing larger than the departure radius is ever left behind.
    assert w.drops[2].max() < s.departure_radius * 1.001
    assert w.balance[1] > 0


def test_jumping_removes_drops_and_clears_the_wall():
    sup = dict(sites=1e10, advancing_deg=162, receding_deg=158)
    plain, jump = Wall(Surface(**sup), 6e-4, seed=1), Wall(Surface(jump_radius=20e-6, **sup), 6e-4, seed=1)
    a, b = plain.steady(turnovers=3), jump.steady(turnovers=3)
    assert jump.counts["jumped"] > 100 and plain.counts["jumped"] == 0
    assert b.coverage < a.coverage
    assert jump.drops[2].max() < 2 * 20e-6 * 2 ** (1 / 3)


def test_the_distribution_follows_rose_above_the_site_spacing():
    s = Surface(sites=1e9, advancing_deg=91.5, receding_deg=88.5)
    w = Wall(s, 6 * s.departure_radius, seed=2)
    radii = []
    w.steady(turnovers=3, on_sample=lambda w: radii.append(w.drops[2].copy()))
    re = 0.5 / math.sqrt(s.sites)
    edges = np.geomspace(4 * re, s.departure_radius / 3, 9)
    mid = np.sqrt(edges[1:] * edges[:-1])
    ratio = size_distribution(radii, edges, w.size**2) / s.rose_distribution(mid)
    assert 0.5 < np.exp(np.mean(np.log(ratio))) < 1.6
    # The measured exponent should be near Rose's -8/3.
    slope = np.polyfit(np.log(mid), np.log(size_distribution(radii, edges, w.size**2)), 1)[0]
    assert slope == pytest.approx(-8 / 3, abs=0.4)


def test_steady_state_is_reproducible_and_its_error_bar_is_honest():
    runs = [Wall(Surface(sites=1e9, advancing_deg=91.5, receding_deg=88.5), 2.5e-3, seed=s).steady(turnovers=3)
            for s in (1, 2, 3)]  # fmt: skip
    q = np.array([r.heat_flux for r in runs])
    assert q.std() < 0.1 * q.mean()
    assert all(r.standard_error < 0.25 * r.heat_flux for r in runs)


def test_a_wall_that_never_sheds_is_reported():
    w = Wall(Surface(sites=2.5e8, tilt_deg=0), 2e-3, seed=1)
    with pytest.raises(RuntimeError, match="no steady state"):
        w.steady(max_time=0.5)


def test_too_small_a_patch_is_refused():
    with pytest.raises(ValueError, match="nucleation sites"):
        Wall(Surface(sites=1e6), 1e-4)


def test_known_size_of_the_numerical_errors():
    """The README says the default time step reads about 4 % high and a small patch a few per cent
    low. Fail if either grows."""
    s = Surface(sites=1e8, advancing_deg=91.5, receding_deg=88.5)

    def flux(size, finer=1):
        walls = [Wall(s, size * s.departure_radius, seed=k) for k in range(4)]
        for w in walls:
            w.dt /= finer
        return np.mean([w.steady(turnovers=6).heat_flux for w in walls])

    base = flux(6)
    assert 0.90 < flux(6, finer=4) / base < 1.02
    assert 0.98 < flux(10) / base < 1.10


def test_steady_refuses_a_wall_that_drops_cannot_leave():
    """It used to run forever."""
    with pytest.raises(ValueError, match="never leave"):
        Wall(Surface(sites=2.5e8, tilt_deg=0), 2e-3, seed=1).steady()
