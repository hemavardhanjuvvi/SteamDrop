# Tushar

[![Tests](https://github.com/hemu171/Tushar/actions/workflows/test.yml/badge.svg)](https://github.com/hemu171/Tushar/actions/workflows/test.yml) ![Licence: PolyForm Noncommercial 1.0.0](https://img.shields.io/badge/licence-PolyForm%20Noncommercial%201.0.0-blue)

**Every droplet on a condenser wall, from the first nucleus to the drop that slides off.**

Steam condensing in drops instead of a film carries roughly ten times the heat, which is why people coat condenser tubes. How much heat depends on a population of drops spanning three decades of size, all of them growing, merging and leaving. The standard way to predict it is a distribution written down by Le Fevre and Rose in 1966, with a hand-off to a small-drop model. Tushar does not assume a distribution: it tracks the drops.

A few million merges per minute of simulated time, on one core.

![Heat flux against nucleation site density, and the simulated drop size distribution against Rose's law](docs/site_density.png)

## What falls out of it

Steam at 100 °C, 2 K subcooling, a vertical wall with 3 degrees of contact-angle hysteresis.

- **The simulated drop sizes follow Rose's law above half the spacing between nucleation sites,** with the right slope, and fall below it under that — because a small drop there has no neighbours to merge with yet, which is exactly where the theory's assumption fails.
- **The heat flux rises as the square root of the site density**, 15 kW/m² at 10⁸ sites/m² to 69 kW/m² at 10¹⁰. The theory agrees in shape but sits 30 % high at every density, because it assumes drops tile the wall perfectly while the simulated wall is 65–85 % covered.
- **Dropwise beats a falling film above about 4 × 10⁸ sites/m².** Below that, promoting dropwise condensation is not worth it.
- **Making drops jump off barely helps here.** On a superhydrophobic wall at 10¹⁰ sites/m², clearing every merged drop above 5 µm drops the coverage from 0.92 to 0.34 — and raises the heat flux by 4 %. The drops that carry the heat are already far smaller than the ones jumping away. Jumping pays when the wall is crowded with large drops, not when it is dense with small ones.

The population theory is in here too (`population_flux`), and with 10¹² sites/m², a figure reported for well-promoted surfaces, it lands within 40 % of Rose's fit to steam experiments across 1–10 K of subcooling. That check runs in the test suite.

## Use it

```sh
pip install git+https://github.com/hemu171/Tushar
```

```python
from tushar import Surface, Wall

surface = Surface(sites=1e9, subcooling=2.0, advancing_deg=95, receding_deg=85)
print(surface.critical_radius, surface.departure_radius)   # 10 nm, 1.0 mm
print(surface.population_flux(), surface.film_flux(0.1))   # theory, and a film for comparison

wall = Wall(surface, size=6e-3, seed=1)
steady = wall.steady(turnovers=4)      # run until the wall forgets how it started
print(steady.heat_flux, "+-", steady.standard_error, "W/m2, coverage", steady.coverage)
x, y, r = wall.drops                   # every drop, any time you like
```

Any fluid CoolProp knows:

```python
from tushar import Surface, fluid
r134a = Surface(fluid=fluid("R134a", 40), sites=1e10, advancing_deg=110, receding_deg=95)
```

`examples/site_density.py` is the sweep above and writes the data for the figure.

## How it works

- **Growth.** Each drop is a spherical cap. Heat crosses the liquid-vapour interface, the coating and the cap in series, following Kim and Kim (2011); the resulting `dr/dt = a1 (1 - rc/r) / (a2 r + a3)` is integrated exactly for the part that has a closed form, with the slowly varying factor at the midpoint.
- **Merging.** Drops are indexed on a stack of grids, each twice as coarse as the last, and a drop looks for partners on its own grid and coarser ones. One drop may span a thousand times another's radius, which is what makes a single grid useless here.
- **Leaving.** A drop slides when gravity beats contact-angle hysteresis, sweeping everything in its path; or, on a superhydrophobic wall, two merging drops above a set radius jump away.
- **Birth.** Sites are fixed, placed once at random. A bare site grows a new drop as soon as the drop covering it has gone.

The wall is periodic sideways and has a top and a bottom. Volume is conserved exactly: condensed equals shed plus held, to the last digit, and the tests check it.

## What the tests check

| Check | Agreement |
|---|---|
| A lone drop against an independent fine integration of its own growth law | 0.2 % |
| Volume condensed against volume shed plus volume held | 10⁻¹² |
| No two drops overlapping, at contact angles from 80° to 140° | exact |
| Departure radius against the force balance it comes from | 10⁻¹² |
| Rose's distribution normalised over the wall area | 10⁻⁴ |
| The small-drop branch joining Rose's at the site spacing, in value and slope | 10⁻⁹ |
| Coverage of a coarsening pattern, against breath-figure experiments | 0.55 ± 0.03, and independent of patch size and seed |
| Population theory against Rose's measured steam correlation, 1–10 K | within 40 % |

## Limits

- **Nucleation site density is an input, not a prediction.** It is the single most important number here, it spans four decades in the literature, and measuring it is an open problem. Every flux in this README is conditional on it.
- Drops are spherical caps with one contact angle, so they do not deform as they slide, and sliding is instantaneous.
- Vapour is uniform at saturation: no vapour-side resistance, no non-condensable gas, no sweeping of the vapour by the flow.
- Merging is instantaneous and conserves volume, with the new drop at the centre of mass. The jumping criterion is a radius threshold, not a surface-energy budget.
- A wall is one patch under uniform subcooling. There is no plate-length effect and no connection to a tube wall or a coolant.

## Licence

[PolyForm Noncommercial 1.0.0](LICENSE): free for research, teaching and personal use. See [COMMERCIAL.md](COMMERCIAL.md) for company use.
