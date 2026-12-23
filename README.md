# SteamDrop

[![Tests](https://github.com/hemavardhanjuvvi/SteamDrop/actions/workflows/test.yml/badge.svg)](https://github.com/hemavardhanjuvvi/SteamDrop/actions/workflows/test.yml) ![Licence: PolyForm Noncommercial 1.0.0](https://img.shields.io/badge/licence-PolyForm%20Noncommercial%201.0.0-blue)

**Every droplet on a condenser wall, from the first nucleus to the drop that slides off.**

Steam that condenses in drops instead of a film can carry several times more heat, which is why people coat condenser tubes. How much more depends on a crowd of drops that spans three decades of size, all growing, merging and leaving. The usual way to predict it is to assume a size distribution, the one Le Fevre and Rose wrote down in 1966. SteamDrop assumes nothing about sizes. It follows every drop.

![A patch of wall with drops growing, merging and sliding off, drawn from the simulation](docs/wall.gif)

**Try it live: [hemavardhanjuvvi.github.io/SteamDrop](https://hemavardhanjuvvi.github.io/SteamDrop/).** It runs the same model in your browser, with sliders for the surface. There is nothing to install. The code is in [`demo/`](demo).

## What it shows

Steam at 100 °C on a wall 2 K colder, with 3° of contact angle hysteresis.

![One simulated patch, heat flux against site density, and drop sizes against the power law](docs/site_density.png)

- **The classical power law holds for large drops and fails for small ones.** At 10⁹ sites/m² it is right above a radius of about 50 µm. At 16 µm, half the spacing between sites, it predicts almost three times too many drops, because a drop that small has not met a neighbour yet. (Below 10 µm the simulated points scatter, because a newborn drop grows several µm in one time step.)
- **So the theory promises too much heat.** Even with Kim and Kim's correction for small drops, it is 33 % above the simulation at 10⁸ sites/m² and 45 % above it at 3 × 10⁹. A larger simulation of the same kind from Padua ([Mirafiori et al., 2024](https://research.unipd.it/handle/11577/3507091)) finds the same direction, with a smaller gap of 20 to 30 %.
- **Ten times more starting sites give about twice the heat.** The flux grows as site density to the power 0.34 over this range.
- **Dropwise is not better by default.** These drops need about 10⁹ sites/m² to beat a 10 cm water film. Theory says 4 × 10⁸.
- **Making drops jump off barely helps on a crowded wall.** On a superhydrophobic wall with 10¹⁰ sites/m², clearing every merged drop above 5 µm cuts the covered area from 92 % to 35 % and adds only 4 % heat. Drops much smaller than that already carry most of it.

How far to trust the fluxes: random site patterns move them by about 1 %. The default time step reads about 4 % high. A patch three times taller and wider than the one used here carries about 8 % more. So read them as good to 10 %, which is well inside the gap to the theory.

## Use it

```sh
pip install git+https://github.com/hemavardhanjuvvi/SteamDrop
```

```python
from steamdrop import Surface, Wall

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
from steamdrop import Surface, fluid
r134a = Surface(fluid=fluid("R134a", 40), sites=1e10, advancing_deg=110, receding_deg=95)
```

`examples/site_density.py` is the sweep above. It writes the data for the figure.

## How it works

- **Growth.** Each drop is a spherical cap. Heat crosses the liquid-vapour interface, the coating and the cap in series, following Kim and Kim (2011); the resulting `dr/dt = a1 (1 - rc/r) / (a2 r + a3)` is integrated exactly for the part that has a closed form, with the slowly varying factor at the midpoint.
- **Merging.** Drops are indexed on a stack of grids, each twice as coarse as the last, and a drop looks for partners on its own grid and coarser ones. One drop may span a thousand times another's radius, which is what makes a single grid useless here.
- **Leaving.** A drop slides when gravity beats contact-angle hysteresis, sweeping everything in its path; or, on a superhydrophobic wall, two merging drops above a set radius jump away.
- **Birth.** Sites are fixed, placed once at random. A bare site grows a new drop as soon as the drop covering it has gone.

The wall is periodic sideways and has a top and a bottom. Volume is conserved exactly: condensed equals shed plus held to one part in 10¹², and the tests check it.

## What the tests check

| Check | Agreement |
|---|---|
| A lone drop against an independent fine integration of its own growth law | 0.2 % |
| Volume condensed against volume shed plus volume held | 10⁻¹² |
| No two drops overlapping, at contact angles from 80° to 140° | exact |
| Departure radius against the force balance it comes from | 10⁻¹² |
| Rose's distribution normalised over the wall area | 10⁻⁴ |
| The small-drop branch joining Rose's at the site spacing, in value and slope | 10⁻⁹ |
| Coverage of a coarsening pattern at 90°, against the 0.55 of breath-figure experiments (Beysens, *C. R. Physique* 7, 2006) | 0.55 ± 0.03 |
| The browser demo against the Python model: single drop, then six whole walls | 10⁻⁵, then 5 % |
| Finer time step and larger patch | the sizes given above |
| Population theory at 10¹² sites/m² against Rose's fit to steam experiments, 1–10 K | 10 % low at 1 K, 39 % low at 10 K |

## Limits

- **Nucleation site density is an input, not a prediction.** It is the single most important number here, it spans four decades in the literature, and measuring it is an open problem. Every flux in this README depends on it. The Padua group needed 5 × 10¹² sites/m² to match their own experiment. That is a thousand times more than this code simulates in reasonable time, so for real surfaces it gives trends and the error of the theory, not a design value.
- **Use it at contact angles near or above 90°.** A merged drop here jumps straight to its new round shape. On a surface that wets more, its edge sticks and it covers more. Experiments give a covered fraction near 0.70 at 60°, and this model still gives 0.55.
- Drops are spherical caps with one contact angle, so they do not deform as they slide, and sliding is instantaneous.
- Vapour is uniform at saturation: no vapour-side resistance, no non-condensable gas, no sweeping of the vapour by the flow.
- Merging is instantaneous and conserves volume, with the new drop at the centre of mass. The jumping criterion is a radius threshold, not a surface-energy budget.
- A wall is one patch under uniform subcooling. Its height matters a little, as said above, but there is no connection to a tube wall or a coolant.

## Licence

[PolyForm Noncommercial 1.0.0](LICENSE): free for research, teaching and personal use. See [COMMERCIAL.md](COMMERCIAL.md) for company use.
