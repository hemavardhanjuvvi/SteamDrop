# SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
"""Is it worth making a condenser tube shed drops?

    python examples/condenser_tube.py          # about ten minutes on one core

A power-station condenser: steam at 40 degC, water at 25 degC flowing at 2 m/s in a 1 inch titanium tube. The outside is
either a film or drops. Writes docs/condenser_tube.npz for tools/figures.py.
"""

from pathlib import Path

import numpy as np

from steamdrop import Surface, Tube, Wall, balance, film_on_tube, fluid, rose_steam_correlation

STEAM = 40.0
TUBES = {
    "titanium, clean": Tube(),
    "titanium, fouled": Tube(fouling=1e-4),
    "copper-nickel, clean, 3 m/s": Tube(wall=0.0012, conductivity=50.0, speed=3.0),
}
SITES = {1e8: 4, 1e9: 3, 3.16e9: 2}  # per m2, and how many random patterns to average

if __name__ == "__main__":
    water = fluid("Water", STEAM)
    out = {"better": np.geomspace(1, 300, 200)}
    for name, tube in TUBES.items():
        film = balance(tube, STEAM, lambda d, t=tube: film_on_tube(water, t.outer, d))
        h = film.flux / film.subcooling
        gain = [balance(tube, STEAM, lambda d, k=k * h: k * d).overall / film.overall - 1 for k in out["better"]]
        limit = 1 / tube.resistance() / film.overall - 1
        layer = 0.2 / h * 1e6
        print(f"{name:28} film {h:6.0f} W/m2K outside, {film.overall:5.0f} overall; perfect drops {limit:+.0%}; "
              f"ten times better {np.interp(10, out['better'], gain):+.0%}; a polymer layer of {layer:.0f} um cancels everything")  # fmt: skip
        out |= {f"gain {name}": np.array(gain), f"film {name}": h, f"limit {name}": limit}
    good = balance(TUBES["titanium, clean"], STEAM, lambda d: rose_steam_correlation(STEAM, d))
    film = balance(TUBES["titanium, clean"], STEAM, lambda d: film_on_tube(water, 0.0254, d))
    out["rose"] = np.array([good.flux / good.subcooling, good.overall / film.overall - 1])
    print(
        f"good drops as measured (Rose): {out['rose'][0]:.0f} W/m2K at {good.subcooling:.2f} K, tube {out['rose'][1]:+.0%}"
    )
    rows, tube = [], TUBES["titanium, clean"]
    film = balance(tube, STEAM, lambda d: film_on_tube(water, tube.outer, d))
    for n, seeds in SITES.items():
        s = Surface(fluid=water, sites=n, advancing_deg=91.5, receding_deg=88.5)
        q = [Wall(s, 6 * s.departure_radius, seed=k).steady(8).heat_flux / s.subcooling for k in range(seeds)]
        h = float(np.mean(q))
        b = balance(tube, STEAM, lambda d, h=h: h * d)
        theory = s.population_flux() / s.subcooling
        rows.append((n, h, theory, b.overall / film.overall - 1))
        print(
            f"{n:8.2e} sites/m2: {h:6.0f} W/m2K simulated, {theory:6.0f} by theory, tube {rows[-1][-1]:+.0%}",
            flush=True,
        )
    out["simulated"] = np.array(rows)
    np.savez_compressed(Path(__file__).parent.parent / "docs/condenser_tube.npz", **out)
