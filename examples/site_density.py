# SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
"""What limits a dropwise condenser: where drops are born, or how they leave?

    python examples/site_density.py            # about 15 min on one core

Steam at 100 degC and 2 K subcooling. Writes docs/site_density.npz for tools/figures.py.
"""

from pathlib import Path

import numpy as np

from tushar import Surface, Wall, size_distribution

DOCS = Path(__file__).parent.parent / "docs"


def sliding(sites):
    return Surface(sites=sites, advancing_deg=91.5, receding_deg=88.5)


def jumping(radius):
    return Surface(sites=1e10, advancing_deg=162, receding_deg=158, jump_radius=radius)


def main():
    out = {"film": Surface().film_flux(0.1)}
    rows = []
    for n in (1e8, 3.16e8, 1e9, 3.16e9, 1e10):
        s = sliding(n)
        wall, radii = Wall(s, 6 * s.departure_radius, seed=2), []
        r = wall.steady(turnovers=4, on_sample=lambda w, keep=radii: keep.append(w.drops[2].copy()))
        rows.append((n, r.heat_flux, r.standard_error, s.population_flux()))
        print(f"sites {n:8.2e}/m2  q = {r.heat_flux / 1e3:6.1f} +- {r.standard_error / 1e3:.1f} kW/m2  theory {rows[-1][3] / 1e3:6.1f}  coverage {r.coverage:.2f}  {wall.counts}", flush=True)  # fmt: skip
        if n == 3.16e9:
            edges = np.geomspace(1e-6, s.departure_radius, 22)
            out |= {"edges": edges, "density": size_distribution(radii, edges, wall.size**2), "sites": n, "drops": wall.drops, "size": wall.size}  # fmt: skip
    out["sliding"] = np.array(rows)

    rows = []
    for radius in (5e-6, 10e-6, 20e-6, 40e-6, None):
        s = jumping(radius)
        largest = min(s.departure_radius, 4 * radius if radius else np.inf)
        wall = Wall(s, max(6 * largest, 6e-4), seed=2)
        r = wall.steady(turnovers=4)
        rows.append((radius or np.nan, r.heat_flux, r.standard_error))
        print(f"jumping above {radius and radius * 1e6} um  q = {r.heat_flux / 1e3:6.1f} +- {r.standard_error / 1e3:.1f} kW/m2  coverage {r.coverage:.2f}  {wall.counts}", flush=True)  # fmt: skip
    out["jumping"] = np.array(rows)
    np.savez_compressed(DOCS / "site_density.npz", **out)


if __name__ == "__main__":
    main()
