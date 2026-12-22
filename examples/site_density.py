# SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
"""What limits a dropwise condenser: where drops are born, or how they leave?

    python examples/site_density.py            # about half an hour on one core

Steam at 100 degC and 2 K subcooling. Every case is run from several random site patterns, and the
spread between them is the error bar. Writes docs/site_density.npz for tools/figures.py.
"""

from pathlib import Path

import numpy as np

from steamdrop import Surface, Wall, size_distribution

DOCS = Path(__file__).parent.parent / "docs"
SHOWN = 1e9  # the case whose drop sizes are kept


def sliding(sites):
    return Surface(sites=sites, advancing_deg=91.5, receding_deg=88.5)


def jumping(radius):
    return Surface(sites=1e10, advancing_deg=162, receding_deg=158, jump_radius=radius)


def repeat(surface, size, seeds, turnovers, on_sample=None):
    """Mean heat flux, its standard error between site patterns, coverage, departures."""
    q, cover, left = [], [], 0
    for seed in seeds:
        wall = Wall(surface, size, seed=seed)
        r = wall.steady(turnovers=turnovers, on_sample=on_sample)
        q.append(r.heat_flux)
        cover.append(r.coverage)
        left += wall.counts["slid"] + wall.counts["jumped"]
    return np.mean(q), np.std(q, ddof=1) / np.sqrt(len(q)), np.mean(cover), left, wall


def main():
    out = {"film": Surface().film_flux(0.1), "shown": SHOWN}
    rows = []
    for n, seeds, turnovers in ((1e8, 8, 12), (3.16e8, 6, 10), (1e9, 5, 8), (3.16e9, 3, 5)):
        s, radii = sliding(n), []
        keep = (lambda w, keep=radii: keep.append(w.drops[2].copy())) if n == SHOWN else None
        q, e, cover, left, wall = repeat(s, 6 * s.departure_radius, range(seeds), turnovers, keep)
        rows.append((n, q, e, s.population_flux(), cover))
        print(f"sites {n:8.2e}/m2  q = {q / 1e3:5.1f} +- {e / 1e3:.1f} kW/m2  theory {rows[-1][3] / 1e3:5.1f}  coverage {cover:.2f}  departures {left}", flush=True)  # fmt: skip
        if keep:
            edges = np.geomspace(2e-6, s.departure_radius, 24)
            out |= {"edges": edges, "density": size_distribution(radii, edges, wall.size**2)}
            out |= {"drops": wall.drops, "size": wall.size}
    out["sliding"] = np.array(rows)

    rows = []
    for radius in (5e-6, 20e-6, None):
        q, e, cover, left, _ = repeat(jumping(radius), 9.5e-4, range(3), 4)
        rows.append((radius or np.nan, q, e, cover))
        print(f"jumping above {radius and radius * 1e6} um  q = {q / 1e3:5.1f} +- {e / 1e3:.2f} kW/m2  coverage {cover:.2f}  departures {left}", flush=True)  # fmt: skip
    out["jumping"] = np.array(rows)
    np.savez_compressed(DOCS / "site_density.npz", **out)


if __name__ == "__main__":
    main()
