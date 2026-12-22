# SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
"""Draw docs/*.png from the npz that examples/site_density.py writes."""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

root = Path(__file__).parent.parent
sys.path.insert(0, str(root))
from tushar import Surface, rose_steam_correlation  # noqa: E402

plt.style.use(root / "tools/style.mplstyle")
d = np.load(root / "docs/site_density.npz")
sites, q, err, theory = d["sliding"].T

fig, (a, b) = plt.subplots(1, 2, figsize=(9.6, 3.5), layout="constrained")
a.errorbar(sites, q / 1e3, yerr=err / 1e3, marker="o", ms=5, capsize=3, label="every drop simulated")
a.plot(sites, theory / 1e3, marker="s", ms=5, ls=(0, (5, 2)), label="population theory")
a.axhline(d["film"] / 1e3, color="#00b894", lw=2, label="a falling film")
a.axhline(rose_steam_correlation(100, 2) / 1e3, color="#191919", lw=1, ls=(0, (1, 2)))
a.annotate("Rose's fit to experiments, at far more sites", (1.05e8, rose_steam_correlation(100, 2) / 1e3),
           xytext=(0, 6), textcoords="offset points", fontsize=8.5, color="#666666")  # fmt: skip
a.set(xscale="log", yscale="log", xlabel="nucleation sites (1/m$^2$)", ylabel="heat flux (kW/m$^2$)",
      title="More places to nucleate, more heat")  # fmt: skip
a.legend(loc="lower right")

edges, density = d["edges"], d["density"]
mid = np.sqrt(edges[1:] * edges[:-1])
s = Surface(sites=float(d["sites"]), advancing_deg=91.5, receding_deg=88.5)
keep = density > 0
b.plot(mid[keep] * 1e6, density[keep], marker="o", ms=4, ls="none", label="simulated")
r = np.geomspace(mid[0], mid[-1], 200)
b.plot(r * 1e6, s.rose_distribution(r), ls=(0, (5, 2)), label="Le Fevre and Rose")
b.axvline(0.5e6 / np.sqrt(s.sites), color="#191919", lw=1, ls=(0, (1, 2)))
b.annotate("half the spacing between sites", (0.5e6 / np.sqrt(s.sites), density[keep].min()), xytext=(8, 10),
           textcoords="offset points", fontsize=8.5, color="#666666")  # fmt: skip
b.set(xscale="log", yscale="log", xlabel="drop radius (µm)", ylabel="drops per m$^2$ per m",
      title="Drop sizes at 3.2 × 10$^9$ sites/m$^2$")  # fmt: skip
b.legend(loc="upper right")
fig.savefig(root / "docs/site_density.png")
