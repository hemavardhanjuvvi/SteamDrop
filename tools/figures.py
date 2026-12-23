# SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
"""Draw the README figures from the npz files that the examples write."""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import EllipseCollection
from matplotlib.ticker import NullFormatter

root = Path(__file__).parent.parent
sys.path.insert(0, str(root))
from steamdrop import Surface  # noqa: E402

SIM, THEORY, GREY = "#257de0", "#b8501a", "#6b6b6b"


def draw():
    plt.style.use(root / "tools/style.mplstyle")
    plt.rcParams.update({"axes.titlesize": 9, "axes.titleweight": "normal", "axes.labelsize": 9, "legend.fontsize": 8,
                         "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.grid": False, "savefig.dpi": 300})  # fmt: skip
    d = np.load(root / "docs/site_density.npz")
    sites, q, err, theory, _ = d["sliding"].T
    fig, (w, a, b) = plt.subplots(1, 3, figsize=(7.2, 2.75), layout="constrained")

    s = Surface(sites=float(d["shown"]), advancing_deg=91.5, receding_deg=88.5)
    x, y, r = d["drops"] * 1e3
    size = float(d["size"]) * 1e3
    for shift in (-size, 0, size):
        w.add_collection(EllipseCollection(2 * r, 2 * r, 0 * r, units="x", offsets=np.c_[x + shift, y], transOffset=w.transData,
                                           facecolor="#9cc4ee", edgecolor=SIM, linewidth=0.25))  # fmt: skip
    w.set(xlim=(0, size), ylim=(0, size), aspect="equal", xlabel="mm", xticks=[0, 1, 2, 3], yticks=[],
          title=f"{len(r):,} drops on one patch".replace(",", " "))  # fmt: skip
    w.spines[["top", "right"]].set_visible(True)

    a.errorbar(
        sites, q / 1e3, yerr=err / 1e3, marker="o", ms=5, lw=1.8, capsize=2, color=SIM, label="every drop simulated"
    )
    a.plot(sites, theory / 1e3, marker="s", ms=4, lw=1.4, ls=(0, (5, 2)), color=THEORY, label="population theory")
    a.axhline(d["film"] / 1e3, color=GREY, lw=1, label="10 cm water film")
    a.set(xscale="log", yscale="log", xlim=(8e7, 4.4e9), ylim=(6, 100), xlabel="starting sites per m²",
          ylabel="heat flux (kW/m²)", title="More starting sites, more heat", yticks=[10, 20, 50, 100], yticklabels=["10", "20", "50", "100"])  # fmt: skip
    a.yaxis.set_minor_formatter(NullFormatter())
    a.legend(loc="lower right")

    edges, density = d["edges"], d["density"]
    mid, keep = np.sqrt(edges[1:] * edges[:-1]), density > 0
    per_mm2 = mid * 1e-6  # drops per mm2 and per e-fold of radius
    b.plot(mid[keep] * 1e6, (density * per_mm2)[keep], "o", ms=4, color=SIM, label="simulated")
    line = np.geomspace(mid[0], mid[-1], 200)
    b.plot(
        line * 1e6,
        s.rose_distribution(line) * line * 1e-6,
        ls=(0, (5, 2)),
        lw=1.4,
        color=THEORY,
        label="Le Fevre and Rose",
    )
    half = 0.5e6 / np.sqrt(s.sites)
    b.axvline(half, color=GREY, lw=1, ls=(0, (1, 2)))
    b.text(half * 1.12, 0.012, "half the spacing\nbetween sites", fontsize=8, color=GREY)
    b.set(xscale="log", yscale="log", ylim=(0.008, 2e4), xlabel="drop radius (µm)", ylabel="drops per mm² per e-fold",
          title="Small drops are over-counted", xticks=[10, 100, 1000], xticklabels=["10", "100", "1000"],
          yticks=[0.01, 1, 100, 1e4], yticklabels=["0.01", "1", "100", "10k"])  # fmt: skip
    b.legend(loc="upper right")
    return fig


def tube():
    d = np.load(root / "docs/condenser_tube.npz")
    fig, ax = plt.subplots(figsize=(7.2, 3.3), layout="constrained")
    lines = {"copper-nickel, clean, 3 m/s": ("#1a7f5a", (0, (5, 2)), "copper-nickel tube, fast water"),
             "titanium, clean": (SIM, "-", "titanium tube"),
             "titanium, fouled": (THEORY, (0, (1, 1.5)), "titanium tube, dirty inside")}  # fmt: skip
    for name, (colour, dash, label) in lines.items():
        gain, limit = 100 * d[f"gain {name}"], 100 * float(d[f"limit {name}"])
        ax.plot(d["better"], gain, color=colour, ls=dash, lw=1.8)
        ax.plot([300, 420], [limit, limit], color=colour, lw=1.2)
        ax.text(450, limit, f"{label}\nnever above +{limit:.0f} %", color=colour, fontsize=8, va="center")
    film = float(d["film titanium, clean"])
    x, y = d["simulated"][1:, 1] / film, 100 * d["simulated"][1:, 3]
    ax.plot(x, y, "o", ms=6, color=SIM, mec="white", mew=1, zorder=3)
    for a, b in zip(x, y):
        ax.annotate("", (a, b), xytext=(3.3, 6), arrowprops=dict(arrowstyle="-", lw=0.7, color=GREY, shrinkB=4))
    ax.text(3.4, 6, "simulated here,\n10⁹ and 3 × 10⁹ sites/m²", fontsize=8, color=GREY, va="center")
    h, gain = d["rose"]
    ax.plot(h / film, 100 * gain, "D", ms=6, color="black", mec="white", mew=1, zorder=3)
    ax.annotate(
        "good drops,\nas measured",
        (h / film, 100 * gain),
        xytext=(6, -22),
        textcoords="offset points",
        fontsize=8,
        color=GREY,
    )
    ax.set(xscale="log", xlim=(1, 300), ylim=(0, 82), xticks=[1, 3, 10, 30, 100, 300], xticklabels=["1", "3", "10", "30", "100", "300"],
           xlabel="how many times better than a film the outside of the tube is", ylabel="extra heat through the tube (%)")  # fmt: skip
    ax.xaxis.set_minor_formatter(NullFormatter())
    for artist in (*ax.lines, *ax.texts):
        artist.set_clip_on(False)
    return fig


if __name__ == "__main__":
    draw().savefig(root / "docs/site_density.png")
    tube().savefig(root / "docs/condenser_tube.png")
