# SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
"""Every droplet on a patch of wall, followed from birth to departure."""

from __future__ import annotations

from dataclasses import dataclass, field
from math import cos, sin

import numba as nb
import numpy as np

from .surface import Surface

# The wall is periodic sideways (x) and has a top and a bottom (y). Sizes of drops span three
# decades, so contacts are found on a stack of grids: a drop sits on the finest grid whose cells
# are at least as wide as the drop, and looks for partners on its own grid and the coarser ones.


@nb.njit(cache=True)
def _reach(r, sn, cs):
    """Largest lateral half-width of a drop."""
    return r * sn if cs > 0 else r


@nb.njit(cache=True)
def _touch(dx, dy, a, b, sn, cs):
    """Do two caps overlap? Below 90 degrees the footprints meet first, above it the bellies."""
    d2 = dx * dx + dy * dy
    if cs > 0:
        s = (a + b) * sn
        return d2 < s * s
    h = cs * (a - b)
    return d2 + h * h < (a + b) * (a + b)


@nb.njit(cache=True)
def _insert(i, x, y, r, size, n0, levels, head, nxt, off, sn, cs, count):
    d = 2 * _reach(r[i], sn, cs)
    lv, n = 0, n0
    while lv < levels - 1 and size / n < d:
        lv += 1
        n >>= 1
    cx = min(int(x[i] / size * n), n - 1)
    cy = min(max(int(y[i] / size * n), 0), n - 1)
    c = off[lv] + cy * n + cx
    nxt[i] = head[c]
    head[c] = i
    count[lv] += 1
    return lv


@nb.njit(cache=True)
def _find(px, py, pr, me, lv0, x, y, r, size, n0, levels, head, nxt, off, sn, cs, count):
    """A drop in contact with the given cap, or -1."""
    n = n0 >> lv0
    for lv in range(lv0, levels):
        if count[lv]:
            cx = min(int(px / size * n), n - 1)
            cy = min(max(int(py / size * n), 0), n - 1)
            span = range(-1, 2) if n >= 3 else range(n)
            for ox in span:
                gx = (cx + ox) % n if n >= 3 else ox
                for oy in range(-1, 2):
                    gy = cy + oy
                    if gy < 0 or gy >= n:
                        continue
                    j = head[off[lv] + gy * n + gx]
                    while j >= 0:
                        if j != me and r[j] > 0:
                            dx = px - x[j]
                            dx -= size * np.round(dx / size)
                            if _touch(dx, py - y[j], pr, r[j], sn, cs):
                                return j
                        j = nxt[j]
        n >>= 1
    return -1


@nb.njit(cache=True)
def _grow(r, n, dt, a1, a2, a3, rc):
    """Advance dr/dt = a1 (1 - rc/r)/(a2 r + a3). The part without rc integrates exactly."""
    gained = 0.0
    for i in range(n):
        if r[i] <= 0:
            continue
        before = r[i]
        steps = 8 if before < 30 * rc else 1
        for _ in range(steps):
            a = r[i]
            mid = a
            for _ in range(2):  # the slowly varying factor is taken at the midpoint
                b = a2 * a * a / 2 + a3 * a + a1 * dt / steps * (1 - rc / max(mid, 1.0000001 * rc))
                new = (np.sqrt(a3 * a3 + 2 * a2 * b) - a3) / a2
                mid = 0.5 * (a + new)
            r[i] = new
        gained += r[i] ** 3 - before**3
    return gained


@nb.njit(cache=True)
def _advance(x, y, r, n, sx, sy, dt, steps, size, n0, levels, off, a1, a2, a3, rc, r_dep, r_jump, sn, cs, stats, renew):
    """One block of time steps. Returns the number of slots in use."""
    head = np.empty(off[levels], np.int32)
    nxt = np.empty(len(x), np.int32)
    count = np.zeros(levels, np.int64)
    order = np.empty(len(x), np.int64)
    for _ in range(steps):
        stats[0] += _grow(r, n, dt, a1, a2, a3, rc)

        merged = True
        while merged:
            merged = False
            # Compact and sort into the grids.
            m = 0
            for i in range(n):
                if r[i] > 0:
                    x[m], y[m], r[m] = x[i], y[i], r[i]
                    m += 1
            n = m
            head[:] = -1
            count[:] = 0
            for i in range(n):
                _insert(i, x, y, r, size, n0, levels, head, nxt, off, sn, cs, count)
            for i in range(n):
                if r[i] <= 0:
                    continue
                d, lv = 2 * _reach(r[i], sn, cs), 0
                while lv < levels - 1 and size / (n0 >> lv) < d:
                    lv += 1
                j = _find(x[i], y[i], r[i], i, lv, x, y, r, size, n0, levels, head, nxt, off, sn, cs, count)
                if j < 0:
                    continue
                merged = True
                a, b = r[i] ** 3, r[j] ** 3
                jumps = min(r[i], r[j]) > r_jump
                dx = x[i] - x[j]
                dx -= size * np.round(dx / size)
                w = a / (a + b)
                x[j] = (x[j] + w * dx) % size
                y[j] += w * (y[i] - y[j])
                r[j] = (a + b) ** (1 / 3)
                r[i] = 0
                stats[1] += 1
                if jumps:
                    stats[2] += a + b
                    stats[5] += 1
                    r[j] = 0
                # The merged drop stays in its old cell for the rest of this pass. The next pass
                # rebuilds the grids, and passes repeat until nothing touches.

        # Gravity: the biggest drops slide off and collect everything in their way.
        slid = False
        for i in range(n):
            if r[i] > r_dep:
                slid = True
                v, m = r[i] ** 3, 0
                for j in range(n):
                    if j != i and r[j] > 0 and y[j] < y[i]:
                        order[m] = j
                        m += 1
                path = order[:m][np.argsort(-y[order[:m]])]
                for j in path:
                    dx = x[i] - x[j]
                    dx -= size * np.round(dx / size)
                    if abs(dx) < _reach(v ** (1 / 3), sn, cs) + _reach(r[j], sn, cs):
                        v += r[j] ** 3
                        r[j] = 0
                stats[2] += v
                stats[3] += 1
                r[i] = 0
        if slid:
            m = 0
            for i in range(n):
                if r[i] > 0:
                    x[m], y[m], r[m] = x[i], y[i], r[i]
                    m += 1
            n = m
            head[:] = -1
            count[:] = 0
            for i in range(n):
                _insert(i, x, y, r, size, n0, levels, head, nxt, off, sn, cs, count)

        # A bare site gives birth to a drop just above the critical size.
        r0 = 1.01 * rc
        for s in range(len(sx) if renew or stats[4] == 0 else 0):
            if n >= len(x):
                break
            if _find(sx[s], sy[s], r0, -1, 0, x, y, r, size, n0, levels, head, nxt, off, sn, cs, count) < 0:
                x[n], y[n], r[n] = sx[s], sy[s], r0
                _insert(n, x, y, r, size, n0, levels, head, nxt, off, sn, cs, count)
                stats[0] += r0**3
                stats[4] += 1
                n += 1
    return n


@dataclass
class Frame:
    """Averages over one sampling interval."""

    time: float
    heat_flux: float
    coverage: float
    drops: int
    largest: float


@dataclass
class Wall:
    """A square patch of wall, ``size`` metres wide and tall.

    Args:
      dt: time step. By default a drop as wide as the spacing between sites needs ten steps to
        grow by its own radius.
      renucleate: whether bare sites give birth to new drops after the first generation.
    """

    surface: Surface
    size: float
    seed: int = 0
    dt: float | None = None
    renucleate: bool = True
    time: float = 0.0
    frames: list[Frame] = field(default_factory=list)

    def __post_init__(self):
        s, rng = self.surface, np.random.default_rng(self.seed)
        n = rng.poisson(s.sites * self.size**2)
        if n < 10:
            raise ValueError("fewer than 10 nucleation sites; use a larger patch or more sites")
        self._sites = rng.uniform(0, self.size, (2, n))
        self._x, self._y, self._r = np.zeros((3, 2 * n + 16))
        self._n = 0
        self._n0 = 1 << max(2, int(np.ceil(np.log2(np.sqrt(n)))))
        self._levels = int(np.log2(self._n0)) + 1
        self._off = np.concatenate([[0], np.cumsum([(self._n0 >> k) ** 2 for k in range(self._levels)])])
        self._stats = np.zeros(6)
        if self.dt is None:
            a1, a2, a3 = s.growth
            re = self.site_radius
            self.dt = 0.1 * re * (a2 * re / 2 + a3) / a1

    @property
    def site_radius(self) -> float:
        """Half the mean spacing of sites: smaller drops grow alone, larger ones by merging."""
        return 0.5 / np.sqrt(self.surface.sites)

    @property
    def drops(self) -> np.ndarray:
        """x, y and r of every drop, shape (3, n)."""
        return np.stack([self._x[: self._n], self._y[: self._n], self._r[: self._n]])

    @property
    def coverage(self) -> float:
        """Fraction of the wall wetted or shaded by drops."""
        th = self.surface.theta
        w = self._r[: self._n] * (sin(th) if th < np.pi / 2 else 1)
        return float(np.pi * (w**2).sum() / self.size**2)

    @property
    def balance(self) -> tuple[float, float, float]:
        """Volume condensed so far, volume shed, volume on the wall, m3."""
        c = self.surface.cap
        return c * self._stats[0], c * self._stats[2], c * float((self._r[: self._n] ** 3).sum())

    @property
    def counts(self) -> dict[str, int]:
        return dict(zip(("merged", "slid", "born", "jumped"), self._stats[[1, 3, 4, 5]].astype(int).tolist()))

    def run(self, seconds: float, sample: float | None = None, on_sample=None) -> list[Frame]:
        """Advance the wall. Returns the averages over each ``sample`` interval."""
        s = self.surface
        th, f = s.theta, s.fluid
        a1, a2, a3 = s.growth
        sample = sample or seconds
        new = []
        for _ in range(max(1, round(seconds / sample))):
            steps = max(1, round(sample / self.dt))
            before = self._stats[0]
            self._n = _advance(
                self._x, self._y, self._r, self._n, *self._sites, self.dt, steps, self.size, self._n0, self._levels,
                self._off, a1, a2, a3, s.critical_radius, s.departure_radius,
                s.jump_radius if s.jump_radius is not None else np.inf, sin(th), cos(th), self._stats, self.renucleate)  # fmt: skip
            span = steps * self.dt
            self.time += span
            q = s.cap * (self._stats[0] - before) * f.liquid_density * f.latent_heat / (span * self.size**2)
            r = self._r[: self._n]
            new.append(Frame(self.time, q, self.coverage, self._n, float(r.max()) if self._n else 0.0))
            if on_sample:
                on_sample(self)
        self.frames += new
        return new

    def steady(self, turnovers: float = 5.0, warm_up: float = 2.0, max_time: float = np.inf, on_sample=None) -> Steady:
        """Run until the wall forgets how it started, then average.

        One turnover is the shedding of as much liquid as the wall holds. The uncertainty comes from
        the scatter between ten consecutive blocks, so slow swings between departures are included.
        """
        if np.isinf(max_time) and np.isinf(self.surface.departure_radius) and self.surface.jump_radius is None:
            raise ValueError("drops never leave a horizontal wall without jumping, so it has no steady state")
        flux, cover, start = [], [], None
        while self.time < max_time:
            f = self.run(20 * self.dt)[0]
            _, shed, held = self.balance
            if start is None:
                if shed >= warm_up * held:
                    start = shed
                continue
            flux.append(f.heat_flux)
            cover.append(f.coverage)
            if on_sample:
                on_sample(self)
            if shed - start >= turnovers * held and len(flux) >= 50:
                break
        else:
            raise RuntimeError(f"no steady state within {max_time:g} s; do drops leave this wall at all?")
        blocks = [b.mean() for b in np.array_split(np.array(flux), 10)]
        return Steady(float(np.mean(flux)), float(np.std(blocks, ddof=1) / np.sqrt(10)), float(np.mean(cover)), len(flux))


@dataclass(frozen=True)
class Steady:
    heat_flux: float
    standard_error: float
    coverage: float
    samples: int


def size_distribution(samples, edges: np.ndarray, area: float) -> np.ndarray:
    """Drops per m2 per metre of radius, averaged over ``samples`` (a list of radius arrays)."""
    n = sum(np.histogram(r, edges)[0] for r in samples)
    return n / (len(samples) * area * np.diff(edges))
