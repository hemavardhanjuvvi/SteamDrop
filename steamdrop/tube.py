# SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
"""A condenser tube: cooling water inside, metal, and either a film or drops outside."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from math import log

from .surface import Fluid, G


@dataclass(frozen=True)
class Tube:
    """One horizontal tube at one place along its length.

    Args:
      outer, wall: outside diameter and wall thickness, m.
      conductivity: of the metal, W/m/K. Titanium 21, stainless steel 16, 90/10 copper-nickel 50, brass 110.
      water: temperature of the cooling water here, degC.
      speed: of the water, m/s.
      fouling: resistance of deposits on the water side, m2K/W.
    """

    outer: float = 0.0254
    wall: float = 0.0007
    conductivity: float = 21.0
    water: float = 25.0
    speed: float = 2.0
    fouling: float = 0.0

    @property
    def inner(self) -> float:
        return self.outer - 2 * self.wall

    def water_side(self) -> float:
        """Heat-transfer coefficient in turbulent flow, W/m2K: Gnielinski (1976), smooth tube, bulk properties."""
        from CoolProp.CoolProp import PropsSI

        rho, mu, k, pr = (PropsSI(p, "T", self.water + 273.15, "P", 3e5, "Water") for p in ("D", "V", "L", "PRANDTL"))
        re = rho * self.speed * self.inner / mu
        if re < 3000:
            raise ValueError(f"the water flow is not turbulent (Re = {re:.0f})")
        f = (0.79 * log(re) - 1.64) ** -2
        return k / self.inner * (f / 8) * (re - 1000) * pr / (1 + 12.7 * (f / 8) ** 0.5 * (pr ** (2 / 3) - 1))

    def resistance(self) -> float:
        """From the outside of the metal to the water, m2K/W of outside surface."""
        ratio = self.outer / self.inner
        return self.outer * log(ratio) / (2 * self.conductivity) + ratio * (1 / self.water_side() + self.fouling)


def film_on_tube(fluid: Fluid, outer: float, subcooling: float) -> float:
    """Heat flux of Nusselt's film around one horizontal tube, W/m2."""
    f = fluid
    h = 0.729 * (f.liquid_density * (f.liquid_density - f.vapour_density) * G * f.latent_heat * f.conductivity**3
                 / (f.viscosity * outer * subcooling)) ** 0.25  # fmt: skip
    return h * subcooling


@dataclass(frozen=True)
class Balance:
    flux: float  # W/m2 of outside surface
    subcooling: float  # steam minus outside of the metal, K
    overall: float  # W/m2K


def balance(tube: Tube, steam: float, flux: Callable[[float], float]) -> Balance:
    """Find the wall temperature at which what condenses is what the water carries away.

    ``flux`` gives the heat flux on the outside for a subcooling in K and must rise with it.
    """
    total, r = steam - tube.water, tube.resistance()
    if total <= 0:
        raise ValueError("the water must be colder than the steam")
    lo, hi = 1e-6 * total, total
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if flux(mid) < (total - mid) / r else (lo, mid)
    q = (total - lo) / r
    return Balance(q, lo, q / total)
