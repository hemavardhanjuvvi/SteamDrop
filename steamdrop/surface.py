# SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
"""Physics of one droplet: how fast it grows and when it leaves.

SI units throughout, angles in radians unless a name says otherwise. Drops are spherical caps with
radius of curvature r and contact angle theta.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from math import acos, cos, pi, sin, sqrt

import numpy as np

G = 9.80665


@dataclass(frozen=True)
class Fluid:
    """Saturated fluid properties."""

    temperature: float  # K
    liquid_density: float
    vapour_density: float
    latent_heat: float  # J/kg
    conductivity: float  # liquid, W/m/K
    viscosity: float  # liquid, Pa s
    surface_tension: float
    gas_constant: float  # specific, J/kg/K


def fluid(name: str = "Water", celsius: float = 100.0) -> Fluid:
    """Properties from CoolProp at saturation."""
    from CoolProp.CoolProp import PropsSI

    t = celsius + 273.15
    q = lambda key, x: PropsSI(key, "T", t, "Q", x, name)  # noqa: E731
    return Fluid(t, q("D", 0), q("D", 1), q("H", 1) - q("H", 0), q("L", 0), q("V", 0),
                 PropsSI("I", "T", t, "Q", 0, name), 8.314462618 / PropsSI("M", name))  # fmt: skip


@dataclass(frozen=True)
class Surface:
    """A cooled wall and the vapour in front of it.

    Args:
      fluid: saturated vapour.
      subcooling: vapour minus wall temperature, K.
      advancing_deg, receding_deg: contact angles. Drops take the mean angle; their difference
        holds them against gravity.
      sites: nucleation sites per m2.
      coating_thickness, coating_conductivity: hydrophobic layer.
      accommodation: condensation coefficient of the vapour interface.
      tilt_deg: 90 is a vertical wall, 0 is horizontal (no shedding by gravity).
      jump_radius: merging drops both larger than this leave the wall. None switches jumping off.
    """

    fluid: Fluid = field(default_factory=fluid)
    subcooling: float = 2.0
    advancing_deg: float = 95.0
    receding_deg: float = 85.0
    sites: float = 1e9
    coating_thickness: float = 0.0
    coating_conductivity: float = 0.2
    accommodation: float = 1.0
    tilt_deg: float = 90.0
    jump_radius: float | None = None

    def __post_init__(self):
        if not 0 < self.receding_deg <= self.advancing_deg < 180:
            raise ValueError("need 0 < receding <= advancing < 180 degrees")
        if self.subcooling <= 0:
            raise ValueError("no condensation without subcooling")

    @property
    def theta(self) -> float:
        a, b = np.radians([self.advancing_deg, self.receding_deg])
        return acos((cos(a) + cos(b)) / 2)

    @property
    def cap(self) -> float:
        """Volume of a drop is cap * r^3."""
        c = cos(self.theta)
        return pi / 3 * (1 - c) ** 2 * (2 + c)

    @property
    def critical_radius(self) -> float:
        """Smallest drop that does not evaporate again (Kelvin and Clausius-Clapeyron)."""
        f = self.fluid
        return 2 * f.temperature * f.surface_tension / (f.latent_heat * f.liquid_density * self.subcooling)

    @property
    def interface_coefficient(self) -> float:
        """Kinetic-theory heat-transfer coefficient of the liquid-vapour interface."""
        f, a = self.fluid, self.accommodation
        return 2 * a / (2 - a) / sqrt(2 * pi * f.gas_constant * f.temperature) * f.vapour_density * f.latent_heat**2 / f.temperature  # fmt: skip

    @property
    def growth(self) -> tuple[float, float, float]:
        """(a1, a2, a3) in dr/dt = a1 (1 - rc/r) / (a2 r + a3).

        Conduction through the drop, the coating and the interface in series, after
        Kim & Kim (2011), doi:10.1115/1.4003742.
        """
        f, th = self.fluid, self.theta
        c, s = cos(th), sin(th)
        a1 = self.subcooling / (f.liquid_density * f.latent_heat * (1 - c) ** 2 * (2 + c))
        a2 = th / (4 * f.conductivity * s)
        a3 = 1 / (2 * self.interface_coefficient * (1 - c)) + self.coating_thickness / (self.coating_conductivity * s * s)
        return a1, a2, a3

    def heat_rate(self, r):
        """Heat through one drop, W."""
        a1, a2, a3 = self.growth
        f = self.fluid
        drdt = a1 * (1 - self.critical_radius / r) / (a2 * r + a3)
        return f.liquid_density * f.latent_heat * 3 * self.cap * r**2 * drdt

    @property
    def departure_radius(self) -> float:
        """Radius at which gravity beats contact-angle hysteresis."""
        g = G * sin(np.radians(self.tilt_deg))
        a, b = np.radians([self.advancing_deg, self.receding_deg])
        hold = cos(b) - cos(a)
        if g <= 1e-9:
            return np.inf
        f, c = self.fluid, cos(self.theta)
        return sqrt(6 * hold * sin(self.theta) * f.surface_tension / (pi * (2 - 3 * c + c**3) * f.liquid_density * g))

    # -- what theory says about the whole wall ------------------------------------------------

    def rose_distribution(self, r, r_max: float | None = None):
        """Le Fevre & Rose: drops per m2 per metre of radius, for drops that grow by merging."""
        m = r_max or self.departure_radius
        return (r / m) ** (-2 / 3) / (3 * pi * r**2 * m)

    def small_distribution(self, r, r_max: float | None = None):
        """Kim & Kim: drops smaller than half the site spacing, which grow alone until they are
        swept. ``tau`` follows from joining Rose's curve with equal value and slope."""
        m = r_max or self.departure_radius
        a1, a2, a3 = self.growth
        re, rc = 0.5 / sqrt(self.sites), self.critical_radius
        tau = 3 * re**2 * (a2 * re + a3) ** 2 / (a1 * (11 * a2 * re**2 - 14 * a2 * re * rc + 8 * a3 * re - 11 * a3 * rc))
        lg = np.log((r - rc) / (re - rc))
        b1 = a2 / (tau * a1) * ((re**2 - r**2) / 2 + rc * (re - r) - rc**2 * lg)
        b2 = a3 / (tau * a1) * (re - r - rc * lg)
        return (self.rose_distribution(re, m) * r * (re - rc) / (re * (r - rc)) * (a2 * r + a3) / (a2 * re + a3)
                * np.exp(b1 + b2))  # fmt: skip

    def population_flux(self, r_max: float | None = None) -> float:
        """Heat flux from the two distributions together, W/m2. The established theory for q."""
        m, re = r_max or self.departure_radius, 0.5 / sqrt(self.sites)
        total = 0.0
        for lo, hi, n in ((self.critical_radius * 1.0001, re, self.small_distribution), (re, m, self.rose_distribution)):
            r = np.geomspace(lo, hi, 4001)
            f = self.heat_rate(r) * n(r, m)
            total += float(np.trapezoid(f, r) if hasattr(np, "trapezoid") else np.trapz(f, r))
        return total

    def film_flux(self, height: float) -> float:
        """Nusselt's laminar film on a vertical wall, for comparison, W/m2."""
        f = self.fluid
        h = 0.943 * (f.liquid_density * (f.liquid_density - f.vapour_density) * G * f.latent_heat * f.conductivity**3
                     / (f.viscosity * height * self.subcooling)) ** 0.25  # fmt: skip
        return h * self.subcooling


def rose_steam_correlation(celsius: float, subcooling: float) -> float:
    """Heat flux of good dropwise condensation of steam, W/m2: the fit in Rose (2002),
    doi:10.1243/09576500260049034, as later papers quote it. I have not seen the original page, so
    check the quadratic term there before you rely on it. It adds 6 % at 1 K and 60 % at 10 K."""
    return 1e3 * celsius**0.8 * (5 * subcooling + 0.3 * subcooling**2)
