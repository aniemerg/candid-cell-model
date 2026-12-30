"""HeLa whole-volume scenario, separate from protein/dry-mass stocks.

Volume is pL. Division partitions a parent's material into two daughters.
The reversible mitotic water term does not synthesize protein. Zlotek-
Zlotkiewicz et al. 2015, doi:10.1083/jcb.201505056, Fig. 1H and S2:
HeLa swelling 20.7% of rounding volume (SEM 0.7%, n=60).
Timing and shape below are assumed approximations to the relative traces.
"""
from dataclasses import dataclass
import math


@dataclass(frozen=True)
class VolumeLaw:
    mode: str = "balanced"
    doubling_h: float = 24.67
    cycle_h: float = 20.
    birth_pl: float = 1.406
    anchor_h: float = 16.
    anchor_pl: float = 2.328
    swelling: float = .207
    rounding_h: float = 19.
    peak_h: float = 19.6
    division_h: float = 20.

    def __post_init__(self):
        if self.mode not in ("constant", "linear", "exponential", "balanced", "duration"):
            raise ValueError("Unknown growth law")
        if min(self.doubling_h, self.cycle_h, self.birth_pl, self.anchor_h, self.anchor_pl) <= 0:
            raise ValueError("Positive size and duration required")
        if not 0 <= self.rounding_h < self.peak_h < self.division_h or self.swelling < 0:
            raise ValueError("Invalid swelling schedule")

    def water_fraction(self, age_h):
        """Fractional volume increment with smooth rise and fall."""
        if age_h <= self.rounding_h or age_h >= self.division_h:
            return 0.
        if age_h <= self.peak_h:
            x = (age_h-self.rounding_h)/(self.peak_h-self.rounding_h)
        else:
            x = (self.division_h-age_h)/(self.division_h-self.peak_h)
        return self.swelling * math.sin(math.pi*x/2)**2

    def combined_pl(self, age_h, water=True):
        """Counterfactual parent or summed daughters at elapsed age, in pL.

        Postdivision values continue the undivided material trajectory.
        Equal daughters each have half this volume after division.
        """
        if age_h < 0:
            raise ValueError("Age must be nonnegative")
        if self.mode == "constant":
            base = self.birth_pl
        elif self.mode == "linear":
            base = self.birth_pl + (self.anchor_pl-self.birth_pl)*age_h/self.anchor_h
        else:
            k = {"exponential": math.log(self.anchor_pl/self.birth_pl)/self.anchor_h,
                 "balanced": math.log(2)/self.doubling_h,
                 "duration": math.log(2)/self.cycle_h}[self.mode]
            base = self.birth_pl * math.exp(k*age_h)
        return base * (1+self.water_fraction(age_h) if water else 1.)

    def concentration_ratio(self, age_h, cytosol_fraction_constant=True):
        """Fixed amount, relative concentration to birth if fractions stay fixed."""
        if not cytosol_fraction_constant:
            raise ValueError("Supply compartment volumes for changing fractions")
        return self.birth_pl/self.combined_pl(age_h)

@dataclass(frozen=True)
class MitoticWater:
    """Volume excess relative to rounding volume, indexed by minutes from rounding.

    Fig. 1F of Zlotek-Zlotkiewicz et al. 2015 marks a 39 min rise
    to the peak. The return over 90 min and smooth sinusoidal
    interpolation are exploratory approximations, not measured kinetics.
    """
    amplitude: float = .207
    rise_min: float = 39.
    fall_min: float = 90.

    def fraction(self, minutes_from_rounding):
        t = minutes_from_rounding
        if t <= 0 or t >= self.rise_min+self.fall_min:
            return 0.
        x = (t/self.rise_min if t <= self.rise_min
             else (self.rise_min+self.fall_min-t)/self.fall_min)
        return self.amplitude * math.sin(math.pi*x/2)**2
