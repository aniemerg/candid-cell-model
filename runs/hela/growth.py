"""Single-cell dry mass, G1/S entry and division in normal adherent HeLa.

From optical dry mass (pg), Liu et al., PNAS, doi:10.1073/pnas.2002152117,
normal HeLa Dataset S1. Birth and mitosis are filtered in this measurement.
Condition on an observed mass at age 3 h and advance in chronological time.
No true later event times enter a forecast. Dry mass includes non-protein
solids. The size law does not convert mass to volume or to active enzyme.
"""
from dataclasses import dataclass
import math

import numpy as np

ANCHOR_H = 3.
REFERENCE_PG = 450.  # coordinate origin, near early interphase scale, cancels in refits


@dataclass(frozen=True)
class CycleLaw:
    """d(M/Mref)/dt = k_phase*(M/Mref)^power.

    Limits p=0 and p=1 give linear and exponential growth. G1 and S/G2/M
    residence times are fitted independently against log early mass. A
    negative regression coefficient is an effective size dependence, with
    no inference of a particular checkpoint regulator.
    """
    name: str
    power: float
    k_g1: float
    k_late: float
    g1_h: float
    late_h: float
    g1_size_h: float = 0.
    late_size_h: float = 0.

    def __post_init__(self):
        if not 0 <= self.power <= 1 or min(self.k_g1, self.k_late) < 0:
            raise ValueError("Require nonnegative growth and 0 ≤ power ≤ 1")

    def events(self, mass_at_3h):
        """Ages in hours. Bound extrapolations at the forecast origin and a half-hour bin."""
        m = np.asarray(mass_at_3h, dtype=float)
        if np.any(m <= 0) or not np.all(np.isfinite(m)):
            raise ValueError("Need positive dry mass at age 3 h")
        x = np.log(m / REFERENCE_PG)
        g1 = np.maximum(ANCHOR_H, self.g1_h + self.g1_size_h*x)
        late = np.maximum(.5, self.late_h + self.late_size_h*x)
        return g1, g1 + late

    def mass(self, mass_at_3h, age_h):
        """Counterfactual undivided trajectory. Compare only during observed interphase."""
        age = np.asarray(age_h, dtype=float)
        m = np.asarray(mass_at_3h, dtype=float)
        g1, _ = self.events(m)
        if np.any(age < ANCHOR_H):
            raise ValueError("No extrapolation before the observed start")
        clock = self.k_g1*(np.minimum(g1, age) - ANCHOR_H) + self.k_late*np.maximum(age-g1, 0.)
        if self.power == 1.:
            return m * np.exp(clock)
        z = 1. - self.power
        # log1p avoids cancellation in the exponential limit.
        return m * np.exp(np.log1p(z*clock / (m/REFERENCE_PG)**z) / z)

    def specific_rate(self, mass_at_3h, age_h):
        """Instantaneous fractional mass accumulation h^-1 for biosynthesis demand."""
        g1, _ = self.events(mass_at_3h)
        k = np.where(np.asarray(age_h) < g1, self.k_g1, self.k_late)
        return k*(self.mass(mass_at_3h, age_h)/REFERENCE_PG)**(self.power-1.)

    def daughter(self, mass_at_3h, split=.5):
        """One daughter in pg under a specified partition, an unmeasured scenario."""
        if not 0 < split < 1:
            raise ValueError("Division partitions must be between zero and one")
        _, end = self.events(mass_at_3h)
        return split * self.mass(mass_at_3h, end)


def euler_lotka(interdivision_h):
    """Population growth from lineage cycle durations if each cell leaves two daughters.

    2 E[exp(-r*T)] = 1, assuming independent identically distributed durations,
    no net loss and no sampling bias. Filtering complete tracks may violate
    these assumptions. This is not a second term in single-cell growth.
    """
    from scipy.optimize import brentq
    durations = np.asarray(interdivision_h, dtype=float)
    if not durations.size or np.any(durations <= 0.) or np.any(~np.isfinite(durations)):
        raise ValueError("Positive cycle durations required")
    return brentq(lambda r: 2*np.exp(-r*durations).mean() - 1, 0., 2*math.log(2)/durations.min())


@dataclass(frozen=True)
class EarlyGrowth:
    """Condition a growth clock on half-hour samples from age 3 to 6 h.

    The fitted pace coefficient shrinks a short, noisy log slope toward
    the cohort estimate. Size and pace are phenotypes. Neither coefficient
    assigns causality to a single pathway. Times are chronological ages.
    """
    name: str
    log_rate: tuple[float, float, float]
    division_age: tuple[float, float, float]

    def rates(self, early):
        """Return early fitted log slope, future h^-1 and division age in h."""
        x = np.asarray(early, dtype=float)
        if x.shape[-1] != 7 or not np.all(np.isfinite(x) & (x > 0)):
            raise ValueError("Seven positive half-hourly measurements from age 3 to 6 are required")
        centered = np.arange(-1.5, 1.51, .5)
        v = np.log(x) @ centered / (centered @ centered)
        size = np.log(x[..., 0] / REFERENCE_PG)
        pace = v - .03

        def linear(values):
            return values[0] + values[1]*size + values[2]*pace

        # No extrapolation to negative dry-mass production in this growing
        # reference. At most 0.1 h^-1 (about 7 h doubling), a numerical guard.
        return v, np.clip(linear(self.log_rate), 0., .1), np.maximum(6.25, linear(self.division_age))

    def mass(self, early, age_h):
        age = np.asarray(age_h, dtype=float)
        if np.any(age < 6):
            raise ValueError("Forecast from age 6 h")
        _, k, _ = self.rates(early)
        return np.asarray(early)[..., -1] * np.exp(k * (age - 6.))



def peer_clocks(early, *, baseline=None, size=True):
    """One clock per eligible cell from seven early masses per cell.

    Use the median log-mass slope of the other cells in the same culture.
    An isolated cell has no such input. Source for the default size terms
    is the frozen Liu et al. 30-minute experiments 1–3. The time prior is
    independent of pace. No mass observed after age 6 h is an input.
    """
    from .turnover import DOUBLING_H
    if baseline is None:
        from .context import INPUTS
        import json
        params=json.loads((INPUTS/"early_growth/settings.json").read_text())
        baseline=EarlyGrowth(**params["models"]["size"])
    x=np.asarray(early,dtype=float)
    if x.ndim!=2 or len(x)<2:
        raise ValueError("Need a same-culture cohort with at least two cells")
    slopes=baseline.rates(x)[0]
    rate_size=baseline.log_rate[1] if size else 0.
    event_size=baseline.division_age[1] if size else 0.
    return [EarlyGrowth("cohort_size" if size else "cohort",
                        (float(np.median(np.delete(slopes,i))),rate_size,0.),
                        (DOUBLING_H,event_size,0.)) for i in range(len(x))]


def cohort_inputs(early):
    """Return mass, rate and division at the 6 h handoff, in original order."""
    clocks=peer_clocks(early)
    result=[]
    for cell,clock in zip(early,clocks,strict=True):
        _,rate,division=clock.rates(cell)
        result.append(dict(mass_pg=float(cell[-1]), growth_h_inv=float(rate),
                           division_age_h=float(division)))
    return result
