"""R-HSA-9912390. Free phospho-CLOCK:BMAL1 can exchange partners.

PMC8983044, live-cell interaction measurements and a finite-pool
circadian model motivate reversible pairing. Do not convert cellular
concentrations to U or assign a measured phospho-specific lifetime.
The existing l07_arntl pairing uses 1/(U T). Assume dissociation at
0.1/T for an effective 0.1 U equilibrium scale, slower than E-box
release. Occupied dimers must return to the soluble state first.

Return BMAL1 S90P and CLOCK T451P/T461P intact, without another kinase
charge. At fixed dimer pulse vary free NPAS2. Released BMAL1 can be
captured by NPAS2 or lost before reassociation, redistributing CRY1
versus DBP access. Count returned monomers once each. Free CLOCK
turns over on the same illustrative timescale as free BMAL1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_arntl import arntl, clock, clock_bmal1
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.protein_turnover import degradation


class ClockSeparation(Component):
    source = "PMC8983044. Assume 10 T mean soluble residence independent of promoter dwell."
    paired: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    off = parameter(0.1 / T, nonnegative=True)
    split = cycle(rate=off * paired, per_cycle=[spend(1, paired), form(1, first), form(1, second)],
                  publish_extent=True)


parts: tuple[Component, ...] = (
    ClockSeparation(paired=clock_bmal1, first=clock, second=arntl),
    RemodelerAccess(pool=clock).named("phospho_clock_access"),
    degradation(clock, 0.1 / T, source="Assume 10 T free nuclear CLOCK lifetime."),
)
start: dict[Stock, Quantity] = {}
