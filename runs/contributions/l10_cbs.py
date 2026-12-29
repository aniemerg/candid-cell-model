"""Human-GEM MAR04323. Use the PLP-loaded CBS already in l06_cbs.

Sulfide equivalents from SUMF1 or SELENBP1 can rejoin cysteine for
glutathione synthesis instead of returning to TMT1B. Transfer one sulfur
per C3 skeleton without requiring CTH or consuming homocysteine. Follow
the l07_tmt1b convention of unresolved protonation and buffered water.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l02_selenbp1 import sulfur
from runs.contributions.l06_asct1 import serine
from runs.contributions.l06_cbs import active, homocysteine
from runs.contributions.l06_cth import cysteine
from runs.contributions.l09_turnover import Access


class SulfurReturn(Component):
    source = (
        "PMID 681363 reports serine sulfhydrase activity of purified human "
        "liver CBS. Retain l06_cbs serine saturation and restrict to sites "
        "unoccupied by homocysteine at its default midpoint. Assume at most "
        "5% of residual 1/T turnover and the TMT1B 1 U sulfur scale. "
        "Physiological contribution unknown."
    )
    enzyme: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    turnover = parameter(0.05 / T, nonnegative=True)
    _free = enzyme * (1.04 * U) / (1.04 * U + competitor)
    capture = cycle(rate=turnover * _free * amino / (1.41 * U + amino)
                    * available / (1 * U + available),
                    per_cycle=[move(1, amino, product), spend(1, available)],
                    publish_extent=True)


route = SulfurReturn(enzyme=active, amino=serine, competitor=homocysteine,
                     available=sulfur, product=cysteine)
parts: tuple[Component, ...] = (route, Access(pool=sulfur).named("cytosolic_sulfide_access"))
start: dict[Stock, Quantity] = {}
