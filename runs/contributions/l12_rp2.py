"""Reactome 99 R-HSA-5638007 and linked RP2 binding and release.
doi:10.1038/nsmb.1396 reports strong RP2 stimulation of ARL3 hydrolysis
in vitro. Neglect basal hydrolysis during this short encounter. Use
the Reactome ternary intermediate and replace the lumped UNC119B reset.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_pde6d import inactive
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_unc119b import rp2, busy, carrier
from runs.nuclear_inventory import cell


class GAPReset(Component):
    source = (
        "Assume capture, catalysis and release take 0.5, 0.25 and 0.25 T "
        "at unit free RP2 to retain the previous 1 T reference cycle. "
        "Only free RP2 turns over. Share up to 3 pool equivalents per T. "
        "Buffer water. Allow rapid Pi exchange and carrier return."
    )
    gap: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    before: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    access = share(gap, capacity=limit * gap, grant=proportional)
    binding = parameter(2 / (U * T), nonnegative=True)
    activity = parameter(4 / T, nonnegative=True)
    release = parameter(4 / T, nonnegative=True)
    capture = cycle(rate=binding * gap * occupied,
                    per_cycle=[spend(1, gap), move(1, occupied, before)])
    hydrolyze = cycle(rate=activity * before,
                      per_cycle=[move(1, before, after), form(1, pi)], publish_extent=True)
    reset = cycle(rate=release * after,
                  per_cycle=[move(1, after, gdp), form(1, free), form(1, gap)], publish_extent=True)


before = cell.stock(cilium, "rp2_arl3_gtp_unc119b", U)
after = cell.stock(cilium, "rp2_arl3_gdp_unc119b", U)
reset = GAPReset(gap=rp2, occupied=busy, before=before, after=after,
                 pi=phosphate_c, gdp=inactive, free=carrier)
parts: tuple[Component, ...] = (reset,)
# Include both states in the RP2, ARL3, UNC119B and guanine totals.
start: dict[Stock, Quantity] = {before: 0 * U, after: 0 * U}
