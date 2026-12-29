"""CPX-9068 competes for H3K27ac through an optional recruited cohort.

The CPX-9068 roster contains one each RCOR3, HDAC1, KDM1A and FAD
(ECO:0005546 paralogy). Treat intact complexes as enzyme units. No
K27 demethylation assigned to KDM1A. eLife 57663 Table 1, 100 nM
designer H3K27ac mononucleosomes at 37 C, reports CoREST versus NuRD
V/E of 0.093 and 0.0077 per minute. Transfer the ratio to RCOR3 as
an assumption following l07_corest. No conversion of minutes to T.
Compare 0 and 0.1 U eligible recruitment sites at fixed enzyme supply,
following BRD4 binding and free + bound enzyme. Sites represent a
localization constraint distinct from acetyl reader docks.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_sin3b import acetate
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked
from runs.protein_turnover import degradation, synthesis


class RcorThree(Component):
    source = (
        "Borrow 2 T residence from SIN3B. Assume 1 T capture at 0.1 U sites. "
        "Buffered water. Use the shared nuclear acetate product and existing "
        "acetylated-site allocation of l07_corest."
    )
    soluble: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    binding = parameter(10 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter((0.4 * 0.093 / 0.0077) / (U * T), nonnegative=True)
    dock = cycle(
        rate=binding * soluble * vacant,
        per_cycle=[spend(1, soluble), spend(1, vacant), form(1, occupied)],
    )
    detach = cycle(
        rate=release * occupied,
        per_cycle=[spend(1, occupied), form(1, soluble), form(1, vacant)],
    )
    erase = cycle(
        rate=activity * occupied * acetyl,
        per_cycle=[spend(1, acetyl), form(1, available), form(1, product)],
        publish_extent=True,
    )


free = cell.stock(nucleus, "free_rcor3_hdac1", U)
sites = cell.stock(nucleus, "rcor3_hdac1_docks", U)
bound = cell.stock(nucleus, "bound_rcor3_hdac1", U)
complex_9068 = RcorThree(soluble=free, vacant=sites, occupied=bound, acetyl=acetylated,
                          available=unmarked, product=acetate)
parts: tuple[Component, ...] = (
    complex_9068, RemodelerAccess(pool=free).named("rcor3_hdac1_access"),
    synthesis(free, 0.01 * U / T, source="Match active CoREST supply in l07_corest."),
    degradation(free, 0.1 / T, source="Assume bound enzyme protected, free lifetime 10 T."),
)
start: dict[Stock, Quantity] = {free: 0.1 * U, sites: 0 * U, bound: 0 * U}
