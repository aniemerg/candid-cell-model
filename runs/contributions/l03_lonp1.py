"""R-HSA-9837978, P54886. Select matrix-accessible ALDH18A1 as
a LONP1 client. The interaction motivates capture. Processing after
capture is an assumed fate for a turnover-eligible fraction, without
asserting that all observed encounters are degradative. Reuse LONP1
from l03_alas1. Import remains with TIMM23 and HSPA9 in l03_p5cs.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_alas1 import lon
from runs.contributions.l03_p5cs import active, atp_m, adp_m, phosphate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


def lon_model(coefficient):
    class LonCapture(Component):
        source = (
            "Assume one client per LONP1 assembly. At unit protease "
            "and high ATP half of captures progress to loss, matching "
            "half the unit-protease capture rate. Charge a minimum one ATP "
            "per degraded protein equivalent. Buffer water and protons."
        )
        protease: Stock = reads_amount(U)
        client: Stock = reads_amount(U)
        held: Stock = reads_amount(U)
        retired: Stock = reads_amount(U)
        atp: Stock = reads_amount(U)
        adp: Stock = reads_amount(U)
        pi: Stock = reads_amount(U)
        binding = parameter(coefficient, nonnegative=True)
        release = parameter(1 / T, nonnegative=True)
        digestion = parameter(1 / T, nonnegative=True)
        capture = cycle(rate=binding * protease * client,
                        per_cycle=[spend(1, protease), move(1, client, held)])
        return_client = cycle(rate=release * held,
                              per_cycle=[move(1, held, client), form(1, protease)])
        digest = cycle(
            rate=digestion * held * atp / (1 * U + atp),
            per_cycle=[move(1, held, retired), form(1, protease), move(1, atp, adp), form(1, pi)],
            publish_extent=True,
        )


    return LonCapture


LonCapture = lon_model(0.1 / (U * T))
held = cell.stock(matrix, "lonp1_bound_aldh18a1", U)
retired = cell.stock(matrix, "retired_aldh18a1", U)
route = LonCapture(protease=lon, client=active, held=held, retired=retired,
                   atp=atp_m, adp=adp_m, pi=phosphate)
parts: tuple[Component, ...] = (
    route, Access(pool=lon).named("free_lonp1_access"), Access(pool=held).named("lon_p5cs_access"),
)
# Vary P5CS import and compare free LONP1 available to ALAS1. Sum
# free, held and retired P5CS to count initial and imported enzyme.
start: dict[Stock, Quantity] = {held: 0 * U, retired: 0 * U}
