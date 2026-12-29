"""Illustrative redistribution of a finite cytosolic POLDIP3 pool.

R03 CPX-682 Description (MAGOHB variant inferred by paralogy, ECO:0005546)
links POLDIP3 (Q9BY77) to EJC-associated translation. P38919 GO:0005515
row 256981 records protein binding with Q9BY77 (IPI). Neither establishes
the kinetics, amounts, or message specificity used here.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l04_ejc as ejc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Poldip3Recruitment(Component):
    source = (
        "CPX-682 Description and P38919 row 256981. Assume both engaged EJC "
        "cohorts signal equally to a common POLDIP3 pool. Recruitment can "
        "outlast that signal, so this tracks redistribution, not occupied "
        "EJC sites. S6 kinase activity and translation effects are unresolved."
    )
    actb_signal: Stock = reads_amount(U)
    aldh2_signal: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)

    recruitment = parameter(1 / (U * T), nonnegative=True)
    recycling = parameter(0.5 / T, nonnegative=True)
    recruit = flow(
        source=available, target=recruited,
        rate=recruitment * available * (actb_signal + aldh2_signal),
        publish_total=True,
    )
    release = flow(
        source=recruited, target=available, rate=recycling * recruited, publish_total=True,
    )


free = cell.stock(cytosol, "free_poldip3", U)
recruited = cell.stock(cytosol, "recruited_poldip3", U)
response = Poldip3Recruitment(
    actb_signal=ejc.actb_bound, aldh2_signal=ejc.aldh2_bound, available=free, recruited=recruited,
)
parts: tuple[Component, ...] = (response,)
# Synthetic cohort starts entirely available.
start: dict[Stock, Quantity] = {free: 1 * U, recruited: 0 * U}
