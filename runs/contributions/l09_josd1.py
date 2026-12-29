"""JOSD1 releases one ester-linked ubiquitin for ATP-dependent reuse.

R03 Q15040 GO:0004843. PNAS doi:10.1073/pnas.2006947118 shows
reversal of recombinant UBE2J2 automodification in vitro. Select a
singly ester-modified cohort on the cytosolic face of ER membranes.
No claim about endogenous occupancy, lysine chains or active-site
thioesters. Released UBE2J2 equivalents remain in the client balance.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_uba6 import ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class EsterRelease(Component):
    source = (
        "PNAS 2006947118 reports JOSD1 catalytic efficiency on a fluorescent "
        "ester substrate around 3.5e4 per M per second. Borrow only the "
        "dilute second-order law. Assume 1 T clearance at 1 U enzyme, "
        "as UBE2J2 accessibility and the concentration scale are unknown."
    )
    enzyme: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    edited: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    efficiency = parameter(1 / (U * T), nonnegative=True)
    release = cycle(rate=efficiency * enzyme * ester,
                    per_cycle=[spend(1, ester), form(1, edited), form(1, free)],
                    publish_extent=True)


enzyme = cell.stock(cytosol, "active_josd1", U)
ester = cell.stock(cytosol, "ube2j2_ub_ester", U)
edited = cell.stock(cytosol, "deesterified_ube2j2", U)
hydrolysis = EsterRelease(enzyme=enzyme, ester=ester, edited=edited, free=ubiquitin)
parts: tuple[Component, ...] = (
    hydrolysis,
    synthesis(enzyme, 0.1 * U / T, source="Illustrative supply maintaining 1 U."),
    degradation(enzyme, 0.1 / T, source="Borrow 10 T UBA6 lifetime."),
)
# Ester plus edited stays fixed. Each release supplies uncharged
# ubiquitin, so UBA6 must still debit ATP before transfer to USE1.
start: dict[Stock, Quantity] = {enzyme: 1 * U, ester: 0.25 * U, edited: 0 * U}
