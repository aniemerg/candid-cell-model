"""Q15735 PIPP. PMID 16280363 supports PI(3,4,5)P3 5-phosphatase
activity and membrane localization including PC12 growth cones.
Select the measured lipid reaction in an accessible surface cohort.
Exclude soluble IP3 turnover and insulin-dependent recruitment.
The same PIP3 supports ARAP1 binding. The product can feed INPP4A
after internalization. Count bound and free lipids and one released
phosphate per conversion.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import move
from runs.contributions.l06_tek import pip3
from runs.contributions.l10_inpp5k import pair
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PippConversion(Component):
    source = (
        "Assume 1 U half response and 1/T maximum as a matched "
        "comparison with recruited SKIP. No transfer of its measured "
        "lipid selectivity. Buffer water and protons."
    )
    active: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    bis: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    release = cycle(rate=turnover * active * tri / (1 * U + tri),
                    per_cycle=[move(1, tri, bis), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_surface_inpp5j", U)
reaction = PippConversion(active=active, tri=pip3, bis=pair, pi=phosphate_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, }
