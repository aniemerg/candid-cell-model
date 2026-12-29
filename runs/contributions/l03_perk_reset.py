"""OPM-P18031-Q9NZJ5. PMID 22509299 supports negative
regulation of PERK by PTP1B in mouse brown adipocytes.
PMC3328411 maps murine Tyr615 to human Tyr619 and supports
direct dephosphorylation. The kinase activation-loop threonine
is not assigned to this phosphatase. Both catalytic domains
face cytosol from the ER. Interpret l06_perk active sites as
already carrying the relevant tyrosine mark.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_perk import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_ptpn1 import active as phosphatase, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class PerkTyrosineReset(Component):
    source = (
        "Use only free active PTP1B and borrow the dilute "
        "receptor reset slope of 1/(U T). Assume Tyr619 loss "
        "removes effective output over this brief interval. "
        "No claim that all PERK phosphates are removed. "
        "Buffer water and protons."
    )
    enzyme: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    reset: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    remove = cycle(rate=k * enzyme * kinase,
                   per_cycle=[move(1, kinase, reset), form(1, pi)], publish_extent=True)


reset = cell.stock(cytosol, "er_perk_y619_unmarked", U)
parts: tuple[Component, ...] = (
    PerkTyrosineReset(enzyme=phosphatase, kinase=active, reset=reset, pi=phosphate_c),
    Access(pool=active).named("perk_tyrosine_access"),
    degradation(reset, 0.1 / T, source="Use the same lifetime as active PERK."),
)
# Vary active PTP1B at equal PERK input. Compare eIF2B capture
# and count one released phosphate per shifted kinase, retaining
# both PERK states until retirement.
start: dict[Stock, Quantity] = {reset: 0 * U}
