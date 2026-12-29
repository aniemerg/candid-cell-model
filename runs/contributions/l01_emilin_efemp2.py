"""PMID 36351433, matrix deposition and extractability in human
and mouse connective tissue. Test EMILIN1-dependent EFEMP2 retention
on an existing elastic fibre. Compare restin and collagen IV occupancy
with different fibre presentation. Include anchored in EFEMP2,
ELN:FBLN5 site and EMILIN1 trimer balances. Extracellular retention
is distinct from the earlier intracellular pro-LOX copper handoff.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_restin import free
from runs.contributions.l06_emilin_fibre import presented
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FibulinAnchorage(Component):
    source = (
        "Choose one accessible EFEMP2 per presented EMILIN1 trimer "
        "and exclude simultaneous integrin occupancy as a limiting "
        "case. Borrow restin 1/(U T) encounter and 4 T residence. "
        "Only released EFEMP2 returns to the free turnover route."
    )
    site: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.25 / T, nonnegative=True)
    retain = cycle(rate=capture * site * partner,
                   per_cycle=[move(1, site, anchored), spend(1, partner)], publish_extent=True)
    release = cycle(rate=escape * anchored,
                    per_cycle=[move(1, anchored, site), form(1, partner)])


anchored = cell.stock(cytosol, "matrix_eln_fbln5_emilin1_efemp2", U)
parts: tuple[Component, ...] = (FibulinAnchorage(site=presented, partner=free, anchored=anchored),)
start: dict[Stock, Quantity] = {anchored: 0 * U}
