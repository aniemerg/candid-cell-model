"""At fixed reserve compare linear and looped starts across S6K2 inputs.
Each converted allotment retains one phosphate and remains available for
both initiation routes. Include scanning and 48S states in factor totals.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_linear import accessory
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class InitiationReserve(Component):
    source = (
        "Q9UBS0 RHEA:17989. PMC394247 reports eIF4B Ser422 phosphorylation "
        "by S6K2 in vitro. PMID 16763566 links phosphorylation to eIF3 "
        "interaction. Model a limiting case where this additional cohort "
        "joins the initiation pool after phosphorylation. Basal B/H "
        "allotments remain independent. Count matched eIF4H inventory "
        "with each eIF4B, not a preassembled dimer. Assume one transfer/T "
        "at unit kinase and ATP, no reversal during a short pulse."
    )
    kinase: Stock = reads_amount(U)
    reserve: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    recruit = cycle(rate=transfer * kinase * reserve * atp,
                    per_cycle=[move(1, reserve, available), move(1, atp, adp)], publish_extent=True)


active = cell.stock(cytosol, "active_rps6kb2", U)
reserve = cell.stock(cytosol, "eif4b_eif4h_reserve", U)
activation = InitiationReserve(kinase=active, reserve=reserve, available=accessory, atp=atp_c, adp=adp_c)
supply = synthesis(active, 0 * U / T, source="Optional pulse of already active S6K2.")
loss = degradation(active, 0.1 / T, source="Assume 10 T active lifetime.")
parts: tuple[Component, ...] = (activation, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U, reserve: 0 * U}
