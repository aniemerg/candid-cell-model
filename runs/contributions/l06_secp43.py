"""UPB-Q9HD40-Q9NX07. PMID 16508009 reports joint nuclear
redistribution of SLA/LP, SPS1 and SECp43 in a coexpression context.
Use only that optional cohort. Do not replace the separate catalytic
donor source SEPHS2 with SPS1 or assume obligatory nuclear charging.
At fixed SPS1 compare cytosolic Sec-tRNA formation and GPX1 completion
as SECp43 availability varies. Nuclear cargo retains one free tetramer
equivalent including PLP, plus one allotment of each partner. Bound
cytosolic tRNA states never enter this exchange.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_eefsec import sepsecs
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Secp43Traffic(Component):
    source = (
        "Lump association and transport without assuming direct contact "
        "or partner copy numbers. Assume 1/T transfer at unit partners "
        "and 4 T residence followed by return and dissociation. Closed "
        "partner pulses. Cytosolic SEPSECS turnover stays in l05_eefsec."
    )
    carrier: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    relocate = cycle(rate=transfer * carrier * partner * enzyme,
                     per_cycle=[move(1, enzyme, nuclear), spend(1, carrier), spend(1, partner)],
                     publish_extent=True)
    release = cycle(rate=off * nuclear,
                    per_cycle=[move(1, nuclear, enzyme), form(1, carrier), form(1, partner)])


carrier = cell.stock(cytosol, "free_trnau1ap", U)
partner = cell.stock(cytosol, "available_sephs1", U)
nuclear = cell.stock(nucleus, "secp43_sephs1_sepsecs", U)
parts: tuple[Component, ...] = (
    Secp43Traffic(carrier=carrier, partner=partner, enzyme=sepsecs, nuclear=nuclear),
)
start: dict[Stock, Quantity] = {carrier: 0 * U, partner: 0 * U, nuclear: 0 * U}
