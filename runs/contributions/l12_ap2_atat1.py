"""O94973, PMID 24097348. Direct AP2 recruitment of ATAT1 in
clathrin-coated pits supports K40 acetylation. Use an AP2A2-only
assembly pulse from l11_ap2a2 with generic preload and AP2A1 absent.
Sample the KRIT1-track cohort near cortical pits. The reported
roughly one third of growing ends pausing at pits is not a rate.

Compare marked lattice and EGFR selection at variable AP2A2 and
equal ATAT1. Retained includes one enzyme, AP2, EPN3, PIP2 and
clathrin equivalent. Each K40 gains one acetyl and releases CoA.
Liver copies and turnover do not establish active pit abundance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_atat1 import active, sites, marked, donor, coa
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_epsin_egfr import competent
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PitTransferase(BAF45Binding):
    source = (
        "Assume one transferable enzyme per available AP2 site, "
        "1/(U T) association and 2 T dwell as for epsin selection. "
        "Allow cargo selection and enzyme turnover after release."
    )


class PitAcetylation(Component):
    source = (
        "Assume local concentration doubles effective l01_atat1 "
        "transfer from 1 to 2/(U² T). Lumen access and end pausing "
        "implicit. The mobile enzyme continues its existing reactions."
    )
    catalyst: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    acetylated: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    rate = parameter(2 / (U * U * T), nonnegative=True)
    mark = cycle(rate=rate * catalyst * bare * donor, publish_extent=True,
                 per_cycle=[move(1, bare, acetylated), move(1, donor, spent)])


held = cell.stock(cytosol, "ap2_epn3_pit_atat1", U)
parts: tuple[Component, ...] = (
    PitTransferase(scaffold=competent, partner=active, assembled=held),
    PitAcetylation(catalyst=held, bare=sites, acetylated=marked, donor=donor, spent=coa),
)
start: dict[Stock, Quantity] = {held: 0 * U}
