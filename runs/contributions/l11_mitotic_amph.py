"""Conditional dividing AMPH-positive cohort, excluding mature synapses.
Compare EPN3 BAR recruitment and scission as CDK1-cyclin B rises.
Count one AMPH dimer free, marked or on each BAR or neck including
cargo-loaded necks. Two phosphate equivalents stay on marked dimers.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_ireb2 import pair
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_aak1 import amph
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MitoticAmphiphysin(Component):
    source = (
        "PMID 11113134 CDK1-cyclin B phosphorylates AMPH in the "
        "CDK5-targeted region, with phosphorylation during mitosis. "
        "PMID 17419807 reduced membrane binding measured for CDK5. "
        "Transfer direction to CDK1 as a hypothesis, limiting case "
        "of negligible recruitment while marked. Use one effective "
        "mark per chain without assigning sites, two transfers per "
        "dimer at half the unit-input AAK1 scale. No reversal until "
        "mitotic exit, outside this pulse."
    )
    kinase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    mark = cycle(rate=transfer * kinase * free * atp,
                 per_cycle=[move(1, free, marked), move(2, atp, adp)], publish_extent=True)


marked = cell.stock(cytosol, "mitotic_amph_dimer_2p", U)
parts: tuple[Component, ...] = (
    Access(pool=amph).named("amph_recruitment_or_mark"),
    MitoticAmphiphysin(kinase=pair, free=amph, marked=marked, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
