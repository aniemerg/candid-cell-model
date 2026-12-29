"""Q9Y4H2. Compare IGF1-driven PIP3 delivery with changing
IRS2 supply. Ligand and the original receptor phosphate stay
on IGF1R throughout docking. Only transfer releases a PI3K-ready
scaffold. Count one new phosphate and one ADP per such release.
Existing l08_egfr_irs2 owns PI3K capture and substrate conversion.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_igf1r import active, atp_c, adp_c
from runs.contributions.l08_egfr_irs2 import idle, marked
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IgfAdaptor(Component):
    source = (
        "PMID 9832424 IGF-I-dependent IRS2 phosphorylation and PI3K "
        "association in human SH-SY5Y cells lacking IRS1. Assume direct "
        "IGF1R transfer at one representative tyrosine and exclusion "
        "of IRS1 during this encounter in a coexpressing cohort. "
        "Borrow IGF1R 1/(U T) association, 0.5/T escape, and assume "
        "1/T transfer at unit ATP. No isoform preference inferred."
    )
    receptor: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=association * receptor * adaptor,
                 per_cycle=[move(1, receptor, held), spend(1, adaptor)])
    leave = cycle(rate=escape * held,
                  per_cycle=[move(1, held, receptor), form(1, adaptor)])
    prime = cycle(rate=transfer * held * atp,
                  per_cycle=[move(1, held, receptor), form(1, marked), move(1, atp, adp)],
                  publish_extent=True)


held = cell.stock(cytosol, "active_igf1_igf1r_irs2", U)
parts: tuple[Component, ...] = (
    IgfAdaptor(receptor=active, adaptor=idle, held=held, marked=marked, atp=atp_c, adp=adp_c),
    Access(pool=held).named("igf1r_irs2_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
