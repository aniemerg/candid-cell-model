"""R-HSA-9907979. PMID 34446601 identifies PAAF1-associated
excess PSMC5 as a mammalian HERC1 substrate. Resolve a second
assembly order. PAAF1 can meet Rpt6 before Rpt3. Subsequent Rpt3
capture feeds the same PSMD10 recruitment step. Assume protection
after pair formation and immediate chaperone recovery on tagging.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_base19 import BaseAssociation, rpt3, rpt6, paaf1, supported
from runs.contributions.l09_herc1 import enzyme, donor
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OrphanRemoval(Component):
    source = (
        "One effective charged donor package per orphan, as for RAF1. "
        "Assume 0.1/T commitment at unit HERC1 and donor, slower than "
        "normal unit partner capture to favor disposal during delays."
    )
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    chaperone: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    transfer = parameter(0.1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=transfer * ligase * donor * complexed,
                 per_cycle=[move(1, complexed, client), spend(1, donor), form(1, chaperone)])


pair, tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in
    ("psmc5_paaf1", "tagged_psmc5", "proteasome_psmc5", "psmc5_peptide_equivalents")
)
parts: tuple[Component, ...] = (
    BaseAssociation(scaffold=rpt6, partner=paaf1, product=pair).named("paaf1_first"),
    BaseAssociation(scaffold=pair, partner=rpt3, product=supported).named("paaf1_add_rpt3"),
    OrphanRemoval(ligase=enzyme, donor=donor, complexed=pair, chaperone=paaf1, client=tagged),
    *(Access(pool=s).named(name + "_access") for s, name in (
        (rpt3, "rpt3"), (rpt6, "rpt6"), (paaf1, "paaf1"), (pair, "rpt6_paaf1"),
    )),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_psmc5"),
    Process(bound=busy, free=free, products=products).named("process_psmc5"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pair, tagged, busy, products)}
