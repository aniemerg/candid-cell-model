"""R-HSA-3780995, PMID 15930137. Human cell and biochemical
evidence for malin-dependent laforin ubiquitination and degradation.
Restrict to a supplied GYG2-associated subcohort of phosphorylated
glucan sites. Do not count inactive GYG2:GYS2 sets as primed glycogen.
Each site drawn from l01_laforin returns unchanged to repair after
tagging. The existing PTG branch remains responsible for PTG loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_laforin import active, marked
from runs.contributions.l09_nhlrc1 import ligase, donor
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l09_erad import Delivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GranuleContact(Component):
    source = (
        "Set accessible fraction above zero only for hepatic GYG2-linked "
        "phosphoglucan input. Assume 1 T capture at unit sites, 1 T escape. "
        "Use existing malin complex in trans, borrowing PTG transfer "
        "1/(U² T). Assume one chain package targets one subunit, leaving "
        "a monomer. Allow dimer recovery at 1/(U T)."
    )
    enzyme: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    malin: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    accessible = parameter(0, within=(0, 1))
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    pairing = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=accessible * binding * enzyme * site,
                    per_cycle=[move(1, enzyme, held), spend(1, site)])
    return_free = cycle(rate=release * held, per_cycle=[move(1, held, enzyme), form(1, site)])
    tag = cycle(rate=transfer * held * malin * package,
                per_cycle=[move(1, held, tagged), form(1, single), form(1, site), spend(1, package)],
                publish_extent=True)
    recover = cycle(rate=pairing * single * single, per_cycle=[spend(2, single), form(1, enzyme)])


held, single, tagged, busy, products = (cell.stock(cytosol, key, U) for key in (
    "gyg2_glucan_laforin", "released_laforin", "tagged_laforin", "proteasome_laforin", "laforin_peptides"))
route = GranuleContact(enzyme=active, site=marked, held=held, malin=ligase, package=donor, tagged=tagged, single=single).named("malin_laforin_granulecontact")
parts: tuple[Component, ...] = (
    route, Access(pool=held).named("gyg2_laforin_access"),
    Access(pool=active).named("laforin_dimer_access"),
    Access(pool=marked).named("phosphoglucan_access"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_laforin"),
    Process(bound=busy, free=free, products=products).named("process_laforin"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (held, single, tagged, busy, products)}
