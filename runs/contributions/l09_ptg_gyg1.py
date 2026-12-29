"""R-HSA-3781009 and PMID 18070875. Choose PPP1R3C (PTG) as
the client and the existing malin-laforin complex as the catalyst.
Restrict to material outside PTG:PP1. Use the newly branched GYG1
primer as a proxy for a granule site, without requiring a specific
chain length. Count one GYG1 and eleven residues in each held unit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_nhlrc1 import ptg, ligase, donor, tagged
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_glycogen_branch import seven
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GranulePTGCapture(InhibitorBinding):
    source = (
        "Assume 1 T encounter at unit PTG and 2 T residence. Hold "
        "trimming while occupied as an accessibility limit."
    )


class GranulePTGTransfer(Component):
    source = (
        "Borrow soluble PTG transfer 1/(U² T) with one donor package "
        "and immediate granule release. Retain malin-laforin."
    )
    enzyme: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    granule: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    tag = cycle(rate=transfer * enzyme * held * donor,
                per_cycle=[move(1, held, granule), spend(1, donor), form(1, tagged)], publish_extent=True)


held = cell.stock(cytosol, "gyg1_g4g7_ptg", U)
parts: tuple[Component, ...] = (
    Access(pool=seven).named("gyg1_g4g7_access"),
    Access(pool=held).named("gyg1_ptg_access"),
    GranulePTGCapture(inhibitor=ptg, partner=seven, bound=held),
    GranulePTGTransfer(enzyme=ligase, held=held, granule=seven, donor=donor, tagged=tagged),
)
start: dict[Stock, Quantity] = {held: 0 * U}
