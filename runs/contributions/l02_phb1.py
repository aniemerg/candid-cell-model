"""CPX-5741 leaves copy numbers open. Use the 11 PHB1:PHB2 pairs
in the 2.8 Å cryo-EM assembly (PMC12478178) as a structural case.
Assume one accessible DNAJC19 position per scaffold. Replace the
assembled pulse in l02_dnajc19 with inserted subunits. PHB2 shortage
at fixed PHB1 can free DNAJC19 for MAGMAS and TIM23 import.
For either chain count free plus pairs plus 11 times free and occupied
sites, accounting for free loss. Matrix indexes inner membrane states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_dnajc19 import sites
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ProhibitinScaffold(Component):
    source = (
        "Assume 1 T pairing at 1 U partner, like DNAJC19 capture. "
        "Pool intermediate oligomers as pair equivalents and commit "
        "half the pool per T. Stable assembled scaffold over this pulse."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    closure = parameter(0.5 / T, nonnegative=True)
    pair = cycle(rate=capture * first * second,
                 per_cycle=[move(1, first, paired), spend(1, second)])
    assemble = cycle(rate=closure * paired / 11,
                     per_cycle=[spend(11, paired), form(1, available)], publish_extent=True)


phb1, phb2, paired = states = tuple(cell.stock(matrix, "imm_" + name, U)
                                   for name in ("phb1", "phb2", "phb1_phb2_pair"))
parts: tuple[Component, ...] = (
    ProhibitinScaffold(first=phb1, second=phb2, paired=paired, available=sites),
    *(part for name, chain in (("phb1", phb1), ("phb2", phb2)) for part in (
        Access(pool=chain).named(name + "_insertion_access"),
        synthesis(chain, 0 * U / T, source="Conditional inserted inner membrane pulse."),
        degradation(chain, 0.05 / T, source="Assume free lifetime ten times closure time."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
