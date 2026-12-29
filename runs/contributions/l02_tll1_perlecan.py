"""O43897. TLL1 as a second protease for perlecan LG3 release.

Reactome R-HSA-3814820 lists BMP1, TLL1, TLL2 and cathepsin L1 for
this cut. PMID 15591058 (Gonzalez 2005, recombinant endorepellin and
cultured mouse and human cells): BMP-1/Tolloid-family proteases
release LG3 at the physiological site. The abstract names the family,
not the members, and gives no efficiencies. l09_perlecan selected
BMP1. This adds the TLL1 alternative on the same intact domain V.

Borrowed: TLL1 at one third of the BMP1 capture, the ratio measured
for pro-LOX with purified mouse enzymes (PMID 11313359). Its transfer
to perlecan is assumed. The 1 T bound cleavage follows l09_perlecan.

TLL1 is held while bound, so perlecan load withdraws it from pro-LOX
activation in l02_tolloid, and each cut removes one intact domain V
from l02_hspg2 and adds one LG3 and one trimmed perlecan to the
l09_perlecan pools. Compare active LOX, LG3 and intact perlecan at
matched pro-LOX and perlecan as the TLL1 cohort varies, with BMP1
present or absent. DAG1-occupied perlecan stays shielded as before.
Nothing happens without the optional extracellular TLL1 cohort. TLL2
and cathepsin L1 stay unassigned. Extracellular pools are indexed
under cytosol as in the owners. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_hspg2 import perlecan
from runs.contributions.l02_tolloid import tll1
from runs.contributions.l09_perlecan import lg3, remainder
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TolloidLg3Release(Component):
    source = (
        "R-HSA-3814820, PMID 15591058. Capture (1/3)/(U T) borrowed from "
        "the pro-LOX ratio to BMP1 (PMID 11313359), turnover 1/T as for "
        "BMP1 on perlecan. One cut, buffered water. The enzyme is "
        "retained and returns free with the products."
    )
    enzyme: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    domain: Stock = reads_amount(U)
    capture = parameter((1 / 3) / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * enzyme * intact,
                 per_cycle=[spend(1, enzyme), move(1, intact, held)])
    split = cycle(rate=turnover * held,
                  per_cycle=[move(1, held, remainder), form(1, domain), form(1, enzyme)],
                  publish_extent=True)


held = cell.stock(cytosol, "extracellular_tll1_perlecan", U)
parts: tuple[Component, ...] = (
    TolloidLg3Release(enzyme=tll1, intact=perlecan, held=held, remainder=remainder,
                      domain=lg3).named("l02b_tll1_perlecan_lg3"),
)
# Held counts one TLL1 and one intact perlecan until the cut.
start: dict[Stock, Quantity] = {held: 0 * U}
