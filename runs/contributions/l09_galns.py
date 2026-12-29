"""Track a terminal GalNAc-6-sulfate on short chondroitin fragments.

R03 P34059 GO:0043890 (IDA 243071) supports the 6-sulfatase step.
PMID 11707436 reports human HexA and HexS hydrolysis of the bis-sulfated
C6S-3 trisaccharide in vitro at acidic pH. Include direct HexA cleavage
as a competing fate, so a cut alone need not supply free GalNAc. Exclude
HexS from this limited comparison. Track the terminal sulfate only.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_gm2a import hexa, released
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_ids import sulfate
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ChondroitinProcessing(Component):
    source = (
        "R03 P34059 EC 3.1.6.4 and PMID 11707436. Borrow HexA's "
        "illustrative 1/(U T) cleavage scale for both glycosidase routes "
        "and for desulfation to make either order accessible. No measured "
        "rate equality implied. Assume permissive pH and excess water."
    )
    enzyme: Stock = reads_amount(U)
    hexosaminidase: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    shorter: Stock = reads_amount(U)
    ion: Stock = reads_amount(U)
    free_sugar: Stock = reads_amount(U)
    sulfated_sugar: Stock = reads_amount(U)
    removal = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    bypass = parameter(1 / (U * T), nonnegative=True)
    uncover = cycle(
        rate=removal * enzyme * capped,
        per_cycle=[spend(1, capped), form(1, exposed), form(1, ion)],
        publish_extent=True,
    )
    cut = cycle(
        rate=cleavage * hexosaminidase * exposed,
        per_cycle=[spend(1, exposed), form(1, shorter), form(1, free_sugar)],
        publish_extent=True,
    )
    direct = cycle(
        rate=bypass * hexosaminidase * capped,
        per_cycle=[spend(1, capped), form(1, shorter), form(1, sulfated_sugar)],
        publish_extent=True,
    )


galns = cell.stock(lysosome, "active_galns", U)
capped = cell.stock(lysosome, "chondroitin_galnac6s_ends", U)
exposed = cell.stock(lysosome, "chondroitin_galnac_ends", U)
shorter = cell.stock(lysosome, "chondroitin_trimmed_chains", U)
sulfated_sugar = cell.stock(lysosome, "released_galnac6s", U)
processing = ChondroitinProcessing(
    enzyme=galns, hexosaminidase=hexa, capped=capped, exposed=exposed,
    shorter=shorter, ion=sulfate, free_sugar=released, sulfated_sugar=sulfated_sugar,
)
supply = synthesis(galns, 0.1 * U / T, source="Assume steady active delivery at 1 U.")
loss = degradation(galns, 0.1 / T, source="Borrow illustrative 10 T IDS lifetime.")
parts: tuple[Component, ...] = (
    processing, supply, loss, Access(pool=capped).named("chondroitin_access"),
)
# Optional pulse. Only free GalNAc enters the existing GALK2 salvage path.
start: dict[Stock, Quantity] = {
    galns: 1 * U, capped: 0 * U, exposed: 0 * U, shorter: 0 * U, sulfated_sugar: 0 * U,
}
