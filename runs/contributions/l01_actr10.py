"""Complete the dynactin filament supply at its pointed end.

PMID 22918948 links Arp11 and p62 to dynactin stability and identifies
p27/p25 as peripheral. PMID 25809162 supplies mammalian stoichiometry.
Use only the fully outfitted case. The matched remainder contains eight
Arp1, a barbed-end capping heterodimer and one p27/p25 pair. It excludes
ACTB and the shoulder, which l12_dctn2 already charges at completion.

Replace the matched complement pulse with separate inputs. Compare
BICD2 delivery with limiting Arp11 at fixed p62. Each complement and
each downstream dynactin retain one of each. Niu et al. PMID 35579278
hepatocyte totals (37300 ACTR10 and 89900 DCTN4 copies/cell) include
incorporated material so cannot initialize free supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l12_dctn2 import complement
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PointedEnd(Component):
    source = (
        "Assume stable commitment of one ACTR10 and one DCTN4 per "
        "matched set. Borrow shoulder assembly 1 T at unit amounts. "
        "This reserves materials without assuming order of attachment."
    )
    arp11: Stock = reads_amount(U)
    p62: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    commit = cycle(rate=assembly * arp11 * p62 * remainder,
                   per_cycle=[move(1, remainder, complete), spend(1, arp11), spend(1, p62)],
                   publish_extent=True)


arp11 = cell.stock(cytosol, "available_actr10", U)
p62 = cell.stock(cytosol, "available_dctn4", U)
remainder = cell.stock(cytosol, "arp1_barbed_cap_p27_p25_sets", U)
parts: tuple[Component, ...] = (
    PointedEnd(arp11=arp11, p62=p62, remainder=remainder, complete=complement),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (arp11, p62, remainder)}
