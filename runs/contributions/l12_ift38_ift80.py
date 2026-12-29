"""UPB-Q96AJ1-Q9P2H3. IFT80 joins the B2 tetramer through IFT38.

PMID 26980730 (Katoh et al. 2016, J Biol Chem 291:10962; pairwise
assays in human cells). IFT38 is an essential part of the peripheral
IFT-B subcomplex and binds IFT80 directly. Taschner et al. 2016
(doi:10.15252/embj.201593164, reconstituted Chlamydomonas B2), already
used by l01_ift38, places IFT80 on the IFT57 and IFT38 dimer and
IFT172 on the same tetramer.

l01_ift38 completes B2 with one matched IFT80 and IFT172 set, so
neither chain can limit it alone. Add an ordered route beside it with
separate inputs. The IFT57, 38, 54 and 20 tetramer first takes free
IFT80, a direct contact with IFT38. The product then takes free
IFT172 and becomes the same basal B2 of l08_iftb. IFT80 and IFT172
share membership of B2 without a contact between the free proteins.

Free IFT80 and IFT172 are supplied inputs, absent by default. Compare
B1 joining, kinesin departure and distal delivery as IFT80 varies at
fixed tetramer and IFT172. With no IFT80 the tetramer waits and only
the matched-set route completes. IFT38 limits both routes upstream.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ift38 import PeripheralAssembly, core
from runs.contributions.l08_iftb import b2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OrderedCompletion(PeripheralAssembly):
    source = (
        "PMID 26980730 and Taschner et al. 2016, qualitative order "
        "and contacts. No affinity was taken from either. Borrow the "
        "l01_ift38 unit association of 1/(U T) at each step, one of "
        "each input per product, stable over the pulse. IFT80 before "
        "IFT172 is assumed. The reverse order is not excluded."
    )


ift80, ift172, with80 = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_ift80", "free_ift172", "ift57_38_54_20_80",
))
parts: tuple[Component, ...] = (
    OrderedCompletion(b1=core, b2=ift80, ready=with80).named("l12_ift38_ift80_capture"),
    OrderedCompletion(b1=with80, b2=ift172, ready=b2).named("l12_ift80_ift172_completion"),
)
# The intermediate holds one of IFT57, 38, 54, 20 and 80. B2 from this
# route holds all six, as on the matched-set route.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
