"""UPB-O60504-Q9C0H9. Vinexin SH3-3 holds p140Cap, keeping each from
the route the other serves.

PMID 18662323 (Ito et al. 2008, J Neurochem; COS7 cells and rat
brain): screening for p140Cap-binding proteins identified vinexin,
whose third SH3 domain interacts with the C-terminal proline-rich
motif of p140Cap, with immunocomplexes confirmed in both systems. The
other two records are p140Cap's own: PMID 14657239 describes it as a
p130Cas-associated protein and PMID 17525734 is the CSK work that
l05_srcin1 implements.

Coded here: one available SRCIN1 of l05_srcin1 and one vinexin alpha
of l01_sorbs3 form a 1:1 complex. A held vinexin cannot retain the
paxillin-vinculin-actin tether, and a held p140Cap cannot recruit CSK
to close adhesion FAK/SRC, so each protein's supply lowers the other
route. The vinexin pool now has an allocation policy, added with its
owner.

What is not claimed: this paper measured no consequence of the
contact. The domain mapping is the evidence, and the sequestration
above is this cell's reading of a 1:1 complex between two proteins
whose activities it already counts, not a reported result. The
neuronal roles the authors suggest, neurotransmitter release and
synapse formation, are not modelled, nor are the synaptophysin and
SNAP-25 contacts. Vinexin uses two SH3 domains for vinculin in
l01_sorbs3 and the third for p140Cap here, so whether one vinexin
could hold both at once is unresolved; this treats the molecule as
taken. No affinity was reported, so the rates are borrowed. Both
inputs are absent by default.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l01_sorbs3 import adapter
from runs.contributions.l05_srcin1 import srcin1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class VinexinSh3Hold(SkaPairing):
    source = (
        "PMID 18662323 SH3-3 to proline-rich motif binding. Assume one "
        "p140Cap per vinexin alpha, 1/(U T) encounter and 2 T residence, "
        "the l01_ska2 values this cell borrows for adaptor contacts. "
        "No affinity reported."
    )


held = cell.stock(cytosol, "sorbs3_alpha_srcin1", U)
parts: tuple[Component, ...] = (
    VinexinSh3Hold(first=adapter, second=srcin1, pair=held).named("l02_sorbs3_srcin1_hold"),
)
# Held counts one vinexin alpha and one SRCIN1. Vary either at matched
# tether and CSK and compare retained tethers with closed FAK/SRC.
start: dict[Stock, Quantity] = {held: 0 * U}
