"""Q02388 COL7A1. Transglutaminase 2 fixes collagen VII at its
laminin-332 anchor.

The COL7A1 stocks, processing and partners already exist: BMP1
maturation in l02_col7a1, and reversible contacts of the mature dimer
with laminin-332, collagen IV and integrin alpha2beta1. Those are
physical interactions with a residence time. The missing step is a
covalent one. Raghunath et al., J Clin Invest 1996 (human skin and
keratinocyte grafts) show that anchoring fibrils are a target of
tissue transglutaminase and that collagen VII carries its isopeptide
crosslinks at the dermal-epidermal junction. No new COL7A1 stock or
supply is declared.

Step added: active pericellular TGM2 of l10_tgm2 converts one
laminin-332:collagen VII anchor of l02_laminin332 into a crosslinked
anchor that no longer detaches, releasing one ammonium to the pool
shared with fibronectin and elastin crosslinking. Consequence seen
elsewhere: fewer mature dimers return to collagen IV bridging and
integrin contacts, and fewer laminin trimers return to the secreted
pool. At equal collagen VII and laminin input vary active TGM2 and
compare free mature dimers and collagen IV bridges. A crosslinked
unit still counts one laminin trimer and one dimer, six COL7A1
chains.

Assumed: one bond per anchored unit, with the acceptor partner
unresolved. The elastin and fibronectin TG2 flux scale of 0.25/(U T),
permissive calcium, no reversal and no integrin access to the linked
unit during the pulse. The structural tensile role (HDA annotations)
is not quantified. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_laminin332 import anchored
from runs.contributions.l05_eln_link import ElastinRetention
from runs.contributions.l10_tgm2 import active, ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AnchorCrosslink(ElastinRetention):
    source = (
        "Raghunath et al. 1996. Borrow the TG2 bond flux used for "
        "elastin, first order in the preassociated anchor. Enzyme "
        "read and retained, one ammonium per bond."
    )


linked = cell.stock(cytosol, "extracellular_laminin332_collagen_vii_isopeptide", U)
parts: tuple[Component, ...] = (
    AnchorCrosslink(enzyme=active, pair=anchored, linked=linked,
                    ammonium=ammonium).named("l05_collagen_vii_anchor_crosslink"),
)
start: dict[Stock, Quantity] = {linked: 0 * U}
