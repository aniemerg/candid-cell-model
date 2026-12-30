"""R-HSA-5617668 and R-HSA-5617661, doi:10.1038/387191a0.
Apply the mouse hindbrain regulatory model to a conditional human
reporter cohort. Assume one MAFB:JUN pair plus one EGR2 per effective
enhancer opportunity. Other inputs permissive. Model only this
regional route and small reporter weights as in HOXB2. Assume
accessible nuclear c-Jun is dimerization competent.

Compare equal MAFB and EGR2 at different accessible JUN supply for
RNF187 capture and HOXB3 translation. Count one JUN in each pair
and occupied enhancer. TAP and ribosomes return after delivery and
completion. Assume rapid import of the product.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_hoxb2 as b2, translation as tr
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_rnf187 import client as jun
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Hoxb3Binding(b2.Hoxb2Binding):
    source = "Assume HOXB2-like unit capture and 2 T residence for co-occupancy."


class Hoxb3Template(b2.Hoxb2Template):
    source = "Match HOXB2 reporter scale with productive occupancy only."


mafb, egr2, pair, site, bound, nuclear, loaded, protein = (
    cell.stock(nucleus, name, U) for name in (
        "available_mafb", "available_egr2", "mafb_jun", "hoxb3_enhancer",
        "hoxb3_mafb_jun_egr2", "hoxb3_nuclear_message", "tap_hoxb3", "available_hoxb3",
    )
)
message, inactive, engaged = (
    cell.stock(cytosol, name, U) for name in ("hoxb3_message", "hoxb3_inactive", "hoxb3_ribosomes")
)
parts: tuple[Component, ...] = (
    Access(pool=pair).named("mafb_jun_access"),
    # Enhancer elements are now drawn on by two demands: occupancy here and
    # PRC2 re-silencing in l04b_hoxb3_chromatin. Share them proportionally.
    Access(pool=site).named("hoxb3_enhancer_access"),
    CapPartner(cap=mafb, partner=jun, occupied=pair, association=1 / (U * T)).named("mafb_jun_pair"),
    Hoxb3Binding(pair=pair, factor=egr2, site=site, bound=bound),
    Hoxb3Template(productive=b2.reporter.ac.productive, actb=b2.reporter.tx.actb_available,
                  aldh2=b2.reporter.tx.aldh2_available, available=bound, message=nuclear),
    b2.export.HostDelivery(nuclear=nuclear, receptor=b2.export.tap.pair, loaded=loaded,
                           message=message).named("hoxb3_export"),
    tr.MessageDecay(message=message, inactive=inactive).named("hoxb3_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein).named("translate_hoxb3"),
    degradation(protein, 0.05 / T, source="Borrow 20 T HOXB2 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (
    mafb, egr2, pair, site, bound, nuclear, loaded, protein, message, inactive, engaged,
)}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=mafb).named("bl_l04_hoxb3_mafb_access"),
)
