"""R-HSA-1482828, PE hydrolyzed to 2-acyl LPE. This is the sn-1 branch,
so the product keeps the sn-2 chain, unlike the sn-2 reactions that make
1-acyl LPE. l10_abhd3 already runs that sn-1 chemistry on a medium-chain
ER PC cohort and makes free myristate with it; this adds its PE
substrate, on the inner leaflet that the flippases fill.

What limits the step: accessible ABHD3, now shared with the ER PC
cohort of l10_abhd3, and the medium-chain share of inner-leaflet PE,
which ATP11A (l11_atp11a) and ATP11C (l08_atp11c) deliver from the
outer leaflet. Surface secreted PLA2 (l06_spla2_pe) removes outer PE
before it can be flipped, so the two now compete through that pool.
How the product is used next: the released myristate joins the free C14
pool of l10_abhd3, taken up by the oxidation comparison of l10_decanal,
the FASN C14 balance (l05_fasn_c14) and LAMTOR1 myristoylation
(l06_lamtor1); 2-acyl LPE accumulates, since this cell has no sn-1
re-acylation or LPE transporter yet, which is left open, not set to zero.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter
from runs.contributions.l10_abhd3 import MyristoylCleavage, active, myristate
from runs.contributions.l11_atp11a import inner_pe
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PeMyristoylCleavage(MyristoylCleavage):
    source = (
        "R-HSA-1482828 with PMID 20705608 (Long 2011), which annotates "
        "ABHD3 as a regulator of medium-chain phospholipids in human "
        "cells, as recalled and not re-read here: the reported "
        "substrates are medium-chain species, with no rate usable "
        "here. Borrowed unchanged from l10_abhd3: 0.5/(U T), a 2 T "
        "mean wait at unit active enzyme, one lysophospholipid and one "
        "free acid per cleavage, with water and protons implicit. "
        "Assumed: a 0.1 medium-chain share of inner-leaflet PE against "
        "the fully eligible PC cohort of that module, and the same C14 "
        "sn-1 chain, so the acid joins the existing myristate pool. "
        "That share is the replaceable part. No activity ratio between "
        "the PC and PE substrates is inferred; here they differ only "
        "by eligibility."
    )
    eligibility = parameter(0.1, within=(0, 1))


# Owned here: 2-acyl LPE. Accessible ABHD3 and free myristate keep their
# owner (l10_abhd3); inner PE keeps l11_atp11a. ABHD3 is the catalyst in
# both reactions and is retained, so it needs no policy; inner PE is
# spent here alone, and both flippases only fill it.
product = cell.stock(cytosol, "inner_2_acyl_lpe", U)
parts: tuple[Component, ...] = (
    PeMyristoylCleavage(active=active, pc=inner_pe, lyso=product,
                        acid=myristate).named("l06_abhd3_pe_cleavage"),
)
start: dict[Stock, Quantity] = {product: 0 * U}
