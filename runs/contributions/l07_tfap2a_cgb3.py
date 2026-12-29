"""An AP-2alpha dimer on the CGB promoter supplies the hCG beta chain.

R-HSA-8864426. PMID 9182571 (JEG-3 trophoblast and AP-2-deficient
Hep-G2 cells, footprinting, supershift and cotransfection) found
AP-2 on several regions of the CG beta promoter, among them FP2 at
-311 to -279 and FP4B near -221 to -200. Site mutations lowered
basal and cAMP-stimulated activity in JEG-3. Cotransfected AP-2
raised the beta promoter 10 to 20-fold in Hep-G2, against 3 to
6-fold for alpha. Loss of FP4B removed over 80 percent of that
and loss of FP2 under 50 percent. PMID 10648798 (JEG-3) adds
AP-2gamma. The folds are reporter ratios in another cell and set
no rate here.

The ER beta chain of l02_cgb3 had no source. Use the AP-2alpha
homodimer of l07_tfap2a on one effective CGB element standing for
FP4B, with FP2 folded in. TFAP2C is not in the cell. Take CGB to
be CGB3. CGB7 is not assigned. Output has the same weight per
occupied element as the AP-2 element of CGA in l07_tfap2a_cga, so
the measured difference between the two promoters is not imposed.
One chain per completed translation on shared ribosomes enters the
ER pool, with SEC61 entry absorbed.

Conditional on a trophoblast-like nucleus, as for CGA, so elements
start at zero. Supply 0.001 U with AP-2alpha. Follow free ER beta,
its pairing with the alpha chain against LH and FSH beta, COPII
load and secreted type 2 hCG reaching LHCGR. The dimer held here
is lost to the CGA, CDH1, TGFA, ESR1, VEGFA and ERBB2 footprints.
Count two AP-2alpha per occupied element. Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l02_cgb3 as target, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_tfap2a import dimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Ap2CgbElement(PromoterBinding):
    source = "PMID 9182571. One dimer per effective element. Borrow open-dependent 1/(U T) capture and 2 T residence."


class Ap2CgbOutput(MNTTemplate):
    source = "PMID 9182571 for direction. Borrow the completion share per occupied element used for CGA."


vacant, bound = sites = tuple(cell.stock(nucleus, key, U) for key in (
    "cgb3_ap2_element_vacant", "cgb3_tfap2a_dimer",
))
message, inactive, engaged = cytosolic = tuple(
    cell.stock(cytosol, "cgb3_" + key, U) for key in ("mrna", "inactive_mrna", "ribosomes")
)
# The dimer keeps its one policy in l07_tfap2a. The ER beta chain is drawn
# only by pairing. Both element states are drawn by one component.
parts: tuple[Component, ...] = (
    Ap2CgbElement(free=dimer, vacant=vacant, bound=bound, opened=ac.opened,
                  closed=ac.closed).named("l07_cgb3_ap2_binding"),
    Ap2CgbOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                 available=bound, message=message).named("l07_cgb3_ap2_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07_cgb3_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=target.states[0]).named("l07_translate_cgb3"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*sites, *cytosolic)}
