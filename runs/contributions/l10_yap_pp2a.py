"""Adhesion-anchored PP2A-B55alpha removes the Ser127 phosphate of YAP1.

Reactome R-HSA-9865226, endothelial cell on fibronectin under
disturbed flow. PMID 31408443: fibronectin-bound integrin alpha5
recruits PDE4D5, the B55alpha regulatory subunit brings PP2A to
PDE4D5, the complex sits at adhesions and is stabilized there, and
Yap is dephosphorylated and activated through this pathway. Reactome
calls the link from integrin to PP2A uncharacterized and also cites
PMID 34055807. Phosphoserine-127 keeps YAP1 in the cytosol.

Enzyme and form. The phosphatase is the PP2A A, C and B55alpha
trimer, the soluble pool of l04_phax, once it is held on a
fibronectin-engaged alpha5beta1 and PDE4D5 anchor. Its substrate is
the LATS1-marked YAP1 of l06_map4k3, which had no way back.

What distinguishes the changed form. Unmarked YAP1 returns to the
mobile pool that PDLIM7 and TJP2 carry into the nucleus toward
TEAD1, and that AMOTL1 and the ubiquitin routes also draw on. The
anchor takes trimer from the soluble pool, so AKT1 Thr308 reset,
PHAX recovery and the PABIR1 and ENSA holds see less of it.

Integrin alpha5beta1 and PDE4D5 have no stocks. Add the anchor as
one optional supplied cohort, absent by default, standing for one
fibronectin-engaged integrin with one PDE4D5. With active LATS1 and
YAP1 present, supply 0.5 U anchor and compare marked YAP1, nuclear
YAP1 and free soluble trimer. YAP1 is marked or mobile and the
trimer is soluble, inhibited or anchored. One phosphate per YAP1.
Implemented from the equations. No run has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_pdlim7 import yap
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l04_phax import pp2a
from runs.contributions.l06_map4k3 import retained
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdhesionAnchoring(SkaPairing):
    source = (
        "PMID 31408443 for membership and for B55alpha as the recruiting "
        "subunit. No affinity is given. Assume one trimer per anchor, "
        "1/(U T) capture and 0.5/T escape. Anchored trimer is outside "
        "the soluble pool loss of l04_phax, which carries the reported "
        "stabilization in direction only. Annexin A2 and the Ser651 "
        "state of PDE4D5 are not resolved."
    )


class Ser127Removal(Component):
    source = (
        "R-HSA-9865226, PMID 31408443. First order in anchored trimer "
        "and marked YAP1. Borrow 1/(U T), the B55alpha hazard used for "
        "AKT1 in l10_b55_akt. The phosphatase is read and retained. "
        "14-3-3 protection of the mark is not resolved. Whether the "
        "soluble trimer also acts on YAP1 is unknown, not zero, and is "
        "left out. Water buffered."
    )
    phosphatase: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    restored: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    clear = cycle(rate=activity * phosphatase * marked,
                  per_cycle=[move(1, marked, restored), form(1, phosphate)],
                  publish_extent=True)


anchor = cell.stock(cytosol, "adhesion_fibronectin_itga5_itgb1_pde4d5", U)
anchored = cell.stock(cytosol, "adhesion_pde4d5_pp2a_b55", U)
# The soluble trimer keeps its sharing policy in l09_pabir1. Marked
# YAP1, the anchor and the anchored trimer each have one spender.
parts: tuple[Component, ...] = (
    AdhesionAnchoring(first=anchor, second=pp2a, pair=anchored).named("l10_pde4d5_pp2a_b55_anchoring"),
    Ser127Removal(phosphatase=anchored, marked=retained, restored=yap,
                  phosphate=phosphate_c).named("l10_yap1_s127_removal"),
)
start: dict[Stock, Quantity] = {anchor: 0 * U, anchored: 0 * U}
