"""ER TMED5 sets how fast WLS-bound WNT ligands can enter COPII carriers.

Lower ER TMED5 from its 1 U balance and compare WLS-bound WNT3A, WNT1,
WNT16 and WNT2 held in the ER, their Golgi arrivals and secreted
ligand, and the ER WLS and COPII capacity left to other clients. At
1 U the ceiling equals COPII demand at full free coat, so the routes
run as before. TMED5 is read and not consumed. Implemented, not
exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions import l01_wnt1_export as one, l03_porcn as three, l11_wnt16_wnt2_export as late
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class WntExitReceptor(Component):
    source = (
        "R-HSA-3247837 with Q9Y3A6 TMED5 as positive regulator of WNT "
        "transport from the ER. Event references PMID 21886182, "
        "PMID 22094269, PMID 19566487 and PMID 11031247. The two "
        "EMBO Rep 2011 RNAi studies, Port et al. and Buechling et al., "
        "found p24 proteins including the fly TMED5 homolog needed for "
        "Wingless to leave the ER. Borrow the direction for the human "
        "ligands already routed here. Follow the l11_mppe1 treatment "
        "of p24 sorting as a transient encounter with rapid receptor "
        "reuse, 0.1/T residual access and 0.8/(U T) per receptor unit, "
        "assumed, matching the 0.9/(U T) COPII capture at 1 U free "
        "coat. WNT10A and WNT11 of the event have no route yet. "
        "PMID 35579278 EV2 Table 3 row 10298 estimates 1.41e6 TMED5 "
        "copies per hepatocyte, whole cell, not mapped to U."
    )
    substrate: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    basal = parameter(0.1 / T, nonnegative=True)
    recognition = parameter(0.8 / (U * T), nonnegative=True)
    access = share(substrate, capacity=(basal + recognition * receptor) * substrate,
                   grant=proportional)


tmed5 = cell.stock(cytosol, "er_tmed5", U)
parts: tuple[Component, ...] = (
    *(WntExitReceptor(substrate=ready, receptor=tmed5).named("l11b_tmed5_" + label + "_exit")
      for label, ready in (("wnt3a", three.ready), ("wnt1", one.ready),
                           ("wnt16", late.ready_wnt16), ("wnt2", late.ready_wnt2))),
    synthesis(tmed5, 0.05 * U / T, source="Assumed effective supply balancing loss at 1 U ER TMED5."),
    degradation(tmed5, 0.05 / T, source="Assume a 20 T lifetime as for other ER residents here."),
)
start: dict[Stock, Quantity] = {tmed5: 1 * U}
