"""R-HSA-174164. The inhibitory mark on the pair l05_cak_ccna2_cdk2
just made, from the WEE1 and CDC25A pair that already run this cycle
on the other CDK2 complex.

l05_cdc25a resolves CDK2 Tyr15 for cyclin E1:CDK2: nuclear WEE1 marks
it with one ATP and CDC25A takes the phosphate off again, returning
the intact pair. l06_wee1 does the same on cyclin B1:CDK1 with CDC25C.
l05_cak_ccna2_cdk2 has now given this cell the cyclin A2:CDK2 pair the
event names, and this file puts it under the same control, reusing
that component rather than writing a second version of the chemistry.
The event's references are PMID 11585773 and PMID 1396589, and it
names WEE1 as the catalyst.

Enzyme and form: nuclear WEE1, read and retained, marking Tyr15 of
the CAK-activated cyclin A2:CDK2; nuclear CDC25A, also read and
retained, removing it. What distinguishes the changed form: the
marked complex is held inactive, so S-phase cyclin A2:CDK2 is
switched off and on by the balance of the two enzymes rather than by
its own supply, and one ATP is spent for each pass round that cycle.

Which partners become limiting: WEE1, now wanted by three complexes,
cyclin B1:CDK1 in l06_wee1, cyclin E1:CDK2 in l05_cdc25a and this
one; and CDC25A, now wanted by two. So a cell that marks one complex
has less of either enzyme for the others, which is the connection
this adds, on top of the CAK competition the pair already brought.

Absorbed or unresolved: only Tyr15 is resolved, as l05_cdc25a
resolves it, with no Thr14 mark and no MYT1; the marked form is given
no partial activity, a limiting case; and the active pair still has
no substrate of its own in this cell, so what the switch gates is the
amount of active kinase rather than a measured output. CDC25A acting
on this complex is assumed by analogy with its cyclin E1:CDK2 action
rather than shown; the event names only WEE1, and without a
phosphatase the mark would be permanent, which would be a worse
account. Rates are inherited unchanged from l05_cdc25a, which borrows
the l06_wee1 unit hazards and converts nothing from an assay. The
whole route needs both the optional WEE1 pulse and the optional
cyclin A2:CDK2 cohort, so the resting cell is unchanged. Illustrative,
not a prediction.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_cak_ccna2_cdk2 import active as pair
from runs.contributions.l05_cdc25a import G1Reset, active as cdc25a
from runs.contributions.l06_wee1 import active as wee1, adp_c, atp_c, phosphate_c
from runs.nuclear_inventory import cell, nucleus


class SPhaseReset(G1Reset):
    source = (
        "Reactome R-HSA-174164 with P30291 for the mark. Inherits the "
        "l05_cdc25a treatment of CDK2 Tyr15 unchanged, which borrows "
        "the l06_wee1 unit hazards: 1/(U² T) marking at unit WEE1 and "
        "ATP, 1/(U T) removal at unit phosphatase, one ATP spent and "
        "one phosphate returned per pass, water and protons buffered. "
        "CDC25A action on this complex is assumed by analogy with the "
        "cyclin E1 pair."
    )


inhibited = cell.stock(nucleus, "ccna2_cdk2_py15", U)
parts: tuple[Component, ...] = (
    SPhaseReset(active=cdc25a, inhibited=inhibited, wee1=wee1, pair=pair, atp=atp_c,
                adp=adp_c, pi=phosphate_c).named("l05_ccna2_cdk2_y15_switch"),
    # The active pair is drawn only by this marking and the marked form
    # only by its removal, so neither needs a policy; WEE1, CDC25A, ATP
    # and phosphate keep their owners'.
)
start: dict[Stock, Quantity] = {inhibited: 0 * U}
