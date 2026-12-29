"""R-HSA-182594. The INK4 family has a second member in this cell, and
its protein was being made and thrown away.

l07_znf217_p15 transcribes CDKN2B, translates p15INK4b and has one
p15 hold one CDK4 released from CDC37, citing PMID 9111314 for the
association and the reduced cyclin D1 capture that follows.
l06_mir24 does the other half of the family: it translates p16INK4a
under miR-24 control and then only lets the protein decay, since
nothing in the cell binds it. This file gives it its partner.

The event's references are the founding INK4 papers: PMID 8259215
(Serrano et al., the p16 inhibitor of CDK4), PMID 8001816, PMID
8078588 and PMID 7859739. The event is the association of INK4
family proteins with CDK4 and CDK6, so p16 belongs in it on the same
footing as p15.

Which free partner becomes limiting: the CDK4 that CDC37 and HSP90
have just released, now contested by two inhibitors and by cyclin D1
assembly. Which competing reaction sees it: cyclin D1-CDK4 assembly
after CDC37 release, and therefore the active cyclin D1-CDK4 of
l05_ubtf and the cyclin D3-CDK4 of l06_celf1 that the G1 work of this
cell depends on. The two inhibitors also now compete with each other,
so the TGF-beta and SMAD2 control of CDKN2B in l07_znf217_p15 and the
miR-24 control of CDKN2A in l06_mir24 both reach the same CDK4 pool
and can be compared: raise miR-24 and p16 falls, freeing CDK4 that
p15 or cyclin D1 then takes.

Absorbed or unresolved: CDK6 is not resolved in this cell, so only
CDK4 is bound, as l07_znf217_p15 also notes; p18INK4c and p19INK4d
are not added. One p16 holds one CDK4, matching that file's p15
convention, and the binding and release are its borrowed 1/(U T) and
2 T, from the structural-competition class of l07_esbaf45, with no
affinity taken from the 1993 and 1994 work; the two inhibitors are
therefore equally good binders here, which is a placeholder, not a
result. Whether the inhibitor displaces cyclin D from an assembled
complex or only competes for the free kinase is not resolved: only
the free, CDC37-released kinase is taken, which is the same reading
l07_znf217_p15 makes. The bound form is inert and is not given a
degradation route of its own. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_cdc37 import released
from runs.contributions.l06_mir24 import protein
from runs.contributions.l07_znf217_p15 import InkCapture
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class InkFourACapture(InkCapture):
    source = (
        "PMID 8259215 and the other founding INK4 reports named by "
        "R-HSA-182594. Inherits the l07_znf217_p15 convention for the "
        "family: one inhibitor per CDK4, 1/(U T) encounter and a 2 T "
        "reversible dwell, matching cyclin D1 capture, with no "
        "affinity taken."
    )


held = cell.stock(cytosol, "p16ink4a_cdk4", U)
parts: tuple[Component, ...] = (
    InkFourACapture(scaffold=released, partner=protein, assembled=held).named("l05_p16_cdk4_capture"),
    # p16 is now drawn by this capture as well as by its decay in
    # l06_mir24, so it gets its one policy here. The released CDK4 keeps
    # the policy of its owner, and the complex has one draw, its release.
    Access(pool=protein).named("l05_p16ink4a_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
