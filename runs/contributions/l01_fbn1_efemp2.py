"""P35555 fibrillin-1 and O95967 EFEMP2 (fibulin-4). The step behind
the reported negative effect is competition for one contact: a
fibulin-4 bound to a soluble mature fibrillin-1 chain is not available
for its other partners, so what changes downstream is elastic fiber
assembly, above all the LOX bridging onto FBLN5:tropoelastin of
l01_fbln5_efemp2, and the restin, collagen IV, EMILIN1 and LTBP4
contacts of l02_restin, l01_emilin_efemp2, l02_efemp2 and l02_ltbp4l.
The mature chain is withheld in turn from LTBP1, ADAMTS10, ADAMTSL4
and ADAMTSL6 (l06_ltbp1, l12_adamts10, l06_adamtsl4, l01_thsd4).

PMID 19570982 reports the fibrillin-1 and fibulin-4 interaction.
Demonstrated: the contact. Assumed: 1:1 binding and the rates, which
are the FibulinContact values of l02_restin unchanged, so fibrillin-1
joins the restin and collagen IV contacts on equal terms and the split
follows their amounts. That file's convention, a single accessible
contact per EFEMP2 with simultaneous binding omitted, is what makes
this a competition; it is its assumption, carried here.

Not modeled: any effect of bound fibulin-4 on fibrillin-1 microfibril
deposition itself, which the accessory-protein files handle for their
own partners and which this record does not measure. That is an
unknown and not a zero.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_restin import FibulinContact, free
from runs.contributions.l05_fbn1 import mature
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FibrillinSequestration(FibulinContact):
    source = (
        "PMID 19570982 gives the contact, no affinity taken. The "
        "l02_restin FibulinContact rates unchanged, so this contact "
        "competes with restin and collagen IV at their own scale."
    )


# Owned here: the fibrillin-1:fibulin-4 contact. Free EFEMP2 keeps its
# owner and its one policy (DecorinAccess in l02_restin), and the
# soluble mature fibrillin-1 chain keeps its owner, l05_fbn1, and its
# one policy (soluble_mature_fbn1_access in l06_ltbp1). The contact has
# one route out, release.
bound = cell.stock(cytosol, "mature_fbn1_efemp2", U)
parts: tuple[Component, ...] = (
    FibrillinSequestration(core=free, partner=mature, bound=bound).named("l01_fbn1_efemp2_contact"),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
