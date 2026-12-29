"""OPR-Q9NRI5-Q9GZM8. Centrosome-docked DISC1 holds NDEL1 there,
which is what l01_disc1_pcnt left unresolved.

PMID 14962739 (Brandon et al. 2004, Mol Cell Neurosci) and PMID
17202468 report DISC1 binding NUDEL/NDEL1 and DISC1-dependent
localization of NDEL1 at the centrosome; PMID 20880836 is a later
report in the same system. That is the step behind the signed edge.
l01_disc1_pcnt docks DISC1 on a pericentrin site and says plainly
that its dynein, NDEL1 and LIS1 partners are folded into its
retention step and not resolved; this resolves the NDEL1 one.

Coded here: one pericentrin-docked DISC1 holds one dual-marked
cytosolic NDEL1 of l01_ndel1. Both pools carry their own allocation
policies with their owners.

What changes for NDEL1's partners: the dual-marked pool is what
retains the LIS1 dimer in l01_ndel1, feeding dynein loading and PAF
hydrolase assembly, and what keeps katanin p60 in the cytoplasm in
l12b_ndel1_katna1. NDEL1 held at the centrosome is withdrawn from
both, so less LIS1 is retained and more p60 partitions to the
nucleus, where that module has it do nothing. A DISC1 holding NDEL1
is also not free to anchor a polymer end on its pericentrin site.

Assumed: one NDEL1 per docked DISC1, 1/(U T) encounter and 2 T
residence, the scales both owners use. The records name no
phosphorylation state for the NDEL1 that DISC1 binds; this cell
carries NDEL1 only in marked forms, so the dual-marked one is used
and that choice is a reading, not a result. No dynein or LIS1 is
counted in the pair, since the record places NDEL1 there and leaves
the rest open. Neuronal migration and the psychiatric genetics
behind DISC1 are not modelled. Both inputs are conditional.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_disc1_pcnt import docked
from runs.contributions.l01_ndel1 import marked
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CentrosomalHold(SkaPairing):
    source = (
        "PMIDs 14962739 and 17202468, DISC1 binding NDEL1 and keeping "
        "it at the centrosome. Assume one NDEL1 per docked DISC1, "
        "1/(U T) encounter and 2 T residence, the l01_ska2 values both "
        "owners borrow. No affinity reported."
    )


held = cell.stock(cytosol, "pcnt_disc1_ndel1", U)
parts: tuple[Component, ...] = (
    Access(pool=held).named("l02_disc1_ndel1_access"),
    CentrosomalHold(first=docked, second=marked, pair=held).named("l02_disc1_ndel1_hold"),
)
# Held counts one pericentrin site, one DISC1 and one dual-marked
# NDEL1. Vary DISC1 at matched NDEL1 and compare retained LIS1,
# nuclear katanin p60 and anchored polymer ends.
start: dict[Stock, Quantity] = {held: 0 * U}
