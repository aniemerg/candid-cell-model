"""OPR-Q07157-Q6T4R5. Junctional ZO-1 holds NHS-A, taking it from its
WAVE homology route.

PMID 19447104 (Sharma et al. 2009, Exp Cell Res; MDCK cells, mouse
development): of the two NHS isoforms, NHS-A associates with the cell
membrane when intercellular contacts are present and
immunoprecipitates with the tight junction protein ZO-1, while NHS-1A
stays cytoplasmic; in epithelium and vascular endothelium the protein
sits at the membrane and colocalizes with ZO-1. That contact-dependent
membrane association is the step behind the signed edge: ZO-1 at a
junction retains NHS-A there.

Coded here: junction-docked ZO-1 of l02_tjp1, the form that has taken
a junction site, holds one apical NHS of l01_nhs_whd. l01_nhs_whd is
explicit that its NHS is isoform 1 at the apical membrane and
junctions, which is the isoform this record concerns.

What changes downstream: NHS competes with nascent WASF1 for free
Brick1 and WAVE-available ABI1 in l01_brk1, so NHS held by ZO-1
releases those partners, more WAVE1 sets complete, and more Arp2/3 is
recruited. A ZO-1 holding NHS is meanwhile not free to link actin at
the junction, so one occupied ACTB equivalent is released there. Both
pools gained a second consumer, so each gets its one policy in its
owner's file.

Assumed: one NHS per docked ZO-1, 1/(U T) encounter and 2 T residence,
the scales both owners use, and that only the junction-docked ZO-1
binds, since the paper ties the association to intercellular contacts.
No affinity was reported, and no activity is assigned to the held
pair. The cataract and dental phenotypes of NHS mutations are human
genetics and are not modelled.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_nhs_whd import nhs
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_tjp1 import docked
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class JunctionalHold(SkaPairing):
    source = (
        "PMID 19447104 coimmunoprecipitation and colocalization with "
        "ZO-1 at contacts. Assume one NHS-A per docked ZO-1, 1/(U T) "
        "encounter and 2 T residence, the l01_ska2 values both owners "
        "borrow. No affinity reported."
    )


held = cell.stock(cytosol, "tjp1_docked_nhs", U)
parts: tuple[Component, ...] = (
    Access(pool=held).named("l02_tjp1_nhs_access"),
    JunctionalHold(first=docked, second=nhs, pair=held).named("l02_tjp1_nhs_hold"),
)
# Held counts one junction site with its ZO-1 and one NHS. Vary NHS at
# matched junction sites and compare completed WAVE1 sets with the
# actin links ZO-1 makes.
start: dict[Stock, Quantity] = {held: 0 * U}
