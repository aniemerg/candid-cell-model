"""HEY1 holds nuclear RUNX2 away from its osteoblast partners.

Reactome R-HSA-9008177 (nucleoplasm): RUNX2 binds HEY1, HEY2 or HES1.
Garg et al. 2005 (Nature 437:270, PMID 16025100): the Notch1-induced
hairy-related repressors (Hrt, the HEY family) physically interacted
with Runx2 and repressed Runx2 transcriptional activity independent
of histone deacetylase activity. The abstract gives the direction
only: no affinity, stoichiometry or fold change.

Model. One HEY1 unit takes one free nuclear RUNX2 unit into a held
pair and both return on release. The pair has no promoter contact and
no enzyme, in line with the deacetylase-independent repression.

Reused stocks, no new supply. Free HEY1 is the translated pool of
l04_hey1_kdr, made from the nuclear HEY1 RNA whose promoter NFI,
ATXN1 and RBPJ set in l04_nfix. Nuclear RUNX2 is the pool of
l09_runx2_skp2, which SP7 pairing (l05_sp7, then the UCMA site) and
the SCF-SKP2 dock already draw. Both owners carry the one sharing
policy for their pool, so this module adds none.

What limits. With a quiet HEY1 promoter the free HEY1 pool is the
limiting partner and the hold is small. When Notch-side inputs raise
HEY1, free RUNX2 becomes limiting: RUNX2:SP7 pairing and its UCMA
output fall first, and SKP2 tagging of RUNX2 sees less client. Each
held pair also withdraws one HEY1 from the Sp1-occupied KDR sites.
Held RUNX2 is out of reach of SKP2 and held HEY1 is exempt from its
free-pool loss for the residence, so a large hold lengthens both
lifetimes. Sum nuclear RUNX2 + runx2_hey1 (plus the SP7 pair and the
dock states) for total RUNX2.

Assumed. A 1:1 pair, the 1/(U T) encounter and 2 T residence used
for other nuclear contacts. HEY2 and HES1 have no protein stock in
the cell and are left out, not set to zero: the same hold would apply
to each. The pair is not retired as a unit. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l04_hey1_kdr import hey1
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l09_runx2_skp2 import nuclear as runx2
from runs.nuclear_inventory import cell, nucleus


class Runx2Hold(NucleosomeContact):
    source = (
        "R-HSA-9008177; PMID 16025100: Hrt (HEY) repressors bind Runx2 "
        "and repress its activity without deacetylase activity. Assume "
        "a 1:1 pair, 1/(U T) encounter and 2 T residence, as for other "
        "nuclear contacts. No measured affinity."
    )


held = cell.stock(nucleus, "runx2_hey1", U)
parts: tuple[Component, ...] = (
    Runx2Hold(reader=hey1, free=runx2, bound=held).named("l04_runx2_hey1_hold"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
