"""R-HSA-8938231. RUNX1 pairs with CREBBP in the nucleoplasm.

Oakford 2010 (PMID 20439113) reports that RUNX1 cooperates with
the histone acetyltransferase CBP to regulate GM-CSF at two
levels: it sets up a competent chromatin environment at the
promoter before activation and takes part in activation on immune
stimuli. RUNX1-ETO cannot associate with CBP and cannot
transactivate that promoter. No affinity, stoichiometry or rate is
given.

Model the association the event names and nothing past it. One
free nuclear RUNX1 of l05_runx1_notch4 and one CREBBP of
runs.acetylation form a reversible pair. CBF beta has no stock and
is assumed permissive, as in the existing RUNX1 modules.

RUNX1 is the partner that limits: it is absent until its message
is supplied, while CREBBP stands at 1 U. A RUNX1 pulse therefore
moves into pairs until CREBBP or the 2 T residence holds it. Two
existing sets of reactions see that. Paired RUNX1 is withheld from
the NOTCH4 cohort and the SERPINB13 promoter, so both are less
repressed, and from its 10 T free loss. Paired CREBBP is withheld
from the global H3 writer, K18 writing, the CITED4 pair and the
other CREBBP contacts.

Treating paired CREBBP as fully withdrawn from those is an upper
bound. The promoter step that follows (R-HSA-8938251, GM-CSF) is
not built: GM-CSF and its receptor have no stock, so local
acetylation and output there are unknown, not zero. The pair
gives no acetyl transfer here.

Conditional on RUNX1 expression. At matched RUNX1 message compare
NOTCH4 and SERPINB13 occupancy and acetylated H3 with CREBBP at 1 U
and near zero. Count one RUNX1 and one CREBBP per pair. Implemented
and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.acetylation import crebbp
from runs.contributions.l05_runx1_notch4 import factor as runx1
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.nuclear_inventory import cell, nucleus


class RunxCoactivatorPair(NucleosomeContact):
    source = (
        "PMID 20439113 for the association. One RUNX1 per CREBBP. Borrow "
        "the 1/(U T) capture and 2 T residence that l04_cited4 uses for "
        "CITED4 with CBP. CBF beta assumed permissive."
    )


pair = cell.stock(nucleus, "runx1_crebbp", U)
# Free RUNX1 and CREBBP each have one policy with their owners
# (l05_runx1_notch4, l07_k18). The pair is drawn only by its release.
parts: tuple[Component, ...] = (
    RunxCoactivatorPair(reader=crebbp, free=runx1, bound=pair).named("l07b_runx1_crebbp_pair"),
)
start: dict[Stock, Quantity] = {pair: 0 * U}
