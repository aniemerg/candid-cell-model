"""Share the finite CREBBP tail allocation among H3K18, H4K8 and H2BK12.

R-HSA-3697008 is mouse-inferred. PMID 23862699 measures context-specific
H3/H4 acetylation by CBP and p300 in vitro. PMC6623752 includes human
HEK293 H2B acetylation data. doi:10.1038/s41588-023-01348-4 tracks H2BK12ac
in mouse ESCs with combined CBP/p300 dependence. Choose one H2B position
for CBP without claiming exclusivity or inferring enhancer output.

At fixed 0.5 U donor compare zero vs reference activity for both new
branches. Donor plus released CoA is conserved. Every additional H2BK12ac
or CREBBP-written H4K8ac draws on the allocation formerly reserved for
K18 alone. This can reduce K18-dependent YEATS4 recruitment. H4K8 is
also used by CPX-989 with its own SAGA allocation. No H2BK12 erasure
over this pulse. The existing K27 approximation remains buffered.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.acetylation import crebbp
from runs.contributions import l05_pcaf989 as pcaf, l07_k18 as k
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class TailTransfer(k.K18Writing):
    source = (
        "R-HSA-3697008. Borrow the 0.3/(U² T) K18 reference for each "
        "accessible site class. Equal rates isolate donor competition. "
        "No direct extrapolation of free tetramer kinetics to chromatin."
    )


# One additional position per H2B, independent of K120 ubiquitination.
k12 = cell.stock(nucleus, "h2bk12_free", U)
k12ac = cell.stock(nucleus, "h2bk12_ac", U)
start: dict[Stock, Quantity] = {k12: 4 * U, k12ac: 0 * U}
h2b = TailTransfer(
    enzyme=crebbp, acceptor=k12, marked=k12ac, donor=k.donor, coa=k.coa,
).named("crebbp_h2bk12")
h4 = TailTransfer(
    enzyme=crebbp, acceptor=pcaf.h4, marked=pcaf.h4ac, donor=k.donor, coa=k.coa,
).named("crebbp_h4k8")
parts: tuple[Component, ...] = (
    h2b, h4,
    RemodelerAccess(pool=k.donor).named("crebbp_tail_donor_access"),
    RemodelerAccess(pool=pcaf.h4).named("h4k8_access"),
)
