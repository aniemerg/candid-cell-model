"""P0DMP2 SRGAP2B and O75044 SRGAP2 (SRGAP2A). The state that matters
is the SRGAP2B:SRGAP2A heterodimer: it takes the ancestral protein out
of the free pool, so the regulator whose activity falls is SRGAP2A's
Rac GAP activity and the substrate that responds is RAC1-GTP, which
stays loaded longer (l05_srgap2_rac). The same pool also feeds the
FMNL1 barbed-end route of l01_srgap2, so that falls with it.

PMID 31822692 (Schmidt 2019, Sci Rep 9:18692, "The human-specific
paralogs SRGAP2B and SRGAP2C differentially modulate SRGAP2A-dependent
synaptic development"; mouse cortical neurons expressing the human
paralogs): SRGAP2B and SRGAP2C are human-specific partial duplicates
of SRGAP2A, and they modulate SRGAP2A-dependent synaptic development
to different degrees. The antagonism of the ancestral protein by the
truncated paralogs, through the F-BAR domain they share with it, is
the mechanism this line of work reports.

Demonstrated: that the paralogs act on SRGAP2A-dependent development
and differ from each other. SRGAP2C is left out here: it is the more
potent one, and the entry pairs SRGAP2B with SRGAP2, so only that
pairing is written. The difference between the two paralogs is an
unknown in this cell and not a zero. Assumed: 1:1 binding, both rates, and that the whole of
the antagonism is sequestration of free SRGAP2A. SRGAP2B is
truncated and has no GAP domain, so the heterodimer is given no
catalysis of its own; whether it has residual membrane activity is
an unknown and not a zero.

Written as a reversible hold. Nothing is consumed, so SRGAP2A comes
back when the dimer parts, and one SRGAP2B can hold many in turn.
A held SRGAP2A is in neither the Rac GAP route nor the FMNL1 route.
Optional human neuronal cohort, empty by default.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l01_srgap2 import gap
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FbarHeterodimer(SkaPairing):
    source = (
        "PMID 31822692 gives the contact and its direction, no "
        "affinity. Assumed 1/(U T) encounter and 2 T residence, the "
        "l01_ska2 scale, which is also the SRGAP2 docking scale of "
        "l01_srgap2, so sequestration and Rac docking start even at "
        "unit inputs."
    )


# Owned here: free SRGAP2B and the heterodimer. Free SRGAP2A keeps its
# owner and its one policy (srgap2_access in l01_srgap2), under which
# this hold competes with Rac docking and FMNL1 end capture. The
# heterodimer has one route out, release, and carries no policy.
duplicate = cell.stock(cytosol, "available_srgap2b", U)
held = cell.stock(cytosol, "srgap2b_srgap2a", U)
parts: tuple[Component, ...] = (
    FbarHeterodimer(first=duplicate, second=gap, pair=held).named("l01_srgap2b_holds_srgap2a"),
    Access(pool=duplicate).named("l01_available_srgap2b_access"),
    synthesis(duplicate, 0 * U / T, source=(
        "Optional human neuronal SRGAP2B pulse, off by default. No "
        "Translation makes it yet. The amount is unknown and not zero."
    )),
    degradation(duplicate, 0.05 / T, source=(
        "Assume a 20 T free lifetime. The only loss of SRGAP2B. A SRGAP2B "
        "holding SRGAP2A is protected."
    )),
)
start: dict[Stock, Quantity] = {duplicate: 0 * U, held: 0 * U}
