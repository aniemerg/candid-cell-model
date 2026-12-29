"""Q9BYE9 with PMID 26812018. Put CDHR5 on the same harmonin:ANKS4B
adaptor as CDHR2, so the two protocadherins compete for one scaffold,
and retire the unpaired surface cohort at the measured CDHR2 rate.

Which contact is which: the CDHR2-CDHR5 bond that l01_cdhr5 already
forms is the trans bond between neighbouring microvilli. In cis the two
tails do not hold each other; both bind harmonin, so they share one
intermicrovillar adhesion scaffold. PDB 7X2E resolves the USH1C PDZ2
and coiled-coil bound to the CDHR2 C-terminal tail; the CDHR5 tail is
also reported to bind harmonin, but which PDZ domain holds it is not
resolved, so no separate site is declared here and the two cargoes draw
on the one ush1c_anks4b pool that l12_cdhr2 owns. PMID 26812018
(ANKS4B) supports the scaffold being required for the complex to form
at all, which l12_cdhr2 already represents for CDHR2.

What changes: l01_cdhr5 supplies basal_cdhr5_cargo ready-made and notes
that the accessory pulse is not assigned to it. Supply surface CDHR5
instead and let it acquire the adaptor through the same commitment step
CDHR2 uses, with the same 1 T encounter. Scarce harmonin:ANKS4B now
limits both cargoes, so MYO7B:CALML4 delivery, tip occupancy and the
calcium-dependent trans bridge all respond to adaptor supply, and
raising one protocadherin lowers the other's commitment. Implemented
here, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_cdhr5 import cargo
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_cdhr2 import CargoCommitment, cdhr2_loss, pair
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis

# CDHR5 has no half-life or copy number in either hepatocyte table, so
# its loss is borrowed from its partner: the measured CDHR2 coefficient
# that l12_cdhr2 now owns, taken from there rather than restated, so a
# correction there reaches this cohort. Unknown, not zero.
surface = cell.stock(cytosol, "basal_unpaired_cdhr5", U)
parts: tuple[Component, ...] = (
    CargoCommitment(exposed=surface, pair=pair, ready=cargo).named("l01b_cdhr5_commitment"),
    Access(pool=surface).named("l01b_basal_unpaired_cdhr5_access"),
    synthesis(surface, 0 * U / T,
              source="Optional intestinal CDHR5 pulse, as for MYO7B in l12_calml4. "
                     "No measured delivery rate to the microvillar base."),
    degradation(surface, cdhr2_loss,
                source="Borrow the measured CDHR2 half-life for the unpaired CDHR5 cohort, "
                       "a partner in the same complex with no estimate of its own."),
)
# Compare committed cargo of each protocadherin, tip delivery and bridges
# at a fixed USH1C:ANKS4B pulse while one protocadherin is titrated. Each
# committed cargo holds one protocadherin and one adaptor set.
start: dict[Stock, Quantity] = {surface: 0 * U}
