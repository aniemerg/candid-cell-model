"""Q15111 PLCL1 (PRIP-1, p130) and O95166 GABARAP. Vary free PLCL1
at fixed GABARAP and KIF5A and compare gamma2-containing GABA-A
receptor delivery, chloride passage, and the GABARAP left for the
PCM1 satellite reserve and the other users of the same pool.

PMID 11867528 (Kanematsu 2002, EMBO J 21:1004; binding assays, mouse
brain and PRIP-1 knockout neurons): p130 binds GABARAP and competes
with the GABA-A receptor gamma2 subunit for it, and receptor function
that depends on gamma2 is altered without p130. Demonstrated: the
contact and that it excludes gamma2 from the same GABARAP. Assumed:
1:1 hold, every rate below, and the direction of the net effect on
delivery. In this cell a held GABARAP cannot load a receptor carrier
with KIF5A (l01_kif5a), so more PLCL1 gives less delivery. The
knockout phenotype suggests PLCL1 also helps gamma2 receptors reach
the surface, which a pure hold cannot show. That second role, and
the protein phosphatase 1 contact of p130 (PMID 11278544), are not
modeled. They are unknowns and not zeros.

PLCL1 is catalytically inactive, so no lipid is turned over. Count
one GABARAP and one PLCL1 in the held state. Empty by default.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_kif5a import adaptor
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GabarapHold(SkaPairing):
    source = (
        "PMID 11867528 gives the competition, no cellular rate. "
        "Assumed 1/(U T) encounter and 2 T residence, the l01_ska2 "
        "scale, against the 1/(U U T) receptor loading of l01_kif5a "
        "at unit motor."
    )


# Owned here: free PLCL1 and the held pair. GABARAP keeps its owner
# and its one policy (the adaptors share of kif5a_motoraccess in
# l01_kif5a). The pair has one route out and carries no policy.
plcl1 = cell.stock(cytosol, "cytosolic_free_plcl1", U)
held = cell.stock(cytosol, "plcl1_gabarap", U)
parts: tuple[Component, ...] = (
    GabarapHold(first=plcl1, second=adaptor, pair=held).named("l01_plcl1_holds_gabarap"),
    Access(pool=plcl1).named("l01_free_plcl1_access"),
    synthesis(plcl1, 0 * U / T, source=(
        "Optional neuronal supply, off by default. No Translation makes "
        "PLCL1 yet. The amount is unknown and not zero."
    )),
    degradation(plcl1, 0.05 / T, source=(
        "Borrow the 20 T free KIF5A lifetime. The only loss of PLCL1. "
        "The held pair is protected."
    )),
)
start: dict[Stock, Quantity] = {plcl1: 0 * U, held: 0 * U}
