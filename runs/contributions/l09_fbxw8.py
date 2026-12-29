"""OmniPath Q8TB45-Q8N3Y1. PMID 23142081 reports mTORC2
phosphorylation of FBXW8 S86, stabilization and cytosolic access
during insulin signaling. Select a pulse where translocation is
permissive. PMC2758791 supports DEPTOR inhibition of mTORC2.
The kinase is mTOR. No phosphate donation by DEPTOR.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_bp1_priming import deptor
from runs.contributions.l06_fbxw8 import Recognition, primed, ligase, tagged, donor, atp_c, adp_c
from runs.contributions.l09_traf2 import mtorc2
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class FBXW8Stabilization(Component):
    source = (
        "Assume the mark is accessible on a free CUL7 ligase set. "
        "Approximate rapidly exchanging DEPTOR with negligible depletion "
        "using a 1 U response scale as for 4EBP1. Assume 1 T transfer "
        "at unit ATP and mTORC2 without inhibitor. Keep IRS1 recognition "
        "chemistry unchanged once cytosolic and double idle lifetime."
    )
    kinase: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    stable: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * kinase * ligase * atp * (1 * U / (1 * U + inhibitor)),
                 per_cycle=[move(1, ligase, stable), move(1, atp, adp)], publish_extent=True)


stable = cell.stock(cytosol, "cul7_fbxw8_s86p", U)
held = cell.stock(cytosol, "cul7_fbxw8_s86p_irs1", U)
parts: tuple[Component, ...] = (
    FBXW8Stabilization(kinase=mtorc2, inhibitor=deptor, ligase=ligase, stable=stable,
                      atp=atp_c, adp=adp_c),
    Recognition(free=stable, client=primed, complexed=held, donor=donor,
                tagged=tagged).named("fbxw8_s86p_irs1_capture"),
    Access(pool=stable).named("stable_fbxw8_access"),
    Access(pool=held).named("stable_fbxw8_bound_access"),
    Access(pool=primed).named("irs1_fbxw8_eligible_access"),
    degradation(stable, 0.05 / T, source="Assumed twofold stabilization over basal ligase."),
)
start: dict[Stock, Quantity] = {stable: 0 * U, held: 0 * U}
