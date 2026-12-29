"""R-HSA-9664888, PMID 26344566. Track K209 monoubiquitylation
on the phosphorylated receptor, distinct from the cysteine-linked
import recycling route. The occupied PEX2/10/12-containing site
supplies the ligase. Retain one ATM dimer, PEX5 and site throughout.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l08_pex5l_tag import e2
from runs.contributions.l09_atm_pex5 import marked
from runs.contributions.l09_pex5_donor import ReceptorDonorBinding, charged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PexophagyTransfer(Component):
    source = (
        "Assume the same E2D donor as PTS1, not exclusive specificity. "
        "Borrow l08_pex5l_tag 1 T bound transfer. Discharge E2 once "
        "and keep the Ub on the receptor for selective cargo recognition."
    )
    bound: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    rate = parameter(1 / T, nonnegative=True)
    transfer = cycle(rate=rate * bound, per_cycle=[move(1, bound, tagged), form(1, free)])


bound = cell.stock(cytosol, "peroxisomal_atm_p_pex5_ube2d_ub", U)
tagged = cell.stock(cytosol, "peroxisomal_atm_p_pex5_k209ub", U)
parts: tuple[Component, ...] = (
    ReceptorDonorBinding(site=marked, donor=charged, engaged=bound).named("pexophagy_donor"),
    PexophagyTransfer(bound=bound, free=e2, tagged=tagged),
)
start: dict[Stock, Quantity] = {bound: 0 * U, tagged: 0 * U}
