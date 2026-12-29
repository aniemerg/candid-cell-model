"""R03 Q8WTS1 572465 supports triglyceride catabolism, 572437 negates
intrinsic lipase activity. Despite 572440/572461, PMID 24879803 traced
recombinant LPA acylation to contamination. Model activation of PNPLA2
as in Lass et al., https://www.sciencedirect.com/science/article/pii/S1550413106001148.

Existing PNPLA2 delivery enters the active pool. Allow that competence
to decay reversibly. Assume rapid cofactor exchange, so total accessible
ABHD5 sets reactivation without tracking a persistent bound complex.
PNPLA2 synthesis and TAG hydrolysis remain in l05_pnpla2.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l05_pnpla2 import lipase
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DropletCoactivation(Component):
    source = (
        "Q8WTS1. Assume 2 T loss of competence and twice-faster recovery "
        "at unit ABHD5. Share both pools with their own degradation above 2/T."
    )
    regulator: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    decay = parameter(0.5 / T, nonnegative=True)
    activation = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(competent, capacity=limit * competent, grant=proportional)
    reserve = share(resting, capacity=limit * resting, grant=proportional)
    # Free ABHD5 is also held by PLIN5 in l05_plin5. One policy, owned here.
    cofactor = share(regulator, capacity=limit * regulator, grant=proportional)
    relax = flow(source=competent, target=resting, rate=decay * competent)
    restore = flow(source=resting, target=competent, rate=activation * regulator * resting,
                   publish_total=True)


available = cell.stock(cytosol, "droplet_abhd5", U)
resting = cell.stock(cytosol, "droplet_resting_pnpla2", U)
response = DropletCoactivation(regulator=available, competent=lipase, resting=resting)
parts: tuple[Component, ...] = (
    response,
    synthesis(available, 0.1 * U / T, source="Assume steady recruitment to droplets."),
    degradation(available, 0.1 / T, source="Borrow illustrative lipase lifetime."),
    degradation(resting, 0.1 / T, source="Match active PNPLA2 retirement in the resting state."),
)
# Keep the same initial total lipase and match it with unit ABHD5 supply.
start: dict[Stock, Quantity] = {available: 1 * U, resting: 0 * U}
