"""Q8N6S4. Does early chaperone occupancy preserve ADRB2 for RAB43?

PMID 20959461 shows GPCR regulation including beta2 adrenergic
receptor. Apply the early stabilization seen for DP to nascent
ADRB2 exposing a cytosolic tail at the ER membrane. Resolve one
effective chaperone contact and assume protection during maturation
without changing the folding rate. Do not transfer the prolonged
retention phenotype of DP or specify the fate of rejected chains.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_rab43 import folded
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AdrenergicProtection(Component):
    source = (
        "Choose 1 T capture at unit partner, 2 T folding lag as for "
        "reversible RAB43 contact. Trial 5 T unprotected lifetime."
    )
    free: Stock = reads_amount(U)
    new: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    rejected: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    mature = parameter(0.5 / T, nonnegative=True)
    attrition = parameter(0.2 / T, nonnegative=True)
    dock = cycle(rate=capture * free * new, per_cycle=[move(1, new, held), spend(1, free)])
    alone = flow(source=new, target=ready, rate=mature * new)
    fail = flow(source=new, target=rejected, rate=attrition * new)
    release = cycle(rate=mature * held,
                    per_cycle=[move(1, held, ready), form(1, free)], publish_extent=True)


free, new, held, rejected = states = tuple(cell.stock(cytosol, name, U) for name in (
    "er_ankrd13c", "er_new_adrb2", "er_ankrd13c_adrb2", "er_rejected_adrb2",
))
parts: tuple[Component, ...] = (
    Access(pool=new).named("new_adrb2_access"),
    Access(pool=free).named("ankrd13c_access"),
    AdrenergicProtection(free=free, new=new, held=held, ready=folded, rejected=rejected),
    synthesis(free, 0 * U / T, source="Optional membrane-associated chaperone pulse."),
    degradation(free, 0.1 / T, source="Assume 10 T free residence like USP6NL."),
)
# Replace folded input by equal nascent receptor and compare surface
# recovery and Gs loading. Count held once for each partner and include
# rejected in the ADRB2 chain balance before downstream turnover.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
