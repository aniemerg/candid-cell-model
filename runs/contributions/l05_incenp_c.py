"""Q9NQS7, PMIDs 15316025 and 31320618. Human Aurora C
association and dual INCENP phosphorylation supply the active
chromosomal l01_aurkc pair. Assume an activation-loop-primed
free kinase pulse after envelope breakdown. Compare at fixed
INCENP with Aurora B assembly in l12_incenp. Exclude mixed
oligomers. No extra active complex preload for this comparison.

Follow HP1 occupancy versus Borealin allocation. Count one
scaffold in either pair and two retained phosphates per newly
active C complex until loss by l01_aurkc. The separate priming
phosphate arrives on the input kinase.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_aurkc import active, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_incenp import PassengerKinase, scaffold
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AuroraCAssociation(PassengerKinase):
    source = "Assume same INCENP encounter and 2 T escape scales as Aurora B."


class ScaffoldActivation(Component):
    source = (
        "Lump two serine transfers, deferring chromosome access "
        "until both complete. Assume 1 T per transfer at unit ATP "
        "as for H3. No distinction between cis and trans catalysis."
    )
    bound: Stock = reads_amount(U)
    active_pair: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    turnover = parameter(0.5 / (U * T), nonnegative=True)
    finish = cycle(rate=turnover * bound * atp,
                   per_cycle=[move(1, bound, active_pair), move(2, atp, adp)], publish_extent=True)


free = cell.stock(cytosol, "unassembled_primed_aurkc", U)
bound = cell.stock(cytosol, "aurkc_incenp_before_dual_mark", U)
parts: tuple[Component, ...] = (
    AuroraCAssociation(scaffold=scaffold, partner=free, assembled=bound),
    ScaffoldActivation(bound=bound, active_pair=active, atp=atp_c, adp=adp_c),
    Access(pool=scaffold).named("incenp_kinase_choice"),
    Access(pool=free).named("primed_aurkc_access"),
    Access(pool=bound).named("aurkc_incenp_activation_access"),
    synthesis(free, 0 * U / T, source="Optional primed Aurora C arrival."),
    degradation(free, 0.05 / T, source="Borrow l01_aurkc 20 T residence."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
