"""One early laminin-111 node samples three separate secreted trimers.
Count two in the beta-gamma encounter and three in the completed node.
Follow soluble laminin available to nidogen and SLIT2 at matched NTN4.
No disruption of intracellular trimer formation or mature matrix assumed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_laminin111 import laminin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LamininNode(Component):
    source = (
        "R-HSA-2426355 doi:10.1038/s41467-025-62814-7 cryo-EM shows "
        "netrin-4 occupying the gamma1 interface used by beta1. SPR "
        "fragment Kd 22 and 2 micromolar for initial and alpha steps. "
        "Borrow only the 11-fold ratio with identical 1/(U T) capture "
        "and 1.1/T then 0.1/T escape. Assume 10 T NTN4 residence, "
        "permissive calcium and isolated nodes before lattice extension."
    )
    ligand: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    node: Stock = reads_amount(U)
    bind = parameter(1 / (U*T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    mask = cycle(rate=bind * ligand * trimer, per_cycle=[move(1, trimer, blocked), spend(1, ligand)])
    unmask = cycle(rate=off * blocked, per_cycle=[move(1, blocked, trimer), form(1, ligand)])
    encounter = cycle(rate=bind * trimer * trimer, per_cycle=[spend(2, trimer), form(1, pair)])
    separate = cycle(rate=11 * off * pair, per_cycle=[spend(1, pair), form(2, trimer)])
    complete = cycle(rate=bind * pair * trimer,
                     per_cycle=[move(1, pair, node), spend(1, trimer)], publish_extent=True)
    open_node = cycle(rate=off * node, per_cycle=[move(1, node, pair), form(1, trimer)])


ligand, blocked, pair, node = (cell.stock(cytosol, name, U) for name in (
    "external_ntn4", "ntn4_laminin111", "laminin111_ln_pair", "laminin111_ln_node",
))
parts: tuple[Component, ...] = (
    Access(pool=pair).named("laminin111_ln_pair_access"),
    LamininNode(ligand=ligand, trimer=laminin, blocked=blocked, pair=pair, node=node),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ligand, blocked, pair, node)}
