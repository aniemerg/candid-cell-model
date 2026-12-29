"""PMIDs 7642541 and 7752147. Transfer predominantly homotypic
type XI cartilage crosslink topology from bovine material. Select
mature hydroxylated trimers and one intermolecular contact between
two distinct trimers. No requirement for bulk fibril formation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_cartilage_lox import HydroxylysineCrosslink, oxidase, ammonia, peroxide
from runs.contributions.l02_col2a1 import partner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class XiAlignment(Component):
    source = (
        "Borrow II/XI encounter with half factor for indistinguishable "
        "pairs. Tissue abundance of links is not a kinetic ratio. "
        "Assume one site of each kind and committed alignment."
    )
    trimer: Stock = reads_amount(U)
    tip: Stock = reads_amount(U)
    helix: Stock = reads_amount(U)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    align = cycle(rate=pairing * trimer * trimer,
                  per_cycle=[spend(2, trimer), form(1, tip), form(1, helix)], publish_extent=True)


tip, occupied, aldehyde, helix, linked = states = tuple(
    cell.stock(cytosol, "matrix_xi_xi_" + name, U)
    for name in ("tip_hyl", "tip_lox", "tip_aldehyde", "helix_hyl", "divalent_link")
)
parts: tuple[Component, ...] = (
    Access(pool=partner).named("matrix_xi_alignment"),
    XiAlignment(trimer=partner, tip=tip, helix=helix),
    HydroxylysineCrosslink(enzyme=oxidase, tip=tip, occupied=occupied, aldehyde=aldehyde,
                           ammonia=ammonia, peroxide=peroxide, helix=helix,
                           linked=linked).named("cartilage_xi_xi"),
)
# Compare type II pairing at fixed LOX as COL11A2 supply changes.
# Tip + occupied + aldehyde + helix + twice linked counts XI trimers.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
