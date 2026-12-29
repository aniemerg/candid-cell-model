"""Compare survival of unassembled cytosolic PP2Ac at fixed IGBP1
as MID1 commitment changes. Count one catalytic chain in the latent
pair. Keep nuclear AC cores and presynaptic PP2A sets separate.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_mid1 import alpha4
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LatentPP2A(SkaPairing):
    source = (
        "P78318 PMID 23591866, 19818709. Use a pulse of binding-competent "
        "unassembled PP2Ac. Protect only the latent 1:1 pair from free "
        "chain loss. As a sequential limit assume release before IGBP1 "
        "enters existing MID routes, omitting ternary complexes. "
        "Assume unit association and 2 T residence."
    )


unassembled = cell.stock(cytosol, "unassembled_cytosolic_pp2ac", U)
latent = cell.stock(cytosol, "igbp1_latent_pp2ac", U)
parts: tuple[Component, ...] = (
    LatentPP2A(first=unassembled, second=alpha4, pair=latent),
    Access(pool=unassembled).named("unassembled_pp2ac_access"),
    synthesis(unassembled, 0 * U / T, source="Optional input of newly made catalytic chains."),
    degradation(unassembled, 0.1 / T, source="Illustrative 10 T unprotected lifetime as for MID1."),
)
start: dict[Stock, Quantity] = {unassembled: 0 * U, latent: 0 * U}
