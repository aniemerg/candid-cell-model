"""CORUM 6682, PMID 17185389. Select apical positioning in
polarized epithelial cells before full cilium assembly. Represent
one MKS1 per meckelin and assume a simultaneous FLNA contact is
permitted (PMID 22121117 supports the separate FLNA interaction).
Resolve an incremental positioning route without assuming a
universal ternary stoichiometry.

At fixed meckelin compare TCTN1 occupancy and basal CPLANE delivery
across MKS1 inputs. Both states contain MKS1 and TMEM67, only the
positioning state retains FLNA. Release precedes B9 assembly.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_b9d2 import B9Assembly, mks
from runs.contributions.l12_tmem67 import ApicalPositioning, apical, filamin, filament, mobile, basal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MksPositioning(ApicalPositioning):
    source = (
        "Borrow FLNA encounter 1/(U T) and 2 T residence. Assume "
        "twofold positioning gain per occupied scaffold at equal "
        "ACTB. Keep the common mobile CPLANE allocation."
    )


pair = cell.stock(cytosol, "apical_mks1_tmem67", U)
held = cell.stock(cytosol, "apical_mks1_tmem67_flna", U)
parts: tuple[Component, ...] = (
    Access(pool=mks).named("basal_mks1_access"),
    Access(pool=pair).named("mks1_tmem67_access"),
    B9Assembly(scaffold=apical, partner=mks, assembled=pair).named("meckelin_mks1"),
    MksPositioning(apical=pair, linker=filamin, bound=held, tracks=filament,
                   mobile=mobile, basal=basal, positioning=2 / (U * U * T)),
)
start: dict[Stock, Quantity] = {pair: 0 * U, held: 0 * U}
