"""Alternate pericellular collagen substrates for active MMP14.

R-HSA-1474196 title disagrees with TMPRSS6 in the supplied list.
PMID 8999957 independently supports MT1-MMP cleavage of guinea pig
I, bovine II and human III. Soluble truncated protein favored I over
II and III by 4 and 6.5 fold (ordering per PMC3199499). Transfer the ratios conditionally to
productive capture by human surface dimers in the shared matrix,
without treating the tissue comparison as intrinsic affinity.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_adamts2 import third
from runs.contributions.l02_col2a1 import fibril
from runs.contributions.l02_mmp13 import CollagenaseThree, ii, iii
from runs.contributions.l02_mmp14 import dimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TypeThreeAccess(Component):
    source = "Allow concurrent pericellular and soluble collagenase demands at unit input."
    substrate: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(substrate, capacity=limit * substrate, grant=proportional)


class DimerCapture(CollagenaseThree):
    source = (
        "Use l02_mmp14 capture times relative to type I and retain "
        "one dimer during the same illustrative 5 T processing. "
        "Count both fragments together as one collagen equivalent. "
        "Water and catalytic metals buffered."
    )


bound_ii = cell.stock(cytosol, "surface_mmp14_collagen_ii_bound", U)
bound_iii = cell.stock(cytosol, "surface_mmp14_collagen_iii_bound", U)
parts: tuple[Component, ...] = (
    TypeThreeAccess(substrate=third),
    DimerCapture(free=dimer, substrate=fibril, held=bound_ii,
                 product=ii, capture=0.25 / (U * T)).named("surface_cut_ii"),
    DimerCapture(free=dimer, substrate=third, held=bound_iii,
                 product=iii, capture=(1 / 6.5) / (U * T)).named("surface_cut_iii"),
)
# Compare II/XI alignment at equal MMP14 and different type I load.
# Include each bound state once for collagen and twice for MMP14.
# Shared fragment sets now include MMP13 and MMP14 contributions.
start: dict[Stock, Quantity] = {bound_ii: 0 * U, bound_iii: 0 * U}
