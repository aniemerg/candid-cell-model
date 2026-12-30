'Human Complex Portal CPX-2770, complex-9606.tsv line 2387. CRL4-DCAF1 E3 ubiquitin ligase complex, CUL4B variant. RBX1 P62877 x1, CUL4B Q13620 x1, DDB1 Q16531 x1, DCAF1 Q9Y4B6 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 34595758.'

# Restrict DCAF1 to its free nuclear cohort. Recruitment by DDB1 and then by preactivated CUL4B
# and RBX1 removes both partners from an existing CUL4A ligase involved in TET2
# monoubiquitylation.
# Assume stepwise recruitment and retention of scaffold activation. Do not ascribe the CUL4A
# substrate or enzymatic rate to this paralog.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The first two inputs form one intermediate. It binds one unit of the last input. Each release
# reverses the most recent step, with equal first-order rates assumed for lack of separate
# estimates.
# Intact tetramer retirement removes all four chain equivalents and the associated activation
# state together.
# Assume finite encounter capacity at completion.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_tet2_ub import receptor as right
from runs.contributions.l09_crbn import cul4b as third
from runs.contributions.l09_crbn import ddb1 as left
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Assembly(Component):
    source = 'Human Complex Portal CPX-2770, complex-9606.tsv line 2387. CRL4-DCAF1 E3 ubiquitin ligase complex, CUL4B variant. RBX1 P62877 x1, CUL4B Q13620 x1, DDB1 Q16531 x1, DCAF1 Q9Y4B6 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 34595758. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    capture = parameter(0.2 / (U * T), nonnegative=True)
    associate = cycle(
        rate=capture * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    release = parameter(0.05 / T, nonnegative=True)
    unbind = cycle(
        rate=release * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )
    scale = parameter(0.5 * U, within=(0.05, 5))
    completion = parameter(0.15 / (U * T), nonnegative=True)
    finish = cycle(
        rate=completion * pair * third / (1 + (pair + third) / scale),
        per_cycle=[spend(1, pair), spend(1, third), form(1, assembled)],
        publish_extent=True,
    )
    reopen = cycle(
        rate=release * assembled,
        per_cycle=[spend(1, assembled), form(1, pair), form(1, third)], publish_extent=True,
    )


pair = cell.stock(nucleus, "cpx_2770_intermediate", U)
assembled = cell.stock(nucleus, "cpx_2770_complete", U)
route = Assembly(
    left=left, right=right, third=third, pair=pair,
    assembled=assembled,
).named("cpx_2770_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=assembled).named("cpx_2770_tetramer_access"),
    degradation(assembled, 0.01 / T,
                source="Assume loss of one intact nuclear ligase and its activation state."),
    Access(pool=pair).named("cpx_2770_intermediate_access"),
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
    assembled: 0 * U,
}
