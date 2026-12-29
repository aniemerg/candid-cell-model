"""P03905 RHEA:29091. PMC7188818 describes human overlapping
ND4L and ND4 coding regions and distinct sensitivity from ATP6
to MTIF3 loss. Follow a second output from the same RNA without
requiring obligatory coupled initiation. Only assembled complex I
in l10_complex_i contributes to Q reduction and proton pumping.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l03_trmt61b as mt
from runs.contributions.l03_mtnd2 import partners as ready
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class DistalChain(Component):
    source = (
        "Borrow 0.5/T per material unit at unit template and subunit "
        "amounts. Count chains rather than residue equivalents. Assume "
        "the ND4L mark does not directly affect downstream initiation, "
        "and 1 T capture at unit complementary set. Ignore orphan loss "
        "during the pulse. Allocation fixes stoichiometry only."
    )
    bare: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    large: Stock = reads_amount(U)
    material: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    rest: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    output = parameter(0.5 / (U * U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    translate = cycle(
        rate=output * small * large * (bare + marked) * material,
        per_cycle=[spend(1, material), form(1, chain)], publish_extent=True,
    )
    join = cycle(rate=capture * chain * rest,
                 per_cycle=[spend(1, chain), spend(1, rest), form(1, ready)], publish_extent=True)


protein = cell.stock(matrix, "new_mt_nd4_subunit", U)
partners = cell.stock(matrix, "complementary_sets_before_nd4_nd2_nd4l_v1_v2", U)
route = DistalChain(bare=mt.nd4l, marked=mt.nd4l_marked, small=mt.small, large=mt.mature_large,
                    material=mt.material, chain=protein, rest=partners, ready=ready)
# At fixed total message vary the marked fraction. Both outputs cost
# one material each. Free ND4 plus joins counts downstream translation.
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {protein: 0 * U, partners: 0 * U}
