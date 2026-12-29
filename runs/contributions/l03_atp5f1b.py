"""P06576. Human ATPAF1 (NCBI Gene 64756) binds ATP5F1B.
PMC8020751 supports three alpha and three catalytic beta chains
per matrix-facing F1 head. Choose synthesis by completed complex
V under drive. Isolated beta does not hydrolyze ATP here. Keep
the c8 rotation balance in l10_respiration, without a separate
generic four-proton transfer per ATP from RHEA:57720.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_atp5mc1 import rest
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class HeadAssembly(Component):
    source = (
        "Closed pulse. Assume one ATPAF1 per beta during capture. "
        "Release on alpha pairing and pool three pairs with remaining "
        "F1 and stalk components. Bookkeeping order does not assert "
        "stalk docking before the c ring. Use 1 T at unit partners "
        "and 1 T completion at three pairs per complement."
    )
    beta: Stock = reads_amount(U)
    chaperone: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    complement: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    completion = parameter(1 / (3 * U * T), nonnegative=True)
    capture = cycle(
        rate=binding * beta * chaperone,
        per_cycle=[move(1, beta, bound), spend(1, chaperone)],
    )
    release = cycle(
        rate=binding * bound * alpha,
        per_cycle=[move(1, bound, pair), spend(1, alpha), form(1, chaperone)],
    )
    assemble = cycle(
        rate=completion * pair * complement,
        per_cycle=[spend(3, pair), move(1, complement, product)], publish_extent=True,
    )


beta, chaperone, bound, alpha, pair, complement = (
    cell.stock(matrix, name, U) for name in (
        "free_atp5f1b", "free_atpaf1", "atpaf1_beta", "free_atp5f1a",
        "atp_synthase_alpha_beta", "atp_synthase_head_stalk_complement",
    )
)
route = HeadAssembly(beta=beta, chaperone=chaperone, bound=bound, alpha=alpha,
                     pair=pair, complement=complement, product=rest).named("atp5f1b_headassembly")
# Compare one vs three beta with three alpha and unit complement.
# Beta total = free + bound + pairs + three per completed set.
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {
    beta: 0 * U, chaperone: 1 * U, bound: 0 * U, alpha: 0 * U, pair: 0 * U, complement: 0 * U,
}
