"""Human-GEM MAR06624, O00142. Conditional minor donor route.
Use only a finite matrix dGTP pool. No assumption of free exchange
with cytosolic dGTP. Treat dU as a tracer and dGTP as a minor donor,
neglecting displacement of ATP and the two l05_tk2 acceptors.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_nt5m import du, dump
from runs.contributions.l05_tk2 import active, dt, dc, atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class DeoxyuridineSalvage(Component):
    source = (
        "Reuse TK2 turnover 1/T and two thymidine affinities. Assume "
        "dU competes on the dC scale and dGTP on the ATP scale. "
        "Donor preference unknown. Buffer Mg and protons."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    thymidine: Stock = reads_amount(U)
    cytidine: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    donor_half = parameter(1 * U, within=(0.001, 1000))
    acceptor_half = parameter(0.3 * U, within=(0.001, 1000))
    _background = 1 + (acceptor + cytidine) / acceptor_half
    transfer = cycle(
        rate=0.5 * turnover * enzyme * donor / (donor_half + donor + atp)
        * (acceptor / acceptor_half) * (
            1 / (_background + thymidine / (0.1 * U))
            + 1 / (_background + thymidine / (1 * U))
        ),
        per_cycle=[move(1, donor, spent), move(1, acceptor, product)], publish_extent=True,
    )


dgtp = cell.stock(matrix, "dgtp", U)
dgdp = cell.stock(matrix, "dgdp", U)
parts: tuple[Component, ...] = (
    DeoxyuridineSalvage(enzyme=active, donor=dgtp, spent=dgdp, acceptor=du,
                        product=dump, thymidine=dt, cytidine=dc, atp=atp_m).named("tk2_du_deoxyuridinesalvage"),
)
# NT5M closes one dU cycle with net dGTP -> dGDP + phosphate.
start: dict[Stock, Quantity] = {dgtp: 0 * U, dgdp: 0 * U}
