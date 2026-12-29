"""MAR08171. At matched GA1 input compare WSCD1 sulfate demand
and CMP return with ST8SIA5 present. Count one ganglioside per
acceptor, two sialate residues per GD1c and one CMP per transfer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_wscd1 import gm1b
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_st8sia5 import extend, gd3, gt1b, donor, cmp, golgi_stock


class TerminalDisialylation(Component):
    source = (
        "O15466 PMID 9199191 expressed human ST8SIA5. Add alpha2,8 "
        "Neu5Ac to terminal GM1b sialate. Assume GD3 and GT1b have "
        "priority. Use residual l11_st8sia5 capacity after both, "
        "same 1 U midpoints and 1/T at unit CMP-Neu5Ac. Assume "
        "buffered protons and access from the Golgi lumen."
    )
    enzyme: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    _available = enzyme * (1 * U) / (1 * U + first + second)
    cap = cycle(rate=activity * _available * donor * substrate / (1 * U + substrate),
                per_cycle=[move(1, substrate, product), move(1, donor, released)], publish_extent=True)


gd1c = golgi_stock("gd1c")
parts: tuple[Component, ...] = (
    TerminalDisialylation(enzyme=extend, first=gd3, second=gt1b, substrate=gm1b,
                          donor=donor, released=cmp, product=gd1c),
    Access(pool=gm1b).named("gm1b_sialate_access"),
)
start: dict[Stock, Quantity] = {gd1c: 0 * U}
