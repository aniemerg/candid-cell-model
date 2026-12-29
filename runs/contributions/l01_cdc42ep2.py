"""CDC42EP2 buffers the same GTP-loaded CDC42 pulse as PAK3.

O14613, PMID 11035016 and PMID 10490598 support effector binding
and modulation of CDC42 responses. Use a dilute accessible cytosolic
cohort and count one loaded switch per occupied effector. Assume the
occupied switch cannot simultaneously engage PAK3, Par or ARHGAP31.
Keep GTP bound on release. No extra hydrolysis or actin production.

Compare early and delayed Arp2/3 recruitment across CDC42EP2 inputs
at fixed FGD5 and GAP. Include occupied in both CDC42 and effector
balances. Do not transfer binding constants from other family members.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l11_fgd5 import gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EffectorBuffer(Component):
    source = (
        "Use the same illustrative 1 T unit-input encounter and 2 T "
        "residence as PAK3 to compare availability. FGD5 allocates "
        "free switch. Assume fixed effector total over the pulse."
    )
    switch: Stock = reads_amount(U)
    effector: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    engage = cycle(rate=capture * switch * effector,
                   per_cycle=[move(1, switch, bound), spend(1, effector)], publish_extent=True)
    detach = cycle(rate=release * bound, per_cycle=[move(1, bound, switch), form(1, effector)])


free = cell.stock(cytosol, "available_cdc42ep2", U)
bound = cell.stock(cytosol, "cdc42_gtp_cdc42ep2", U)
parts: tuple[Component, ...] = (EffectorBuffer(switch=gtp, effector=free, bound=bound),)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
