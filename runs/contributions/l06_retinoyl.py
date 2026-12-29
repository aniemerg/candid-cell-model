"""Compare SMRT release from RAR at equal retinal supply as
bilirubin occupies UGT1A1. Count each retinoid once across free,
ER-accessible and glucuronidated pools. One luminal donor supplies
each conjugate and returns one UDP. Exclude 13-cis material.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions import l08_bilirubin as pigment
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_aldh1a3 import acid
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RetinoylTransfer(Component):
    source = (
        "Human-GEM MAR08713 RHEA:55769, P22309 as candidate only. "
        "Assume free acid access with symmetric 1/T ER passage, "
        "equal effective volumes and buffered protonation. Borrow "
        "l08_bilirubin 0.2 U pigment scale and 1/T turnover. Use "
        "remaining sites with unit retinoate and donor midpoints."
    )
    enzyme: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    bilirubin: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    passage = parameter(1/T, nonnegative=True)
    turnover = parameter(1/T, nonnegative=True)
    enter = flow(source=acid, target=local, rate=passage * acid)
    leave = flow(source=local, target=acid, rate=passage * local)
    _free = enzyme * (0.2*U) / (0.2*U + bilirubin + mono)
    transfer = cycle(rate=turnover * _free * local / (1*U + local) * donor / (1*U + donor),
                     per_cycle=[move(1, local, product), move(1, donor, spent)], publish_extent=True)


local = cell.stock(cytosol, "er_all_trans_retinoate", U)
product = cell.stock(cytosol, "er_all_trans_retinoyl_glucuronide", U)
parts: tuple[Component, ...] = (
    RetinoylTransfer(enzyme=pigment.enzyme, acid=acid, local=local, bilirubin=pigment.er,
                     mono=pigment.mono, donor=pigment.lumen, spent=pigment.udp, product=product),
    Access(pool=local).named("er_retinoate_access"),
)
start: dict[Stock, Quantity] = {local: 0 * U, product: 0 * U}
