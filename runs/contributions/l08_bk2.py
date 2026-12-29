"""Q9Y691. PMID 10097176 and PMID 10377337 support inactivating
BK channels assembled with beta2. Isolate loss of available current
during maintained depolarization. No recovery interval or voltage
trajectory. Omit auxiliary changes in calcium response to compare
block mechanisms at matched recruitment.

Vary KCNMB2 at fixed KCNMB3 and alpha supply. Compare sustained
potassium passage and pump recycling. Count four alpha chains and
four beta2 in every assembled state including inactivated pores.
Keep free auxiliary chains distinct. No new channel turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_bk3 import AuxiliaryBK, bk
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BetaTwoBlock(AuxiliaryBK):
    source = (
        "Approximate complete inactivation as trapping until repolarization. "
        "Choose 2/T as for Kv1.4 in l03_kcna4, slower than the illustrative "
        "beta3b block, without mapping patch times to T."
    )
    inactive: Stock = reads_amount(U)
    trapping = parameter(2 / T, nonnegative=True)
    block = flow(source=AuxiliaryBK.opened, target=inactive,
                 rate=trapping * AuxiliaryBK.opened, publish_total=True)


beta, closed, opened, inactive = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "free_kcnmb2", "bk_beta2_closed", "bk_beta2_open", "bk_beta2_inactive",
    )
)
parts: tuple[Component, ...] = (
    BetaTwoBlock(alpha=bk.chain, beta=beta, closed=closed, opened=opened, inactive=inactive,
                 signal=bk.calcium, inside=bk.potassium_in, outside=bk.potassium_out),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
