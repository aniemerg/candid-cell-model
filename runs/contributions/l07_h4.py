"""Illustrative acetylation of a separate cohort of nuclear H4K16 sites.

R03 Q92993, IDA rows 592844 (GO:0046972) and 593049–593052 (GO:0035267)
support KAT5 activity on H4K16 and membership in NuA4. We assume the local
NuA4 proxy scales accessible KAT5 activity. Neither a direct YEATS4 effect
on KAT5 nor a particular subunit stoichiometry is implied.

Four initially unmodified sites and the rate are synthetic. Count sites only,
assuming nonlimiting donor. Turnover is outside this writer.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l07_nua4 import nua4_local
from runs.nuclear_inventory import cell, nucleus


class H4K16Acetylation(Component):
    source = "R03 Q92993 KAT5, GO:0046972 and GO:0035267 (IDA)."
    local: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(0.3 / (U * T), nonnegative=True)
    acetylate = flow(
        source=substrate, target=product, rate=activity * local * substrate,
        publish_total=True,
    )


h4k16_free = cell.stock(nucleus, "h4k16_free", U)
h4k16_ac = cell.stock(nucleus, "h4k16_ac", U)
start: dict[Stock, Quantity] = {h4k16_free: 4 * U, h4k16_ac: 0 * U}
writer = H4K16Acetylation(local=nua4_local, substrate=h4k16_free, product=h4k16_ac)
parts: tuple[Component, ...] = (writer,)
