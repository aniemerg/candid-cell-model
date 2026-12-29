"""PMID 33357440. Fgf13 is a high-confidence mouse brain
CELF6 target. Borrow direction from mouse expression and 3' UTR
reporters for a supplied human neuronal pulse. Keep new neuronal
protein separate from cardiac FGF13. Assume unchanged translation
per active message. Borrow YBX3 exchange timing and assume twice
ordinary 0.25/T inactivation while occupied. No intrinsic nuclease
activity assigned. Count bound in both RNA and factor inventories.
Compare new neuronal protein and ACTB ribosome allocation at
equal FGF13 template and different available CELF6.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import translation as tr
from runs.contributions.l04_ybx3 import ProtectedSlc
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class Celf6Turnover(ProtectedSlc):
    source = __doc__


free, message, held, inactive, busy, occupied, product = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "neuronal_celf6", "neuronal_fgf13_message", "celf6_fgf13", "neuronal_fgf13_inactive",
        "neuronal_fgf13_busy", "celf6_fgf13_busy", "neuronal_fgf13",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=message).named("fgf13_template_access"),
    Access(pool=held).named("fgf13_bound_access"),
    CapPartner(cap=message, partner=free, occupied=held).named("celf6_fgf13_binding"),
    Celf6Turnover(held=held, reader=free, inactive=inactive, loss=0.5 / T),
    tr.MessageDecay(message=message, inactive=inactive).named("fgf13_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=product).named("fgf13_translation"),
    tr.Translation(message=held, free=tr.free, engaged=occupied, product=product).named("fgf13_bound_translation"),
    degradation(product, 0.1 / T, source="Assume 10 T free protein lifetime, slower than RNA loss."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
