"""Q14714. R-HSA-9913332 places sarcospan at the Golgi assembly
step. Assume independent ER export of folded SSPN before joining
the sarcoglycan quartet. Preserve l02_sspn docking units with
oligomer copy number unresolved. No duplicate surface delivery.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_sspn import span
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SarcospanExit(Budding):
    source = (
        "Assume one COPII slot per SSPN docking unit as for the "
        "l02_sgc quartet. Transfer capture 0.9/(U T), uncoating "
        "1.6/T and transit 0.8/T. No specific adaptor assigned."
    )


er, loaded, outbound = (cell.stock(cytosol, label, U) for label in (
    "er_sspn_unit", "copii_sspn_unit", "outbound_sspn_unit",
))
parts: tuple[Component, ...] = (
    SarcospanExit(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=span),
)
# Replace Golgi SSPN input with ER cargo. Compare quartet delivery
# and laminin engagement at fixed coat. All three states hold one
# docking unit. Only loaded also holds a coat slot.
start: dict[Stock, Quantity] = {er: 0 * U, loaded: 0 * U, outbound: 0 * U}
