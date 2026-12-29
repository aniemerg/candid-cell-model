"""Q8TBP6 RHEA:74819 PMID 34707288. Follow the additional
SLC25A40-dependent mitochondrial GSH import capacity suggested by
human cell complementation. The existing SLC25A39 loss responds
to the combined matrix product. Do not assume identical regulation
of SLC25A40 itself.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_glrx2 import gsh, reduced
from runs.contributions.l03_timm9 import TIMCarrierDelivery, slots, timm22
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlutathioneDelivery(Component):
    source = (
        "Assume canonical carrier insertion via TIM22. Borrow the "
        "SLC25A39 dilute coefficient 0.5/(U T) for a short inward "
        "pulse. Outer membrane access fast, counterion unresolved."
    )
    carrier: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    import_gsh = flow(source=outside, target=inside,
                      rate=activity * carrier * outside, publish_total=True)


precursor, held, engaged, active = (
    cell.stock(matrix, name, U) for name in (
        "ims_slc25a40_precursor", "tim_bound_slc25a40", "timm22_slc25a40", "inserted_slc25a40",
    )
)
delivery = TIMCarrierDelivery(free=slots, client=precursor, held=held, gate=timm22,
                              engaged=engaged, inserted=active).named("slc25a40_import")
route = GlutathioneDelivery(carrier=active, outside=gsh, inside=reduced)
parts: tuple[Component, ...] = (
    delivery, route,
    synthesis(precursor, 0 * U / T, source="Conditional carrier input at TOM exit."),
    degradation(active, 0.05 / T, source="Borrow ANT1 inserted mean lifetime."),
)
# At fixed SLC25A39 delivery compare GLRX2 repair. Sum both import
# totals before subtracting two GSH per disulfide and SQOR consumption.
start: dict[Stock, Quantity] = {x: 0 * U for x in (precursor, held, engaged, active)}
