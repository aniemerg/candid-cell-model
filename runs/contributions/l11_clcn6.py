"""Late endosomal chloride loading can precede lysosomal salt delivery.

Compare lysosomal SLC12A9 output with different central late-endosome
availability. Include both organelles and cytosol in chloride totals.
One late-endosome acid equivalent reaches cytosol for every two imported
chlorides before any lysosomal transfer.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_slc6a14 import chloride_in
from runs.contributions.l08_kif3 import central
from runs.contributions.l08_slc12a9 import chloride
from runs.contributions.l09_clcn7 import ChlorideAccumulation
from runs.contributions.l10_mct1 import h_in
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class LateChlorideExchange(ChlorideAccumulation):
    source = (
        "P51797 RHEA:29567 PMID 20466723 heterologous ClC-6 H+/Cl- "
        "countertransport. Assume acid-driven loading under permissive "
        "voltage, borrowing ClC-7 0.25/T per unit acid and two 1 U "
        "chloride occupancy scales. No OSTM1 requirement assumed."
    )


class LumenDelivery(Component):
    source = (
        "Assume an incremental chloride tracer in late endosomes reaches "
        "lysosomes by transient lumen continuity during central encounters. "
        "Hold background salt and other lumen cargo outside the tracer. "
        "Use 2 T mean delivery at 1 U central as for slow endosomal return."
    )
    accessible: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    transfer = parameter(0.5 / (U * T), nonnegative=True)
    deliver = flow(source=loaded, target=target, rate=transfer * accessible * loaded, publish_total=True)


enzyme, acid, loaded = (
    cell.stock(cytosol, name, U) for name in
    ("late_endosomal_active_clcn6", "late_endosomal_protons", "late_endosomal_chloride")
)
parts: tuple[Component, ...] = (
    LateChlorideExchange(carrier=enzyme, cyt=chloride_in, lumen=loaded, proton=acid, returned=h_in),
    LumenDelivery(accessible=central, loaded=loaded, target=chloride),
    synthesis(enzyme, 0 * U / T, source="Conditional ClC-6 pulse with preacidified lumen."),
    degradation(enzyme, 0.1 / T, source="Borrow ClC-7 10 T mean residence."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, acid: 0 * U, loaded: 0 * U}
