"""Q86WA9 RHEA:72363 specifies 1:1 Cl/bicarbonate exchange.
PMID 21716257 supports intercalated cell surface localization in
mouse kidney. PMC11708839 reports basal chloride conductance in
HEK293 cells expressing mouse Slc26a11. Keep the two assignments
separable in a conditional human surface cohort. No pH inference.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l12_slc26a3 import ChlorideExchange, chloride_in, chloride_out, bicarbonate, outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class KBATExchange(ChlorideExchange):
    source = (
        "Use the RHEA exchange assignment with the l12_slc26a3 "
        "illustrative 1 U affinity and 1/T turnover. Include only "
        "the exchange-competent fraction in this term."
    )


class KBATConductance(Component):
    source = (
        "Assume zero voltage and equal volumes. Use the channel "
        "assignment in a separate comparison by moving the supplied "
        "cohort from exchanger to channel. Assume 0.25/T passage at "
        "1 U channel matching exchange with both incoming ions at "
        "1 U and both opposing pools empty."
    )
    active: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    permeability = parameter(0.25 / (U * T), nonnegative=True)
    enter = flow(source=outside, target=inside, rate=permeability * active * outside)
    leave = flow(source=inside, target=outside, rate=permeability * active * inside)


exchanger = cell.stock(cytosol, "surface_slc26a11_exchange", U)
channel = cell.stock(cytosol, "surface_slc26a11_channel", U)
parts: tuple[Component, ...] = (
    KBATExchange(carrier=exchanger, ci=chloride_in, co=chloride_out, bi=bicarbonate, bo=outside),
    KBATConductance(active=channel, inside=chloride_in, outside=chloride_out),
    *(synthesis(s, 0 * U / T, source="Closed optional surface cohort.") for s in (exchanger, channel)),
    *(degradation(s, 0.1 / T, source="Borrow 10 T SLC26A3 lifetime.") for s in (exchanger, channel)),
)
start: dict[Stock, Quantity] = {exchanger: 0 * U, channel: 0 * U}
