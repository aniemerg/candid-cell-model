"""P17707, PMID 11583148 human proenzyme self-processing.

Putrescine accelerates formation of pyruvoyl AMD1. It is retained on
processing and subsequently consumed by SRM. Model one precursor
equivalent per mature catalytic unit, with assembly implicit. Track
both forms together less retirement. l11_putrescine retains mature
loss, SAM decarboxylation and aminopropyl transfer. Hold specific
activity of the mature enzyme fixed to isolate processing.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_putrescine import amd1, inside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AmdProcessing(Component):
    source = (
        "Assume basal processing 0.25/T on the SAM conversion timescale, "
        "rising to 1/T at high putrescine with 1 U half response. "
        "Neglect depletion by transient binding."
    )
    precursor: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    activator: Stock = reads_amount(U)
    basal = parameter(0.25 / T, nonnegative=True)
    gain = parameter(0.75 / T, nonnegative=True)
    process = flow(source=precursor, target=mature,
                   rate=precursor * (basal + gain * activator / (1 * U + activator)),
                   publish_total=True)


precursor = cell.stock(cytosol, "amd1_proenzyme", U)
parts: tuple[Component, ...] = (
    AmdProcessing(precursor=precursor, mature=amd1, activator=inside),
    Access(pool=precursor).named("amd1_precursor_access"),
    synthesis(precursor, 0 * U / T, source="Optional finite precursor cohort."),
    degradation(precursor, 0.1 / T, source="Assume mature AMD1 retirement scale."),
)
start: dict[Stock, Quantity] = {precursor: 0 * U}
