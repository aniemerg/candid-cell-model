"""DR1 leader scanning with limited PRRC2C.

PMID 36869665, HeLa ribosome profiling and human DR1 leader reporters.
The family perturbation supports net promotion of downstream translation.
Assume Q9Y520 alone can supply this function. Collapse multiple upstream
starts into one competing outcome. Ignore reinitiation and readthrough of
the main start. Compare DR1 production and ribosome time unavailable to
ACTB at equal optional DR1 message input.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class LeaderChoice(Component):
    source = (
        "Reserve one whole ribosome set during scanning. Assume rapid "
        "PRRC2C exchange at 0.25 U half effect and a 20 to 80 percent "
        "bypass range. Split a fixed 2/T scan exit. Borrow shared "
        "message loading and main ORF turnover, assume fourfold faster "
        "upstream completion. Short peptides leave the inventory."
    )
    factor: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    scan: Stock = reads_amount(U)
    upstream: Stock = reads_amount(U)
    main: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    decision = parameter(2 / T, nonnegative=True)
    short = parameter(4 / T, nonnegative=True)
    full = parameter(1 / T, nonnegative=True)
    half = parameter(0.25 * U, nonnegative=True)
    basal = parameter(0.2, within=(0, 1))
    gain = parameter(0.75, within=(0, 1))
    bypass = basal + (1 - basal) * gain * factor / (half + factor)
    access = share(scan, capacity=decision * scan, grant=proportional)
    load = flow(source=free, target=scan, rate=loading * message * free)
    stop_early = flow(source=scan, target=upstream, rate=decision * scan * (1 - bypass))
    proceed = flow(source=scan, target=main, rate=decision * scan * bypass)
    recycle = flow(source=upstream, target=free, rate=short * upstream, publish_total=True)
    complete = cycle(rate=full * main, per_cycle=[move(1, main, free), form(1, product)],
                     publish_extent=True)


factor, message, inactive, scan, upstream, main, product = (
    cell.stock(cytosol, name, U) for name in (
        "active_prrc2c", "dr1_message", "dr1_short_tail", "dr1_scanning",
        "dr1_upstream_engaged", "dr1_main_engaged", "dr1_protein",
    )
)
parts: tuple[Component, ...] = (
    LeaderChoice(factor=factor, message=message, free=tr.free, scan=scan,
                 upstream=upstream, main=main, product=product),
    tr.MessageDecay(message=message, inactive=inactive).named("dr1_decay"),
    synthesis(factor, 0.0125 * U / T, source="Assume steady supply at half-effect abundance."),
    degradation(factor, 0.05 / T, source="Assume 20 T mean residence of scanning cofactor."),
    degradation(product, 0.05 / T, source="Assume same lifetime for DR1."),
)
start: dict[Stock, Quantity] = {
    factor: 0.25 * U, message: 0 * U, inactive: 0 * U, scan: 0 * U,
    upstream: 0 * U, main: 0 * U, product: 0 * U,
}
