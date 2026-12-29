"""Follow the PIGG-positive route, without making it obligatory for all GPI.

Q92643 584777 and 584819-20 (IEA). Human cryo-EM structure
doi:10.1038/s41594-022-00726-6: count assembled PIGK/PIGU/PIGT/PIGS/
GPAA1 activity, not isolated PIGK. Assume a mature supplied protein
precursor per anchor. ER lumen indexed from cytosol as in l12_pigg.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l12_pigg import modified
from runs.contributions import l11_copii as coat
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class AnchorProcessing(Component):
    source = (
        "PMID 19837036, mammalian cell PGAP5 transport study. Resolve "
        "removal of ethanolamine phosphate on mannose two before efficient "
        "export. Other remodeling and receptor capture assumed permissive. "
        "Use l12_pigg transfer scale and 1 T trimming at unit enzyme."
    )
    complex_pool: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    linked: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    pgap5: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    removed: Stock = reads_amount(U)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    trimming = parameter(1 / (U * T), nonnegative=True)
    attach = cycle(rate=transfer * complex_pool * precursor * anchor,
                   per_cycle=[spend(1, precursor), spend(1, anchor), form(1, linked), form(1, signal)],
                   publish_extent=True)
    trim = cycle(rate=trimming * pgap5 * linked,
                 per_cycle=[spend(1, linked), form(1, ready), form(1, removed)])


complex_pool, precursor, linked, signal, pgap5, ready, removed, loaded, outbound, arrived = (
    cell.stock(cytosol, "gpi_" + name, U)
    for name in ("er_gpit", "er_precursor", "er_linked", "cleaved_signal", "er_pgap5",
                 "er_ready", "removed_etnp", "copii", "outbound", "golgi")
)
processing = AnchorProcessing(complex_pool=complex_pool, precursor=precursor, anchor=modified,
                              linked=linked, signal=signal, pgap5=pgap5, ready=ready, removed=removed)
transport = coat.Budding(cargo=ready, capacity=coat.free, loaded=loaded,
                         outbound=outbound, arrived=arrived).named("gpi_export")
parts: tuple[Component, ...] = (processing, transport) + tuple(
    part for stock in (complex_pool, pgap5)
    for part in (synthesis(stock, 0.1 * U / T, source="Balanced active supply at 1 U."),
                 degradation(stock, 0.1 / T, source="Borrow 10 T lifetime from l12_pigg."))
)
# Added client absent by default, so existing anchor pulse remains independently observable.
start: dict[Stock, Quantity] = {
    complex_pool: 1 * U, pgap5: 1 * U, precursor: 0 * U, linked: 0 * U, signal: 0 * U,
    ready: 0 * U, removed: 0 * U, loaded: 0 * U, outbound: 0 * U, arrived: 0 * U,
}
