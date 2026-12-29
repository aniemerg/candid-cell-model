"""Targeted chain equivalents enter on translation completion. Compare
MOGS input at equal synthesis. Count one released signal per processed
chain. This coarse ordering does not resolve cotranslational timing.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_mogs import glycosylated
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CadherinSignalRemoval(Component):
    source = (
        "Reactome R-HSA-9932162. Human SPC structure S1097276521006006 "
        "supports alternative SEC11A or SEC11C catalytic subunits. Pool "
        "assembled complexes without assigning specificity. Assume 1/T "
        "turnover and 1 U half response as in MOGS. Treat initial N-glycan "
        "installation as rapid and buffered in this limited case."
    )
    enzyme: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    cut = cycle(rate=turnover * enzyme * chain / (1 * U + chain),
                per_cycle=[move(1, chain, product), form(1, signal)], publish_extent=True)


active = cell.stock(cytosol, "er_active_signal_peptidase", U)
nascent = cell.stock(cytosol, "er_signal_intact_cdh1", U)
signal = cell.stock(cytosol, "er_cdh1_signal_peptide", U)
parts: tuple[Component, ...] = (
    CadherinSignalRemoval(enzyme=active, chain=nascent, product=glycosylated, signal=signal),
    synthesis(active, 0.1 * U / T, source="Assume unit steady SPC assembly."),
    degradation(active, 0.1 / T, source="Borrow MOGS illustrative 10 T residence."),
)
start: dict[Stock, Quantity] = {active: 1 * U, nascent: 0 * U, signal: 0 * U}
