"""P54289. PMID 35462614 supports ADAM17-dependent maturation
of alpha2delta1 predominantly at the Golgi. Select that fraction
and exclude surface processing. One cut gives a single associated
alpha2/delta pair. Reuse the competent subunit pool of l01_cacnb2.
This is an auxiliary protein. The assembled alpha1 pore carries Ca.

At equal Golgi precursor and pore supply vary active protease.
Compare Cav2.1 and Cav2.3 delivery and PMCA demand at matched
opening drive. Count the precursor, free processed auxiliary and
one pair per partnered channel, including inactive states.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cacnb2 import auxiliary
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GolgiDeltaProcessing(Component):
    source = (
        "Count available Golgi ADAM17-dependent cleavage sites only, "
        "separate from surface shedding. Assume effective direct "
        "conversion with 1 U midpoint and 1/T saturated turnover, "
        "comparable to channel assembly at unit partners. Buffer water."
    )
    protease: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    processed: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    cut = flow(source=precursor, target=processed,
               rate=turnover * protease * precursor / (half + precursor), publish_total=True)


enzyme = cell.stock(cytosol, "golgi_active_adam17", U)
precursor = cell.stock(cytosol, "golgi_pro_cacna2d1", U)
parts: tuple[Component, ...] = (
    GolgiDeltaProcessing(protease=enzyme, precursor=precursor, processed=auxiliary),
    synthesis(enzyme, 0 * U / T, source="Optional mature Golgi protease delivery."),
    degradation(enzyme, 0.05 / T, source="Borrow l11_epgn ADAM17 20 T lifetime."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, precursor: 0 * U}
