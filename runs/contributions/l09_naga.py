"""A second GalNAc input for the existing lysosomal export route.

R03 P17050 row 185833 (IDA), PMID 19683538, recombinant human NAGA
structure and activity. Select terminal alpha-GalNAc on glycopeptides,
distinct from beta-linked GM2. Only one terminal cut per tracked chain.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_gm2a import released
from runs.contributions.l08_zinc import lysosome
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Unmasking(Component):
    source = (
        "P17050 GO:0008456. Count active dimers in a permissive lumen. "
        "Use saturable hydrolysis so excess cargo queues at finite enzyme "
        "abundance. Assume 1 U half-load and 1/T maximum per dimer for "
        "comparison with GALK2 over 4 T. No calibration to artificial substrates."
    )
    enzyme: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    free_sugar: Stock = reads_amount(U)
    capacity = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.0001, 10000))
    cut = cycle(
        rate=capacity * enzyme * capped / (capped + half),
        per_cycle=[spend(1, capped), form(1, exposed), form(1, free_sugar)],
        publish_extent=True,
    )


enzyme = cell.stock(lysosome, "active_naga_dimers", U)
capped = cell.stock(lysosome, "alpha_galnac_glycopeptides", U)
exposed = cell.stock(lysosome, "naga_exposed_glycopeptides", U)
unmask = Unmasking(enzyme=enzyme, capped=capped, exposed=exposed, free_sugar=released)
parts: tuple[Component, ...] = (
    unmask,
    synthesis(enzyme, 0.1 * U / T, source="Assume mature dimer delivery balances loss at 1 U."),
    degradation(enzyme, 0.1 / T, source="Borrow the assumed 10 T Hex B lifetime."),
)
# Finite illustrative pulse. Capped plus exposed remains constant.
# Each exposed chain adds one GalNAc to the common salvage pathway.
start: dict[Stock, Quantity] = {enzyme: 1 * U, capped: 0.25 * U, exposed: 0 * U}
