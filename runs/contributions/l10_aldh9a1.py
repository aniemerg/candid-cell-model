"""Feed the carnitine precursor pool from a trimethylaminobutyraldehyde pulse.

P49189 GO:0047105 and GO:0005829. Human ALDH9A1 biochemical study
PMCID PMC6487263 supports the TMABAL substrate with NAD+. Represent
the competent cytosolic population and a single aldehyde, with water
and protons buffered. Compare added substrate at fixed 2-oxoglutarate,
tracking BBOX1 conversion and the same NADH used by LDH4.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l03_bbox1 import precursor
from runs.contributions.l06_ldh4 import nad, nadh
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BetainePrecursorOxidation(Component):
    source = (
        "Assume net oxidation with saturable aldehyde and low free NAD+. "
        "Half occupancy at 0.5 U aldehyde and one T turnover at saturation "
        "with 1 U NAD+ are synthetic, comparable to the LDH interval."
    )
    enzyme: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    half = parameter(0.5 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * T), nonnegative=True)
    oxidize = cycle(
        rate=activity * enzyme * oxidized * aldehyde / (half + aldehyde),
        per_cycle=[spend(1, aldehyde), spend(1, oxidized), form(1, product), form(1, reduced)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_aldh9a1", U)
tmabal = cell.stock(cytosol, "trimethylaminobutyraldehyde", U)
reaction = BetainePrecursorOxidation(enzyme=active, aldehyde=tmabal, product=precursor,
                                     oxidized=nad, reduced=nadh)
# No additional substrate pulse in the reference condition.
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, tmabal: 0 * U}
