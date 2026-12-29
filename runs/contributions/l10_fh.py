"""Human-GEM MAR04408. Select cytosolic P07954 sites only.
ASL and adenylosuccinate cleavage supply fumarate. Malate feeds ME1,
MDH1 and mitochondrial exchange. Count one C4 dicarboxylate per turn
with buffered water. In the isolated unsupply-limited pair the net
rate changes sign at malate/fumarate = 4.4 with equal volume scaling.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import move
from runs.contributions.l03_slc25a1 import malate_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_impdh1 import fumarate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FumarateHydration(Component):
    source = (
        "doi:10.3184/146867816X14446664644428 reports apparent ratio "
        "4.4 at 25 C, pH 7.3. Borrow without ionic strength correction. "
        "Assume matched 1 U occupancy scales and maximal hydration "
        "of 1/T per site in active tetramers."
    )
    enzyme: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    hydrated: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    ratio = parameter(4.4, within=(0.001, 1000))
    _scale = turnover * enzyme / (1 * U + acid + hydrated)
    hydrate = cycle(rate=_scale * acid, per_cycle=[move(1, acid, hydrated)], publish_extent=True)
    dehydrate = cycle(rate=_scale * hydrated / ratio,
                      per_cycle=[move(1, hydrated, acid)], publish_extent=True)


active = cell.stock(cytosol, "cytosolic_fh_sites", U)
reaction = FumarateHydration(enzyme=active, acid=fumarate, hydrated=malate_c)
parts: tuple[Component, ...] = (
    reaction,
    Access(pool=fumarate).named('cytosolic_fumarate_access'),
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, }
