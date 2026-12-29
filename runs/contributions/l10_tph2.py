"""Q8IWU9 RHEA:16709. Conditional serotonergic cytosolic cohort.

UniProt gives human TPH2 L-tryptophan Km 41.3 µM and specific Vmax
833 nmol/min/mg (PMID 17905754). Assume 100 µM/U for this substrate,
making the apparent midpoint 0.413 U. No mass-specific Vmax conversion.
WARS1 and TPH2 use the same tryptophan. Each TPH2 turnover supplies
one DDC substrate while converting one BH4 to its 4a-hydroxyl form.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l05_spr import bh4, carbinolamine
from runs.contributions.l06_wars1 import trp
from runs.contributions.l09_ddc import htp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TryptophanHydroxylation(Component):
    source = (
        "Count iron-loaded active TPH2. Assume independent substrate "
        "occupancy with 1 U oxygen and BH4 midpoints, 1/T turnover "
        "and complete coupling. Omit pterin recycling during the pulse."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidant: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    hydroxylate = cycle(
        rate=turnover * enzyme * substrate / (0.413 * U + substrate)
        * reduced / (1 * U + reduced) * oxidant / (1 * U + oxidant),
        per_cycle=[move(1, substrate, product), move(1, reduced, spent), spend(1, oxidant)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_tph2", U)
reaction = TryptophanHydroxylation(
    enzyme=active, substrate=trp, reduced=bh4, oxidant=oxygen, product=htp, spent=carbinolamine,
)
parts: tuple[Component, ...] = (
    reaction, Access(pool=trp).named("cytosolic_trp_access"),
    synthesis(active, 0 * U / T, source="Optional neuronal TPH2 cohort."),
    degradation(active, 0.1 / T, source="Borrow PAH active lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
