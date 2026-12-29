"""Compare active versus inactive INPP4B at 1 U PI(3,4)P2.

Follow recruitment of AP5-SPG11-SPG15 at fixed Rag inputs. With no
other added patch cohort, residual substrate plus free and held patches
counts the initial lipid pulse. Each newly available patch releases
one phosphate. The phagophore PI3P pool remains distinct.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_spg11 import patch
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LateEndosomalPhosphatase(Component):
    source = (
        "O15327 rows 35009–10 (EXP), RHEA:17193. Human cell imaging "
        "doi:10.1038/s41467-021-23241-6 supports PI(3,4)P2 hydrolysis "
        "on late endosomes. Assume a single limiting PI3P headgroup "
        "per accessible SPG11 patch, buffered water and low occupancy. "
        "At 1 U active enzyme use 1/T, matching illustrative SPG11 release."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    accessible: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    hydrolyze = cycle(
        rate=activity * active * substrate,
        per_cycle=[spend(1, substrate), form(1, accessible), form(1, phosphate)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "late_endosomal_inpp4b", U)
pi34p2 = cell.stock(cytosol, "late_endosomal_pi34p2", U)
reaction = LateEndosomalPhosphatase(
    active=active, substrate=pi34p2, accessible=patch, phosphate=phosphate_c,
)
supply = synthesis(active, 0.05 * U / T, source="Pool delivery and recruitment at 1 U enzyme.")
loss = degradation(active, 0.05 / T, source="Assume slow turnover over a 4 T pulse.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, pi34p2: 0 * U}
