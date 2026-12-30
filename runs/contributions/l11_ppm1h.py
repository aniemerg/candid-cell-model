"""Optional pulse of prephosphorylated GDP-bound Rab35.

Compare catalytic activity with or without PPM1H at fixed Rab input.
The restored pool can engage l11_tbc1d10b.switch.activate and compete
for free GTP. Include the initial phosphoprotein in the Rab35 balance.
One phosphate released per restoration, independent of the bound GDP.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_tbc1d10b import inactive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Rab35Restoration(Component):
    source = (
        "R03 Q9ULR3 row 756118 (IMP). doi:10.7554/eLife.50416, cellular "
        "Rab phosphorylation assays. Borrow the effect on Rab35, with "
        "direct turnover and access to GDP-bound Rab35 as hypotheses. "
        "Assume phosphorylation prevents productive DENND1A exchange "
        "until removal, with rapid return to the same endosomal cohort. "
        "Water and catalytic metals buffered. Use a one-T restoration "
        "time at unit enzyme, comparable to the downstream Rab switch."
    )
    enzyme: Stock = reads_amount(U)
    restricted: Stock = reads_amount(U)
    restored: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    remove = cycle(
        rate=activity * enzyme * restricted,
        per_cycle=[move(1, restricted, restored), form(1, phosphate)],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_ppm1h", U)
restricted = cell.stock(cytosol, "phospho_rab35_gdp", U)
reaction = Rab35Restoration(enzyme=enzyme, restricted=restricted, restored=inactive, phosphate=phosphate_c)
supply = synthesis(enzyme, 0.1 * U / T, source="Assume supply balancing retirement at 1 U.")
loss = degradation(enzyme, 0.1 / T, source="Illustrative ten-T lifetime for accessible PPM1H.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 1 * U, restricted: 0 * U}


# PPM1H (UniProt Q9ULR3, RHEA:20629) supplies the cytosol pool read by Rab35Restoration.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "PPM1H", enzyme, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
