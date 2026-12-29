"""A GABA-producing state can supply the mitochondrial GABA pool.

R03 Q99259 row 634042 IDA and RHEA:17785. Use the same cytosolic
glutamate as vesicle filling and glutathione synthesis, under their shared
allocation. GABA joins the pool accessible to surface transport. Enzyme
coexpression is optional. No secretion, signaling or specific cell type.

The l01_abat entry rule supplies the matrix. PMC12236812 supports
sideroflexin-dependent uptake, whereas PMID 38945283 found no GABA
transport by isolated human AGC isoforms. Leave that lumped route as
the single owner without assigning an exclusive carrier.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l08_taut import inside as gaba
from runs.contributions.l08_vglut1 import glutamate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlutamateDecarboxylation(Component):
    source = (
        "Q99259 GO:0004351. PLP-loaded GAD1 releases one CO2 per GABA. "
        "Buffer protons and assume 1/T clearance at 1 U active enzyme, "
        "comparable to VGLUT1 loading at unit luminal acid."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    co2: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    convert = cycle(
        rate=activity * enzyme * substrate,
        per_cycle=[spend(1, substrate), form(1, product), form(1, co2)],
        publish_extent=True,
    )


gad1 = cell.stock(cytosol, "active_gad1", U)
production = GlutamateDecarboxylation(enzyme=gad1, substrate=glutamate, product=gaba, co2=gas)
supply = synthesis(gad1, 0 * U / T, source="No new synthesis in the supplied protein pulse.")
loss = degradation(gad1, 0.1 / T, source="Assume slow loss with 10 T mean residence.")
parts: tuple[Component, ...] = (production, supply, loss)
# Supply active GAD1 explicitly to represent the selected state.
start: dict[Stock, Quantity] = {gad1: 0 * U}
