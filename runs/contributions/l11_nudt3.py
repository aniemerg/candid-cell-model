"""PP-InsP4 hydrolysis releases one cytosolic phosphate for GAPDH.

Count six phosphates in substrate and five in product. InsP5 stays in
the tracked cohort. Free phosphate enters the same pool as pump products.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Dipp1(Component):
    source = (
        "O95989 GO:0052840 rows 94681-2 IDA, PP-InsP4 + water to InsP5 "
        "and Pi, positional isomers pooled. doi:10.1002/1873-3468.70394 "
        "Table 3 supports saturable human DIPP1 PP-InsP processing with "
        "Mg available. Do not transplant the 5-IP7 affinity to PP-InsP4. "
        "Assume buffered Mg and water, half response at half a unit pulse "
        "and capacity 1 U/T at unit enzyme, below the 2/T Pi access scale "
        "for a 1 U pool. Absolute abundance and kinetics unknown."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    hydrolyze = cycle(
        rate=turnover * enzyme * substrate / (half + substrate),
        per_cycle=[move(1, substrate, product), form(1, phosphate)], publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_nudt3", U)
substrate = cell.stock(cytosol, "diphosphoinositol_tetrakisphosphate", U)
product = cell.stock(cytosol, "inositol_pentakisphosphate", U)
reaction = Dipp1(enzyme=enzyme, substrate=substrate, product=product, phosphate=phosphate_c)
supply = synthesis(enzyme, 0.1 * U / T, source="Assume steady supply at 1 U Mg-loaded enzyme.")
loss = degradation(enzyme, 0.1 / T, source="Assume 10 T lifetime relative to a short substrate pulse.")
# The DIPP1 hydrolysis here and the DIPP2 hydrolysis in
# l05b_nudt4_ppip4 both draw on the PP-InsP4 pool, so it needs one
# policy, kept with its declaration.
parts: tuple[Component, ...] = (
    reaction, supply, loss,
    Access(pool=substrate).named("pp_insp4_access"),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U, substrate: 0 * U, product: 0 * U}


# NUDT3 (UniProt O95989, RHEA:22384) supplies the cytosol pool read by Dipp1.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "NUDT3", enzyme, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
