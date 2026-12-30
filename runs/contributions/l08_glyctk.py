"""Follow a GRHPR-derived D-glycerate pulse into mitochondria.

Q8IVS8 GO:0008887, RHEA:23516 for ATP and ADP accounting. Human
localization evidence (PMID 41330740) favors functional mitochondrial
GLYCTK. Leave product position unresolved here and retain matrix
phosphoglycerate pending evidence for its fate and transport.
Compare adenine exchange with and without net glycerate delivery.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l06_grhpr import product as glycerate
from runs.contributions.l10_exchange import adp_m, atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixGlycerate(Component):
    source = (
        "Assume net uptake down an initial inward gradient with unspecified "
        "carrier and a 2 T delivery delay. Ignore return during this pulse. "
        "Use a low-load kinase approximation with buffered protons and "
        "illustrative 1 T turnover at 1 U enzyme and 1 U ATP."
    )
    enzyme: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    phosphorylated: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    uptake = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # GLYCTK Q8IVS8, human apparent Km 0.1 mM for D-glycerate, PMID 20949620.
    # Assume 1000 micromolar per U for d_glycerate. Retain the original low-substrate slope.
    apparent_glyctk_inside = parameter(0.1 * U, within=(1e-8, 100000))
    enter = flow(source=outside, target=inside, rate=uptake * outside)
    convert = cycle(
        rate=(transfer * enzyme * inside * atp)
                 * apparent_glyctk_inside / (apparent_glyctk_inside + inside),
        per_cycle=[move(1, inside, phosphorylated), move(1, atp, adp)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_glyctk", U)
inside = cell.stock(matrix, "d_glycerate", U)
product = cell.stock(matrix, "phosphoglycerate", U)
reaction = MatrixGlycerate(enzyme=active, outside=glycerate, inside=inside,
                           phosphorylated=product, atp=atp_m, adp=adp_m)
supply = synthesis(active, 0.05 * U / T, source="Assume delivery matching GRHPR supply.")
loss = degradation(active, 0.05 / T, source="Reuse GRHPR mean lifetime of 20 T.")
parts: tuple[Component, ...] = (reaction, supply, loss)
# Start before the hydroxypyruvate pulse. GRHPR extents sum to both
# glycerate stocks plus matrix product, with one ADP per product.
start: dict[Stock, Quantity] = {active: 1 * U, inside: 0 * U, product: 0 * U}


# GLYCTK (UniProt Q8IVS8, RHEA:23516) supplies the matrix pool read by MatrixGlycerate.
# Combine matrix entry and maturation into one effective transit. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "GLYCTK", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
