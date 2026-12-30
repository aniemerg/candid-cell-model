"""ENOSF1 can receive the opened lactone from cytosolic L-fucose oxidation.

Use the Mg-loaded mitochondrial enzyme and assume matrix access.
PMID 24697329 reports apparent Km 0.2 mM for L-fuconate. The 3 mM
value concerns L-galactonate. Assume 1 mM/U for the accessible acid.
Follow opening of L-fucono-1,5-lactone from l10_hsd17b14 into free
L-fuconate. Lump rearrangement and hydrolysis at 0.1/T. Use a separate
first-order net delivery term into the matrix. Both are conditional
estimates. No specific carrier or endogenous matrix supply is known
from the enzyme assay. Keep all six carbons through dehydration,
buffer water and do not charge NAD+ a second time.
Assume net matrix entry at 0.025/T after cytosolic opening.

Use the reported substrate midpoint.
Turnover in 1/T is illustrative. No mapping of T to seconds or
absolute catalytic capacity is inferred. Assume a short conditional
input with effective maturation included in each active site.
Initial amounts of new stocks are unspecified and default to zero.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l10_hsd17b14 import lactone
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FuconateDelivery(Component):
    source = (
        "Q9BPX1, PMC11293516 supports the lactone. Both opening and "
        "entry use synthetic rates in 1/T under a matrix sink."
    )
    precursor: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    opening = parameter(0.1 / T, nonnegative=True)
    delivery = parameter(0.025 / T, nonnegative=True)
    open_ring = flow(source=precursor, target=outside, rate=opening * precursor)
    enter = flow(source=outside, target=inside, rate=delivery * outside, publish_total=True)


class ENOSF1Activity(Component):
    source = (
        "Q7L5Y1, RHEA:22772. Use a 0.2 U apparent substrate midpoint "
        "and assume 1/T maximum turnover per active site."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    half = parameter(0.2 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    convert = cycle(
        rate=turnover * enzyme * substrate / (half + substrate),
        per_cycle=[move(1, substrate, product)],
        publish_extent=True,
    )


enzyme = cell.stock(matrix, "active_enosf1", U)
outside = cell.stock(cytosol, "l_fuconate", U)
substrate = cell.stock(matrix, "l_fuconate", U)
product = cell.stock(matrix, "two_dehydro_three_deoxy_l_fuconate", U)
parts: tuple[Component, ...] = (
    FuconateDelivery(precursor=lactone, outside=outside, inside=substrate),
    ENOSF1Activity(
        enzyme=enzyme, substrate=substrate, product=product,
    ).named("met_enosf1_activity"),
    synthesis(enzyme, 0 * U / T, source="Conditional active population without replenishment."),
    degradation(enzyme, 0.02 / T, source="Assume 50 T active residence."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, outside: 0 * U, substrate: 0 * U, product: 0 * U}
