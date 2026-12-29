"""A translated mitochondrial cyclase acts on D-glutamate only.

RHEA:22360 has no nucleotide substrate. Neither L-glutamate nor the
L-5-oxoproline used by OPLAH participates. Matrix D-glutamate plus
5-oxo-D-proline stays constant. Translation competes for free ribosomes.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class MatrixCyclase(Component):
    source = (
        "Q7Z3D6 rows 506975-6 ISS. PMID 30003876 purified mammalian "
        "DGLUCY, dimer and stereospecific conversion in both directions. "
        "Assume the Mn-permissive forward-only regime observed in vitro, "
        "buffered water. Count committed subunit pairs after rapid matrix "
        "import. Assume 1 T assembly, then 1 T clearance at 1 U active "
        "dimer, without inferring an endogenous D-amino-acid pool."
    )
    precursor: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    maturation = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(
        rate=maturation * precursor / 2,
        per_cycle=[spend(2, precursor), form(1, enzyme)], publish_extent=True,
    )
    cyclize = flow(
        source=substrate, target=product, rate=activity * enzyme * substrate, publish_total=True,
    )


message = cell.stock(cytosol, "dglucy_mrna", U)
engaged = cell.stock(cytosol, "dglucy_ribosomes", U)
precursor = cell.stock(cytosol, "dglucy_precursor", U)
active = cell.stock(matrix, "active_dglucy_dimer", U)
substrate = cell.stock(matrix, "d_glutamate", U)
product = cell.stock(matrix, "5_oxo_d_proline", U)
production = tr.Translation(
    message=message, free=tr.free, engaged=engaged, product=precursor,
).named("translate_dglucy")
reaction = MatrixCyclase(precursor=precursor, enzyme=active, substrate=substrate, product=product)
loss = degradation(active, 0.05 / T, source="Assume 20 T dimer lifetime relative to assembly.")
parts: tuple[Component, ...] = (production, reaction, loss)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (message, engaged, precursor, active, substrate, product)
}
