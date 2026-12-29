"""One illustrative cohort of mitochondrial small subunits.

P82664 gene field MRPS10. Assume its supplied cytosolic message persists
over the comparison and competes for the same starts as ALDH2 and ACTB.
The cytosolic and mitochondrial ribosomes never exchange inventories.
All rates, amounts and pooled partners are synthetic.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions import translation as tr
from runs.contributions import l03_mrps33 as m33
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class MRPS10Import(Component):
    source = (
        "R03 P82664 row 353045 (matrix, TAS). Assume import and maturation "
        "as a single transfer with one protein equivalent retained."
    )
    precursor: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    transfer = parameter(0.7 / T, nonnegative=True)
    deliver = flow(source=precursor, target=imported, rate=transfer * precursor)


class SmallSubunitAssembly(Component):
    source = (
        "R03 P82664 row 353048 (GO:0005763, IDA). Model one MRPS10 "
        "and one MRPS33 per particle (human PDB 3J9M chains JB and BC). "
        "Lump both additions at the same unit-pool timescale as the prior 1/T model."
    )
    imported: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    assemble = cycle(
        rate=binding * imported * partner * scaffold,
        per_cycle=[spend(1, imported), spend(1, partner), spend(1, scaffold), form(1, small)],
    )


class MatrixTranslation(Component):
    source = (
        "R03 P82664 row 353029 (mitochondrial translation, NAS). "
        "Assume available large subunits, mitochondrial templates and "
        "energy. Reuse each small subunit for repeated generic products. "
        "Output counts peptide equivalents without specifying identity."
    )
    small: Stock = reads_amount(U)
    material: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    turnover = parameter(0.5 / (U * T), nonnegative=True)
    make = flow(
        source=material, target=peptide,
        rate=turnover * small * material, publish_total=True,
    )


message = cell.stock(cytosol, "mrps10_mrna", U)
engaged = cell.stock(cytosol, "mrps10_ribosomes", U)
precursor = cell.stock(cytosol, "mrps10_precursor", U)
imported = cell.stock(matrix, "mrps10_free", U)
scaffold = cell.stock(matrix, "small_subunits_lacking_mrps10_and_mrps33", U)
# l03_mrps17 adds MRPS17 to that scaffold first, and the assembly below
# now takes the particle that already holds it.
with_s17 = cell.stock(matrix, "small_subunits_lacking_mrps10_and_mrps33_with_mrps17", U)
small = cell.stock(matrix, "mitochondrial_small_subunits", U)
material = cell.stock(matrix, "matrix_translation_material", U)
peptide = cell.stock(matrix, "mitochondrial_translation_products", U)

supply = tr.Translation(
    message=message, free=tr.free, engaged=engaged, product=precursor,
).named("translate_mrps10")
uptake = MRPS10Import(precursor=precursor, imported=imported)
assembly = SmallSubunitAssembly(imported=imported, partner=m33.imported, scaffold=with_s17, small=small)
synthesis = MatrixTranslation(small=small, material=material, peptide=peptide)

class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (supply, uptake, assembly, synthesis,
    SharedDraw(pool=peptide).named("mitochondrial_matrix_mitochondrial_translation_products_shared_draw"),
    # mtIF3 capture in l03_mtif3 and COX1 priming in l03_co1_arrest.
    SharedDraw(pool=small).named("mitochondrial_small_subunit_shared_draw"))
# One scaffold unit awaits a message pulse. Track only newly made material.
start: dict[Stock, Quantity] = {
    message: 0 * U, engaged: 0 * U, precursor: 0 * U, imported: 0 * U,
    # Two peptide-equivalent units preserve initial per-particle output of 1/T.
    scaffold: 1 * U, with_s17: 0 * U, small: 0 * U, material: 2 * U, peptide: 0 * U,
}
