"""Human-GEM 2.2.0 MAR05124, Q96DW6. PMID 27476175 supports
glycine transport by reconstituted human SLC25A38. Select reversible
uniport as in the GEM, without asserting a native counter-substrate.
doi:10.1038/s41467-025-56130-3 implicates mitochondrial PLP and
SHMT2 in cellular glycine changes. Hold PLP availability permissive
and separate the transport hypothesis from those indirect effects.

At equal cytosolic input vary inserted carrier and compare glycyl-tRNA
charging with GLDC and ALAS2 use. Each matrix entry removes one
cytosolic glycine, distinct from l03_grin1 extracellular glycine.
Count both pools with SHMT, cleavage, ALA and charging extents.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l03_aadat import glycine as matrix_gly
from runs.contributions.l05_shmt1 import glycine
from runs.contributions.l08_glut1 import downhill
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixGlycineEntry(Component):
    source = (
        "Assume rapid outer membrane transit, equal volumes and dilute "
        "passive exchange. Match unit GLDC loading at 1 U carrier and "
        "1 U difference. Permit four matrix pools per T across unit "
        "cleavage, condensation, SHMT and export demands."
    )
    carrier: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    limit = parameter(4 / T, nonnegative=True)
    access = share(inner, capacity=limit * inner, grant=proportional)
    permeability = parameter(1 / (U * T), nonnegative=True)
    entry = flow(source=cyt, target=inner,
                 rate=permeability * carrier * downhill.of(cyt, inner), publish_total=True)
    release = flow(source=inner, target=cyt,
                   rate=permeability * carrier * downhill.of(inner, cyt), publish_total=True)


active = cell.stock(matrix, "inserted_slc25a38", U)
parts: tuple[Component, ...] = (
    MatrixGlycineEntry(carrier=active, cyt=glycine, inner=matrix_gly),
    synthesis(active, 0 * U / T, source="Optional mature inner membrane cohort."),
    degradation(active, 0.1 / T, source="Borrow SFXN1 10 T mean residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
