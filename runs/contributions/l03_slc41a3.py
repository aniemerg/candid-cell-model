"""Q96GZ6 RHEA:66616. PMID 27302215 reported Na-dependent
mitochondrial Mg efflux in HEK293 and 60% greater extrusion on
overexpression. Use the coupling direction. Neither absolute
flux nor a two-sodium stoichiometry follows from that percentage.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_pdpr import mg
from runs.contributions.l07_slc41a1 import MagnesiumExchange, mg_in, sodium_in
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixMagnesiumExchange(MagnesiumExchange):
    source = (
        "Use the curated 1 Mg for 2 Na ratio. Borrow symmetric "
        "surface exchanger law with 0.05 U/T per unit carrier at "
        "unit Mg and 3 U Na. Assume fast IMS equilibration and "
        "equal effective volumes. Reverse flux is illustrative."
    )


active = cell.stock(matrix, "inserted_slc41a3", U)
sodium = cell.stock(matrix, "sodium", U)
route = MatrixMagnesiumExchange(carrier=active, ni=sodium, no=sodium_in, mi=mg, mo=mg_in)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional inner membrane cohort."),
    degradation(active, 0.05 / T, source="Borrow SLC41A1 residence of 20 T."),
)
# Start with no added matrix sodium. Compare PDP1 access to Mg
# and Na/K pump substrate at equal APC1 input. Each net matrix
# Mg export adds two matrix Na and preserves transmembrane charge.
start: dict[Stock, Quantity] = {active: 0 * U, sodium: 0 * U}
