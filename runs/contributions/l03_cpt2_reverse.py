"""Human-GEM MAR02630 P23786. Retain forward unloading in
l03_bbox1. Resolve opposing transfer with matrix-facing CPT2.
PMID 8598540 rat liver recombinant CPT2 apparent Km for carnitine
950 and palmitoyl-CoA 34 micromolar. Use the reverse direction as
evidence, without assigning these affinities to human matrix pools.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_bbox1 import cpt2, inner, ester_m, acyl_m, coa
from runs.contributions.l09_turnover import Access
from runs.protein_turnover import degradation, synthesis


class MatrixCarnitineAcylation(Component):
    source = (
        "Assume dilute substrates and equal coefficients with the "
        "existing forward request as a neutral equilibrium comparison. "
        "No membrane transport or extra CoA during transfer."
    )
    enzyme: Stock = reads_amount(U)
    acyl: Stock = reads_amount(U)
    carnitine: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    load = cycle(rate=k * enzyme * acyl * carnitine,
                 per_cycle=[move(1, acyl, free), move(1, carnitine, ester)], publish_extent=True)


# Mathieson PMID 29449567 Data 2 row 1021 nondividing hepatocytes.
# Assume 10 min/T locally for mean 109.022 and 109.963 h.
loss = 0.693147 / (109.4925 * 6 * T)
parts: tuple[Component, ...] = (
    MatrixCarnitineAcylation(enzyme=cpt2, acyl=acyl_m, carnitine=inner, ester=ester_m, free=coa),
    Access(pool=acyl_m).named("matrix_palmitoyl_coa_access"),
    synthesis(cpt2, loss * (1 * U), source="Balance existing unit matrix CPT2."),
    degradation(cpt2, loss, source="Hepatocyte half-life proxy above."),
)
# Raise matrix carnitine at matched C16 supply and compare VLCAD.
# Each reverse turn frees one CoA and retains C16 on carnitine.
start: dict[Stock, Quantity] = {}
