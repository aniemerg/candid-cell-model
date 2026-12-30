"""Intermembrane-facing RDH13 can weakly oxidize all-trans-retinol.

PMID 18039331, purified enzyme apparent retinol Km 3 micromolar.
Use the 10 micromolar/U scale of l03_rdh13 to obtain 0.3 U. The
reported oxidation and reduction capacities are approximately 5
and 230 nmol/min/mg. Borrow only their ratio, applying 5/230 to
the 1/T illustrative reduction maximum for a weak oxidative reference.
Assume a 1 U NADP+ midpoint. The two assay conditions do not determine
a thermodynamic equilibrium. Treat this as a short net flux comparison.

As for the reduction arm, the active sites face the intermembrane
space. Assume rapid retinoid partition and cofactor access from the
cytosol. Do not draw on matrix NADP+. Bound substrate competes with
retinal reduction. Release the same all-trans-aldehyde pool used by
other retinoid enzymes. The matrix inventory indexes the membrane
complex, without indicating transport of retinol into the matrix.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 0.1 of
the reference turnover, giving 0.002173913043/T, and escape at 1
times turnover. Use the assay midpoint (0.3 U).
Capture uses (off + turnover) / midpoint in 1/(U T), preserving the
chosen half-response for an isolated branch with saturating partners.
Shared access limits and competing substrates can shift this response.
The apparent midpoint does not fix microscopic binding or tissue flux. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_rdh13 import active as enzyme
from runs.contributions.l05_txnrd1 import nadp
from runs.contributions.l05_txnrd1 import nadph
from runs.contributions.l08_hsd17b13 import retinal
from runs.contributions.l11_rbp1 import retinol as alcohol
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Conversion18039331(Component):
    source = (
        "PMID:18039331. Q8NBN7, human RDH13. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    nadp: Stock = reads_amount(U)
    retinal: Stock = reads_amount(U)
    nadph: Stock = reads_amount(U)
    bound_18039331: Stock = reads_amount(U)
    midpoint = parameter(0.3 * U, within=(0.000001, 1000))
    off = parameter(0.002173913043 / T, nonnegative=True)
    turnover = parameter(0.002173913043 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=(off + turnover) / midpoint * enzyme * alcohol,
        per_cycle=[move(1, enzyme, bound_18039331), spend(1, alcohol)],
    )
    release = cycle(
        rate=off * bound_18039331,
        per_cycle=[move(1, bound_18039331, enzyme), form(1, alcohol)],
    )
    convert = cycle(
        rate=turnover * bound_18039331 * nadp / (half + nadp),
        per_cycle=[
            move(1, bound_18039331, enzyme),
            spend(1, nadp),
            form(1, retinal),
            form(1, nadph),
        ],
        publish_extent=True,
    )


bound_18039331 = cell.stock(matrix, "rdh13_oxidation_bound_alcohol_18039331", U)
parts: tuple[Component, ...] = (
    Conversion18039331(
        enzyme=enzyme, alcohol=alcohol, nadp=nadp,
        retinal=retinal, nadph=nadph, bound_18039331=bound_18039331,
    ).named("met_rdh13_oxidation_18039331"),
    Access(pool=bound_18039331, ceiling=4 / T).named("met_rdh13_oxidation_18039331_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_18039331: 0 * U,
}
