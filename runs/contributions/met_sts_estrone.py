"""ER steroid sulfatase liberates estrone and luminal sulfate.

Assume the mature luminal calcium-loaded STS of l11_sts. Each
cleavage retains one C18 steroid and transfers one sulfate to the
shared ER luminal pool. Assume free estrone rapidly leaves the lumen.
Estrone sulfate occupancy competes with DHEA sulfate. Do not apply
a DHEA sulfate assay midpoint to the alternative substrate.
Use a restricted luminal cohort. Delivery of the charged ester from
the cytosolic OATP product is unresolved.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l11_sts import enzyme
from runs.contributions.l11_sts import sulfate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion31055(Component):
    source = (
        "RHEA:31055. P08842, PMID 9252398. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    conjugate: Stock = reads_amount(U)
    estrone: Stock = reads_amount(U)
    sulfate: Stock = reads_amount(U)
    bound_31055: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * conjugate,
        per_cycle=[move(1, enzyme, bound_31055), spend(1, conjugate)],
    )
    release = cycle(
        rate=off * bound_31055,
        per_cycle=[move(1, bound_31055, enzyme), form(1, conjugate)],
    )
    convert = cycle(
        rate=turnover * bound_31055,
        per_cycle=[
            move(1, bound_31055, enzyme),
            form(1, estrone),
            form(1, sulfate),
        ],
        publish_extent=True,
    )


conjugate = cell.stock(cytosol, "er_luminal_estrone_3_sulfate", U)
estrone = cell.stock(cytosol, "estrone", U)
bound_31055 = cell.stock(cytosol, "sts_estrone_bound_conjugate_31055", U)
parts: tuple[Component, ...] = (
    Conversion31055(
        enzyme=enzyme, conjugate=conjugate, estrone=estrone,
        sulfate=sulfate, bound_31055=bound_31055,
    ).named("met_sts_estrone_31055"),
    Access(pool=bound_31055, ceiling=4 / T).named("met_sts_estrone_31055_bound_access"),
)
start: dict[Stock, Quantity] = {
    conjugate: 0 * U,
    estrone: 0 * U,
    bound_31055: 0 * U,
}
