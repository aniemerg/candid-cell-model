"""CAT2B sites can exchange L-homoarginine with the adjacent fluid.

PMID 28684763, apparent L-homoarginine Km 0.523 mM. Map at 0.1 mM/U
as for L-arginine in l08_cat2, giving 5.23 U. Assume the surface CAT2B
population is available to this homologue. Occupancy can limit arginine
delivery to its tRNA synthetase. Use equal accessible volumes, symmetric
rates and a 1/T reference. Ignore voltage and trans-stimulation. The
longer side chain remains intact and cannot supply ordinary free
arginine in this route. No supply of the homologue is inferred.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 0.5 of
the reference turnover, giving 0.5/T, and escape at 1
times turnover. Use the assay midpoint (5.23 U).
Capture uses (off + turnover) / midpoint in 1/(U T), preserving the
chosen half-response for an isolated branch with saturating partners.
Shared access limits and competing substrates can shift this response.
The apparent midpoint does not fix microscopic binding or tissue flux. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_cat2 import surface as enzyme
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion28684763(Component):
    source = (
        "PMID:28684763. P52569 human CAT2 homoarginine uptake. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    hom_out: Stock = reads_amount(U)
    hom_in: Stock = reads_amount(U)
    bound_28684763: Stock = reads_amount(U)
    midpoint = parameter(5.23 * U, within=(0.000001, 1000))
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=(off + turnover) / midpoint * enzyme * hom_out,
        per_cycle=[move(1, enzyme, bound_28684763), spend(1, hom_out)],
    )
    release = cycle(
        rate=off * bound_28684763,
        per_cycle=[move(1, bound_28684763, enzyme), form(1, hom_out)],
    )
    convert = cycle(
        rate=turnover * bound_28684763,
        per_cycle=[
            move(1, bound_28684763, enzyme),
            form(1, hom_in),
        ],
        publish_extent=True,
    )


class Conversion28684763Reverse(Component):
    source = (
        "PMID:28684763. P52569 human CAT2 homoarginine uptake. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    hom_in: Stock = reads_amount(U)
    hom_out: Stock = reads_amount(U)
    bound_28684763_back: Stock = reads_amount(U)
    midpoint = parameter(5.23 * U, within=(0.000001, 1000))
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=(off + turnover) / midpoint * enzyme * hom_in,
        per_cycle=[move(1, enzyme, bound_28684763_back), spend(1, hom_in)],
    )
    release = cycle(
        rate=off * bound_28684763_back,
        per_cycle=[move(1, bound_28684763_back, enzyme), form(1, hom_in)],
    )
    convert = cycle(
        rate=turnover * bound_28684763_back,
        per_cycle=[
            move(1, bound_28684763_back, enzyme),
            form(1, hom_out),
        ],
        publish_extent=True,
    )


hom_out = cell.stock(cytosol, "outside_l_homoarginine", U)
hom_in = cell.stock(cytosol, "l_homoarginine", U)
bound_28684763 = cell.stock(cytosol, "cat2_homoarginine_bound_hom_out_28684763", U)
bound_28684763_back = cell.stock(cytosol, "cat2_homoarginine_bound_hom_in_28684763_back", U)
parts: tuple[Component, ...] = (
    Conversion28684763(
        enzyme=enzyme, hom_out=hom_out, hom_in=hom_in,
        bound_28684763=bound_28684763,
    ).named("met_cat2_homoarginine_28684763"),
    Access(pool=bound_28684763, ceiling=4 / T).named("met_cat2_homoarginine_28684763_bound_access"),
    Conversion28684763Reverse(
        enzyme=enzyme, hom_in=hom_in, hom_out=hom_out,
        bound_28684763_back=bound_28684763_back,
    ).named("met_cat2_homoarginine_28684763_back"),
    Access(pool=bound_28684763_back, ceiling=4 / T).named("met_cat2_homoarginine_28684763_back_bound_access"),
)
start: dict[Stock, Quantity] = {
    hom_out: 0 * U,
    hom_in: 0 * U,
    bound_28684763: 0 * U,
    bound_28684763_back: 0 * U,
}
