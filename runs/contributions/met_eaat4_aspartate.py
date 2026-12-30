"""EAAT4 admits L-aspartate in competition with L-glutamate.

PMID 7791878, apparent L-aspartate Km 0.94 micromolar. Borrow the
97 micromolar/U bath of l08_eaat4, giving 0.94/97 U. Keep D-aspartate
separate. Borrow the glutamate cycle's 3 Na, 1 H inward and 1 K
outward stoichiometry, 3 U Na, 1 U H and 2 U K midpoints and its
1.6 times 2/90 per T reference turnover. Apply only in a short inward
window. No anion current is included. Cytosolic L-aspartate joins
the pool made by asparaginase and consumed by aspartyl-tRNA synthesis.
Assume a single saturating sodium response with midpoint 3 U.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 0.5 of
the reference turnover, giving 0.01777777778/T, and escape at 1
times turnover. Use the assay midpoint (0.009690721649 U).
Capture uses (off + turnover) / midpoint in 1/(U T), preserving the
chosen half-response for an isolated branch with saturating partners.
Shared access limits and competing substrates can shift this response.
The apparent midpoint does not fix microscopic binding or tissue flux. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_aspg import asp as asp_in
from runs.contributions.l08_eaat3_asp import outside as asp_out
from runs.contributions.l08_eaat4 import carrier as enzyme
from runs.contributions.l10_mct1 import h_in
from runs.contributions.l10_mct1 import h_out
from runs.contributions.l10_nak import potassium_in as k_in
from runs.contributions.l10_nak import potassium_out as k_out
from runs.contributions.l10_nak import sodium_in as na_in
from runs.contributions.l10_nak import sodium_out as na_out
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion7791878(Component):
    source = (
        "PMID:7791878. P48664 human EAAT4 uptake. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Borrow ion and cargo scales from the paired routes. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    asp_out: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    h_out: Stock = reads_amount(U)
    k_in: Stock = reads_amount(U)
    asp_in: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    h_in: Stock = reads_amount(U)
    k_out: Stock = reads_amount(U)
    bound_7791878: Stock = reads_amount(U)
    midpoint = parameter(0.009690721649 * U, within=(0.000001, 1000))
    off = parameter(0.01777777778 / T, nonnegative=True)
    turnover = parameter(0.01777777778 / T, nonnegative=True)
    half_na_out = parameter(3 * U, within=(0.001, 1000))
    half_h_out = parameter(1 * U, within=(0.001, 1000))
    half_k_in = parameter(2 * U, within=(0.001, 1000))
    bind = cycle(
        rate=(off + turnover) / midpoint * enzyme * asp_out,
        per_cycle=[move(1, enzyme, bound_7791878), spend(1, asp_out)],
    )
    release = cycle(
        rate=off * bound_7791878,
        per_cycle=[move(1, bound_7791878, enzyme), form(1, asp_out)],
    )
    convert = cycle(
        rate=turnover * bound_7791878 * na_out / (half_na_out + na_out) * h_out / (half_h_out + h_out) * k_in / (half_k_in + k_in),
        per_cycle=[
            move(1, bound_7791878, enzyme),
            spend(3, na_out),
            spend(1, h_out),
            spend(1, k_in),
            form(1, asp_in),
            form(3, na_in),
            form(1, h_in),
            form(1, k_out),
        ],
        publish_extent=True,
    )


bound_7791878 = cell.stock(cytosol, "eaat4_aspartate_bound_asp_out_7791878", U)
parts: tuple[Component, ...] = (
    Conversion7791878(
        enzyme=enzyme, asp_out=asp_out, na_out=na_out,
        h_out=h_out, k_in=k_in, asp_in=asp_in, na_in=na_in, h_in=h_in, k_out=k_out, bound_7791878=bound_7791878,
    ).named("met_eaat4_aspartate_7791878"),
    Access(pool=bound_7791878, ceiling=4 / T).named("met_eaat4_aspartate_7791878_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_7791878: 0 * U,
}
