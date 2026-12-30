"""D-chiro-inositol can occupy SMIT2 sites that normally supply myo-inositol.

PMID 19032932, human SMIT2 in L6 myoblasts. The apparent
D-chiro-inositol Km of 111 micromolar gives 0.111 U using 1 mM/U
as in l08_smit2. Borrow two sodium ions per entry, a 3 U sodium
scale and 1/T maximum reference from the myo-inositol route. Assume
an inward gradient. The new stereoisomer does not directly supply
CDIPT or MIOX. Those routes respond only through shared carrier
availability or sodium use. Extracellular supply is conditional.
Assume one independent 3 U sodium factor for each ion delivered.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1 of
the reference turnover, giving 1/T, and escape at 1
times turnover. Use the assay midpoint (0.111 U).
Capture uses (off + turnover) / midpoint in 1/(U T), preserving the
chosen half-response for an isolated branch with saturating partners.
Shared access limits and competing substrates can shift this response.
The apparent midpoint does not fix microscopic binding or tissue flux. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_smit2 import carrier as enzyme
from runs.contributions.l10_nak import sodium_in as na_in
from runs.contributions.l10_nak import sodium_out as na_out
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion19032932(Component):
    source = (
        "PMID:19032932. Q8WWX8 human SMIT2 D-chiro-inositol uptake. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Borrow ion and cargo scales from the paired routes. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    chiro_out: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    chiro_in: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    bound_19032932: Stock = reads_amount(U)
    midpoint = parameter(0.111 * U, within=(0.000001, 1000))
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half_na_out = parameter(3 * U, within=(0.001, 1000))
    bind = cycle(
        rate=(off + turnover) / midpoint * enzyme * chiro_out,
        per_cycle=[move(1, enzyme, bound_19032932), spend(1, chiro_out)],
    )
    release = cycle(
        rate=off * bound_19032932,
        per_cycle=[move(1, bound_19032932, enzyme), form(1, chiro_out)],
    )
    convert = cycle(
        rate=turnover * bound_19032932 * na_out / (half_na_out + na_out) * na_out / (half_na_out + na_out),
        per_cycle=[
            move(1, bound_19032932, enzyme),
            spend(2, na_out),
            form(1, chiro_in),
            form(2, na_in),
        ],
        publish_extent=True,
    )


chiro_out = cell.stock(cytosol, "outside_d_chiro_inositol", U)
chiro_in = cell.stock(cytosol, "d_chiro_inositol", U)
bound_19032932 = cell.stock(cytosol, "smit2_chiro_bound_chiro_out_19032932", U)
parts: tuple[Component, ...] = (
    Conversion19032932(
        enzyme=enzyme, chiro_out=chiro_out, na_out=na_out,
        chiro_in=chiro_in, na_in=na_in, bound_19032932=bound_19032932,
    ).named("met_smit2_chiro_19032932"),
    Access(pool=bound_19032932, ceiling=4 / T).named("met_smit2_chiro_19032932_bound_access"),
)
start: dict[Stock, Quantity] = {
    chiro_out: 0 * U,
    chiro_in: 0 * U,
    bound_19032932: 0 * U,
}
