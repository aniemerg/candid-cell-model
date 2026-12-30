"""GAT2 shares its GABA uptake sites with extracellular beta-alanine.

Take beta-alanine from the CNDP1 dipeptide cleavage bath and
deliver it into the UPB1 product pool. No conversion to L-alanine
occurs. Assume a basolateral initial uptake interval. Account for
two sodium and one chloride inward. Borrow 3 U reference ions and
the 0.3/T per-site scale of ion-replete GABA entry in l08_gat2.
Use those scales only as illustrative saturating transport parameters.
Assume one independent 3 U sodium factor for each ion delivered.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 0.3/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_cndp1 import beta as beta_out
from runs.contributions.l06_slc6a14 import chloride_in as cl_in
from runs.contributions.l06_slc6a14 import chloride_out as cl_out
from runs.contributions.l08_gat2 import carrier as enzyme
from runs.contributions.l10_nak import sodium_in as na_in
from runs.contributions.l10_nak import sodium_out as na_out
from runs.contributions.l12_upb1 import beta as beta_in
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion71247(Component):
    source = (
        "RHEA:71247. Q9NSD5, PMID 17502375. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Borrow ion and cargo scales from the paired routes. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    beta_out: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    cl_out: Stock = reads_amount(U)
    beta_in: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    cl_in: Stock = reads_amount(U)
    bound_71247: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(0.6 / T, nonnegative=True)
    turnover = parameter(0.3 / T, nonnegative=True)
    half_na_out = parameter(3 * U, within=(0.001, 1000))
    half_cl_out = parameter(3 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * beta_out,
        per_cycle=[move(1, enzyme, bound_71247), spend(1, beta_out)],
    )
    release = cycle(
        rate=off * bound_71247,
        per_cycle=[move(1, bound_71247, enzyme), form(1, beta_out)],
    )
    convert = cycle(
        rate=turnover * bound_71247 * na_out / (half_na_out + na_out) * na_out / (half_na_out + na_out) * cl_out / (half_cl_out + cl_out),
        per_cycle=[
            move(1, bound_71247, enzyme),
            spend(2, na_out),
            spend(1, cl_out),
            form(1, beta_in),
            form(2, na_in),
            form(1, cl_in),
        ],
        publish_extent=True,
    )


bound_71247 = cell.stock(cytosol, "gat2_beta_bound_beta_out_71247", U)
parts: tuple[Component, ...] = (
    Conversion71247(
        enzyme=enzyme, beta_out=beta_out, na_out=na_out,
        cl_out=cl_out, beta_in=beta_in, na_in=na_in, cl_in=cl_in, bound_71247=bound_71247,
    ).named("met_gat2_beta_71247"),
    Access(pool=bound_71247, ceiling=4 / T).named("met_gat2_beta_71247_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_71247: 0 * U,
}
