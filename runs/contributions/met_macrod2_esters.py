"""MACROD2 removes mono-ADP-ribose from nuclear Asp and Glu side chains.

Count protein sites, preserving one carboxylate-bearing residue and
releasing one ADP-ribose per hydrolysis. Keep the Asp and Glu cohorts
separate. Assume rapid exchange of small soluble products through
nuclear pores as in l10_macrod2, feeding ADPRM. Occupancy competes
with O-acetyl-ADP-ribose hydrolysis. No free amino acids or acetate
are released, and no acceptor protein identity is inferred.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_adprm import adpr
from runs.contributions.l10_macrod2 import active as enzyme
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class Conversion54428(Component):
    source = (
        "RHEA:54428. A1Z1Q3, PMIDs 23474712 and 23474714. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    asp_adpr: Stock = reads_amount(U)
    asp: Stock = reads_amount(U)
    adpr: Stock = reads_amount(U)
    bound_54428: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * asp_adpr,
        per_cycle=[move(1, enzyme, bound_54428), spend(1, asp_adpr)],
    )
    release = cycle(
        rate=off * bound_54428,
        per_cycle=[move(1, bound_54428, enzyme), form(1, asp_adpr)],
    )
    convert = cycle(
        rate=turnover * bound_54428,
        per_cycle=[
            move(1, bound_54428, enzyme),
            form(1, asp),
            form(1, adpr),
        ],
        publish_extent=True,
    )


class Conversion58248(Component):
    source = (
        "RHEA:58248. A1Z1Q3, PMIDs 23474712 and 23474714. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    glu_adpr: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    adpr: Stock = reads_amount(U)
    bound_58248: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * glu_adpr,
        per_cycle=[move(1, enzyme, bound_58248), spend(1, glu_adpr)],
    )
    release = cycle(
        rate=off * bound_58248,
        per_cycle=[move(1, bound_58248, enzyme), form(1, glu_adpr)],
    )
    convert = cycle(
        rate=turnover * bound_58248,
        per_cycle=[
            move(1, bound_58248, enzyme),
            form(1, glu),
            form(1, adpr),
        ],
        publish_extent=True,
    )


asp_adpr = cell.stock(nucleus, "adp_ribosyl_aspartyl_site", U)
glu_adpr = cell.stock(nucleus, "adp_ribosyl_glutamyl_site", U)
asp = cell.stock(nucleus, "restored_aspartyl_site", U)
glu = cell.stock(nucleus, "restored_glutamyl_site", U)
bound_54428 = cell.stock(nucleus, "macrod2_esters_bound_asp_adpr_54428", U)
bound_58248 = cell.stock(nucleus, "macrod2_esters_bound_glu_adpr_58248", U)
parts: tuple[Component, ...] = (
    Conversion54428(
        enzyme=enzyme, asp_adpr=asp_adpr, asp=asp,
        adpr=adpr, bound_54428=bound_54428,
    ).named("met_macrod2_esters_54428"),
    Access(pool=bound_54428, ceiling=4 / T).named("met_macrod2_esters_54428_bound_access"),
    Conversion58248(
        enzyme=enzyme, glu_adpr=glu_adpr, glu=glu,
        adpr=adpr, bound_58248=bound_58248,
    ).named("met_macrod2_esters_58248"),
    Access(pool=bound_58248, ceiling=4 / T).named("met_macrod2_esters_58248_bound_access"),
)
start: dict[Stock, Quantity] = {
    asp_adpr: 0 * U,
    glu_adpr: 0 * U,
    asp: 0 * U,
    glu: 0 * U,
    bound_54428: 0 * U,
    bound_58248: 0 * U,
}
