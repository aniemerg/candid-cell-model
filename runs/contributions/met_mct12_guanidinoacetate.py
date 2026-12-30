"""MCT12 shares its creatine carrier with basolateral guanidinoacetate.

Use the cytosol-accessible GATM product in l03_gatm. Export competes
with methylation by GAMT. Capture from the finite external pool permits
return even without new GATM synthesis. Preserve the guanidino group
and avoid spending SAM in transit. Assume comparable accessible volumes,
symmetric kinetics and no proton coupling. No additional extracellular
source is assigned. Borrow the 1/T creatine scale of l10_creatine.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_gatm import gaa as gaa_in
from runs.contributions.l10_creatine import mct12 as enzyme
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion73047(Component):
    source = (
        "RHEA:73047. Q6ZSM3, PMID 32781157. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    gaa_in: Stock = reads_amount(U)
    gaa_out: Stock = reads_amount(U)
    bound_73047: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * gaa_in,
        per_cycle=[move(1, enzyme, bound_73047), spend(1, gaa_in)],
    )
    release = cycle(
        rate=off * bound_73047,
        per_cycle=[move(1, bound_73047, enzyme), form(1, gaa_in)],
    )
    convert = cycle(
        rate=turnover * bound_73047,
        per_cycle=[
            move(1, bound_73047, enzyme),
            form(1, gaa_out),
        ],
        publish_extent=True,
    )


class Conversion73047Reverse(Component):
    source = (
        "RHEA:73047. Q6ZSM3, PMID 32781157. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    gaa_out: Stock = reads_amount(U)
    gaa_in: Stock = reads_amount(U)
    bound_73047_back: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * gaa_out,
        per_cycle=[move(1, enzyme, bound_73047_back), spend(1, gaa_out)],
    )
    release = cycle(
        rate=off * bound_73047_back,
        per_cycle=[move(1, bound_73047_back, enzyme), form(1, gaa_out)],
    )
    convert = cycle(
        rate=turnover * bound_73047_back,
        per_cycle=[
            move(1, bound_73047_back, enzyme),
            form(1, gaa_in),
        ],
        publish_extent=True,
    )


gaa_out = cell.stock(cytosol, "guanidinoacetate_outside", U)
bound_73047 = cell.stock(cytosol, "mct12_guanidinoacetate_bound_gaa_in_73047", U)
bound_73047_back = cell.stock(cytosol, "mct12_guanidinoacetate_bound_gaa_out_73047_back", U)
parts: tuple[Component, ...] = (
    Conversion73047(
        enzyme=enzyme, gaa_in=gaa_in, gaa_out=gaa_out,
        bound_73047=bound_73047,
    ).named("met_mct12_guanidinoacetate_73047"),
    Access(pool=bound_73047, ceiling=4 / T).named("met_mct12_guanidinoacetate_73047_bound_access"),
    Conversion73047Reverse(
        enzyme=enzyme, gaa_out=gaa_out, gaa_in=gaa_in,
        bound_73047_back=bound_73047_back,
    ).named("met_mct12_guanidinoacetate_73047_back"),
    Access(pool=bound_73047_back, ceiling=4 / T).named("met_mct12_guanidinoacetate_73047_back_bound_access"),
)
start: dict[Stock, Quantity] = {
    gaa_out: 0 * U,
    bound_73047: 0 * U,
    bound_73047_back: 0 * U,
}
