"""AIG1 cleaves membrane esters of 13-hydroxystearate.

The hydroxyl position stays on the shared C18 backbone during
hydrolysis. Each event also releases a separate chain into the
corresponding cytosol-facing fatty acid stock, following the
partition convention of l05_aig1. The products can compete for
activation and lipid assembly. Preserve unsaturation and chain
length. Membrane ester supply remains conditional.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_palmitoleate_return import acid as palmitoleate
from runs.contributions.l05_aig1 import active as enzyme
from runs.contributions.l05_stearate import acid as stearate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion52076(Component):
    source = (
        "RHEA:52076. Q9NVV5, PMID 27018888. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    palmitoleate_ester: Stock = reads_amount(U)
    backbone: Stock = reads_amount(U)
    palmitoleate: Stock = reads_amount(U)
    bound_52076: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * palmitoleate_ester,
        per_cycle=[move(1, enzyme, bound_52076), spend(1, palmitoleate_ester)],
    )
    release = cycle(
        rate=off * bound_52076,
        per_cycle=[move(1, bound_52076, enzyme), form(1, palmitoleate_ester)],
    )
    convert = cycle(
        rate=turnover * bound_52076,
        per_cycle=[
            move(1, bound_52076, enzyme),
            form(1, backbone),
            form(1, palmitoleate),
        ],
        publish_extent=True,
    )


class Conversion52084(Component):
    source = (
        "RHEA:52084. Q9NVV5, PMID 27018888. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    stearate_ester: Stock = reads_amount(U)
    backbone: Stock = reads_amount(U)
    stearate: Stock = reads_amount(U)
    bound_52084: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * stearate_ester,
        per_cycle=[move(1, enzyme, bound_52084), spend(1, stearate_ester)],
    )
    release = cycle(
        rate=off * bound_52084,
        per_cycle=[move(1, bound_52084, enzyme), form(1, stearate_ester)],
    )
    convert = cycle(
        rate=turnover * bound_52084,
        per_cycle=[
            move(1, bound_52084, enzyme),
            form(1, backbone),
            form(1, stearate),
        ],
        publish_extent=True,
    )


backbone = cell.stock(cytosol, "membrane_13_hydroxystearate", U)
palmitoleate_ester = cell.stock(cytosol, "membrane_13_palmitoleate_hydroxystearate_ester", U)
stearate_ester = cell.stock(cytosol, "membrane_13_stearate_hydroxystearate_ester", U)
bound_52076 = cell.stock(cytosol, "aig1_13hsa_bound_palmitoleate_ester_52076", U)
bound_52084 = cell.stock(cytosol, "aig1_13hsa_bound_stearate_ester_52084", U)
parts: tuple[Component, ...] = (
    Conversion52076(
        enzyme=enzyme, palmitoleate_ester=palmitoleate_ester, backbone=backbone,
        palmitoleate=palmitoleate, bound_52076=bound_52076,
    ).named("met_aig1_13hsa_52076"),
    Access(pool=bound_52076, ceiling=4 / T).named("met_aig1_13hsa_52076_bound_access"),
    Conversion52084(
        enzyme=enzyme, stearate_ester=stearate_ester, backbone=backbone,
        stearate=stearate, bound_52084=bound_52084,
    ).named("met_aig1_13hsa_52084"),
    Access(pool=bound_52084, ceiling=4 / T).named("met_aig1_13hsa_52084_bound_access"),
)
start: dict[Stock, Quantity] = {
    backbone: 0 * U,
    palmitoleate_ester: 0 * U,
    stearate_ester: 0 * U,
    bound_52076: 0 * U,
    bound_52084: 0 * U,
}
