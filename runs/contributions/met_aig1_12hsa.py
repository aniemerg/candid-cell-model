"""AIG1 cleaves membrane esters of 12-hydroxystearate.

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
from runs.contributions.l05_pnpla2 import palmitate
from runs.contributions.l05_stearate import acid as stearate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion52056(Component):
    source = (
        "RHEA:52056. Q9NVV5, PMID 27018888. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    palmitate_ester: Stock = reads_amount(U)
    backbone: Stock = reads_amount(U)
    palmitate: Stock = reads_amount(U)
    bound_52056: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * palmitate_ester,
        per_cycle=[move(1, enzyme, bound_52056), spend(1, palmitate_ester)],
    )
    release = cycle(
        rate=off * bound_52056,
        per_cycle=[move(1, bound_52056, enzyme), form(1, palmitate_ester)],
    )
    convert = cycle(
        rate=turnover * bound_52056,
        per_cycle=[
            move(1, bound_52056, enzyme),
            form(1, backbone),
            form(1, palmitate),
        ],
        publish_extent=True,
    )


class Conversion52072(Component):
    source = (
        "RHEA:52072. Q9NVV5, PMID 27018888. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    palmitoleate_ester: Stock = reads_amount(U)
    backbone: Stock = reads_amount(U)
    palmitoleate: Stock = reads_amount(U)
    bound_52072: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * palmitoleate_ester,
        per_cycle=[move(1, enzyme, bound_52072), spend(1, palmitoleate_ester)],
    )
    release = cycle(
        rate=off * bound_52072,
        per_cycle=[move(1, bound_52072, enzyme), form(1, palmitoleate_ester)],
    )
    convert = cycle(
        rate=turnover * bound_52072,
        per_cycle=[
            move(1, bound_52072, enzyme),
            form(1, backbone),
            form(1, palmitoleate),
        ],
        publish_extent=True,
    )


class Conversion52080(Component):
    source = (
        "RHEA:52080. Q9NVV5, PMID 27018888. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    stearate_ester: Stock = reads_amount(U)
    backbone: Stock = reads_amount(U)
    stearate: Stock = reads_amount(U)
    bound_52080: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * stearate_ester,
        per_cycle=[move(1, enzyme, bound_52080), spend(1, stearate_ester)],
    )
    release = cycle(
        rate=off * bound_52080,
        per_cycle=[move(1, bound_52080, enzyme), form(1, stearate_ester)],
    )
    convert = cycle(
        rate=turnover * bound_52080,
        per_cycle=[
            move(1, bound_52080, enzyme),
            form(1, backbone),
            form(1, stearate),
        ],
        publish_extent=True,
    )


backbone = cell.stock(cytosol, "membrane_12_hydroxystearate", U)
palmitate_ester = cell.stock(cytosol, "membrane_12_palmitate_hydroxystearate_ester", U)
palmitoleate_ester = cell.stock(cytosol, "membrane_12_palmitoleate_hydroxystearate_ester", U)
stearate_ester = cell.stock(cytosol, "membrane_12_stearate_hydroxystearate_ester", U)
bound_52056 = cell.stock(cytosol, "aig1_12hsa_bound_palmitate_ester_52056", U)
bound_52072 = cell.stock(cytosol, "aig1_12hsa_bound_palmitoleate_ester_52072", U)
bound_52080 = cell.stock(cytosol, "aig1_12hsa_bound_stearate_ester_52080", U)
parts: tuple[Component, ...] = (
    Conversion52056(
        enzyme=enzyme, palmitate_ester=palmitate_ester, backbone=backbone,
        palmitate=palmitate, bound_52056=bound_52056,
    ).named("met_aig1_12hsa_52056"),
    Access(pool=bound_52056, ceiling=4 / T).named("met_aig1_12hsa_52056_bound_access"),
    Conversion52072(
        enzyme=enzyme, palmitoleate_ester=palmitoleate_ester, backbone=backbone,
        palmitoleate=palmitoleate, bound_52072=bound_52072,
    ).named("met_aig1_12hsa_52072"),
    Access(pool=bound_52072, ceiling=4 / T).named("met_aig1_12hsa_52072_bound_access"),
    Conversion52080(
        enzyme=enzyme, stearate_ester=stearate_ester, backbone=backbone,
        stearate=stearate, bound_52080=bound_52080,
    ).named("met_aig1_12hsa_52080"),
    Access(pool=bound_52080, ceiling=4 / T).named("met_aig1_12hsa_52080_bound_access"),
)
start: dict[Stock, Quantity] = {
    backbone: 0 * U,
    palmitate_ester: 0 * U,
    palmitoleate_ester: 0 * U,
    stearate_ester: 0 * U,
    bound_52056: 0 * U,
    bound_52072: 0 * U,
    bound_52080: 0 * U,
}
