"""AIG1 cleaves membrane esters of 9-hydroxystearate.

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
from runs.contributions.l01_lipe import oleate
from runs.contributions.l03_palmitoleate_return import acid as palmitoleate
from runs.contributions.l05_aig1 import active as enzyme
from runs.contributions.l05_aig1 import hsa as backbone
from runs.contributions.l05_stearate import acid as stearate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion52048(Component):
    source = (
        "RHEA:52048. Q9NVV5, PMID 27018888. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    oleate_ester: Stock = reads_amount(U)
    backbone: Stock = reads_amount(U)
    oleate: Stock = reads_amount(U)
    bound_52048: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * oleate_ester,
        per_cycle=[move(1, enzyme, bound_52048), spend(1, oleate_ester)],
    )
    release = cycle(
        rate=off * bound_52048,
        per_cycle=[move(1, bound_52048, enzyme), form(1, oleate_ester)],
    )
    convert = cycle(
        rate=turnover * bound_52048,
        per_cycle=[
            move(1, bound_52048, enzyme),
            form(1, backbone),
            form(1, oleate),
        ],
        publish_extent=True,
    )


class Conversion52068(Component):
    source = (
        "RHEA:52068. Q9NVV5, PMID 27018888. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    palmitoleate_ester: Stock = reads_amount(U)
    backbone: Stock = reads_amount(U)
    palmitoleate: Stock = reads_amount(U)
    bound_52068: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * palmitoleate_ester,
        per_cycle=[move(1, enzyme, bound_52068), spend(1, palmitoleate_ester)],
    )
    release = cycle(
        rate=off * bound_52068,
        per_cycle=[move(1, bound_52068, enzyme), form(1, palmitoleate_ester)],
    )
    convert = cycle(
        rate=turnover * bound_52068,
        per_cycle=[
            move(1, bound_52068, enzyme),
            form(1, backbone),
            form(1, palmitoleate),
        ],
        publish_extent=True,
    )


class Conversion52096(Component):
    source = (
        "RHEA:52096. Q9NVV5, PMID 27018888. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    stearate_ester: Stock = reads_amount(U)
    backbone: Stock = reads_amount(U)
    stearate: Stock = reads_amount(U)
    bound_52096: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * stearate_ester,
        per_cycle=[move(1, enzyme, bound_52096), spend(1, stearate_ester)],
    )
    release = cycle(
        rate=off * bound_52096,
        per_cycle=[move(1, bound_52096, enzyme), form(1, stearate_ester)],
    )
    convert = cycle(
        rate=turnover * bound_52096,
        per_cycle=[
            move(1, bound_52096, enzyme),
            form(1, backbone),
            form(1, stearate),
        ],
        publish_extent=True,
    )


oleate_ester = cell.stock(cytosol, "membrane_9_oleate_hydroxystearate_ester", U)
palmitoleate_ester = cell.stock(cytosol, "membrane_9_palmitoleate_hydroxystearate_ester", U)
stearate_ester = cell.stock(cytosol, "membrane_9_stearate_hydroxystearate_ester", U)
bound_52048 = cell.stock(cytosol, "aig1_9hsa_bound_oleate_ester_52048", U)
bound_52068 = cell.stock(cytosol, "aig1_9hsa_bound_palmitoleate_ester_52068", U)
bound_52096 = cell.stock(cytosol, "aig1_9hsa_bound_stearate_ester_52096", U)
parts: tuple[Component, ...] = (
    Conversion52048(
        enzyme=enzyme, oleate_ester=oleate_ester, backbone=backbone,
        oleate=oleate, bound_52048=bound_52048,
    ).named("met_aig1_9hsa_52048"),
    Access(pool=bound_52048, ceiling=4 / T).named("met_aig1_9hsa_52048_bound_access"),
    Conversion52068(
        enzyme=enzyme, palmitoleate_ester=palmitoleate_ester, backbone=backbone,
        palmitoleate=palmitoleate, bound_52068=bound_52068,
    ).named("met_aig1_9hsa_52068"),
    Access(pool=bound_52068, ceiling=4 / T).named("met_aig1_9hsa_52068_bound_access"),
    Conversion52096(
        enzyme=enzyme, stearate_ester=stearate_ester, backbone=backbone,
        stearate=stearate, bound_52096=bound_52096,
    ).named("met_aig1_9hsa_52096"),
    Access(pool=bound_52096, ceiling=4 / T).named("met_aig1_9hsa_52096_bound_access"),
)
start: dict[Stock, Quantity] = {
    oleate_ester: 0 * U,
    palmitoleate_ester: 0 * U,
    stearate_ester: 0 * U,
    bound_52048: 0 * U,
    bound_52068: 0 * U,
    bound_52096: 0 * U,
}
