"""Secreted CNDP1 releases histidine or methylhistidine from dipeptides.

Use the outside-prefixed bath convention of l05_cndp1 for the active
dimer and substrates. Each bound dipeptide carries two residues.
Gly-His and Ala-His supply free histidine for SNAT5 and release the
partner into its existing extracellular stock. Anserine yields beta-
alanine and methylhistidine, kept apart from free histidine. No peptide
secretion or downstream methylhistidine use is inferred. Assume one
effective substrate per active dimer in this minor branch.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_grin1 import glycine
from runs.contributions.l05_cndp1 import active as enzyme
from runs.contributions.l05_cndp1 import beta
from runs.contributions.l08_snat5 import bath as histidine
from runs.contributions.l11_lat2 import outside_ala as alanine
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion59576(Component):
    source = (
        "RHEA:59576. Q96KN2, PMIDs 1903095 and 12473676. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    anserine: Stock = reads_amount(U)
    methyl: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    bound_59576: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * anserine,
        per_cycle=[move(1, enzyme, bound_59576), spend(1, anserine)],
    )
    release = cycle(
        rate=off * bound_59576,
        per_cycle=[move(1, bound_59576, enzyme), form(1, anserine)],
    )
    convert = cycle(
        rate=turnover * bound_59576,
        per_cycle=[
            move(1, bound_59576, enzyme),
            form(1, methyl),
            form(1, beta),
        ],
        publish_extent=True,
    )


class Conversion37283(Component):
    source = (
        "RHEA:37283. Q96KN2, PMIDs 1903095 and 12473676. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    alahis: Stock = reads_amount(U)
    histidine: Stock = reads_amount(U)
    alanine: Stock = reads_amount(U)
    bound_37283: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * alahis,
        per_cycle=[move(1, enzyme, bound_37283), spend(1, alahis)],
    )
    release = cycle(
        rate=off * bound_37283,
        per_cycle=[move(1, bound_37283, enzyme), form(1, alahis)],
    )
    convert = cycle(
        rate=turnover * bound_37283,
        per_cycle=[
            move(1, bound_37283, enzyme),
            form(1, histidine),
            form(1, alanine),
        ],
        publish_extent=True,
    )


class Conversion67376(Component):
    source = (
        "RHEA:67376. Q96KN2, PMIDs 1903095 and 12473676. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    glyhis: Stock = reads_amount(U)
    histidine: Stock = reads_amount(U)
    glycine: Stock = reads_amount(U)
    bound_67376: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * glyhis,
        per_cycle=[move(1, enzyme, bound_67376), spend(1, glyhis)],
    )
    release = cycle(
        rate=off * bound_67376,
        per_cycle=[move(1, bound_67376, enzyme), form(1, glyhis)],
    )
    convert = cycle(
        rate=turnover * bound_67376,
        per_cycle=[
            move(1, bound_67376, enzyme),
            form(1, histidine),
            form(1, glycine),
        ],
        publish_extent=True,
    )


anserine = cell.stock(cytosol, "outside_anserine", U)
methyl = cell.stock(cytosol, "outside_n_pros_methylhistidine", U)
alahis = cell.stock(cytosol, "outside_alanyl_histidine", U)
glyhis = cell.stock(cytosol, "outside_glycyl_histidine", U)
bound_59576 = cell.stock(cytosol, "outside_cndp1_dipeptides_bound_anserine_59576", U)
bound_37283 = cell.stock(cytosol, "outside_cndp1_dipeptides_bound_alahis_37283", U)
bound_67376 = cell.stock(cytosol, "outside_cndp1_dipeptides_bound_glyhis_67376", U)
parts: tuple[Component, ...] = (
    Conversion59576(
        enzyme=enzyme, anserine=anserine, methyl=methyl,
        beta=beta, bound_59576=bound_59576,
    ).named("met_cndp1_dipeptides_59576"),
    Access(pool=bound_59576, ceiling=4 / T).named("met_cndp1_dipeptides_59576_bound_access"),
    Conversion37283(
        enzyme=enzyme, alahis=alahis, histidine=histidine,
        alanine=alanine, bound_37283=bound_37283,
    ).named("met_cndp1_dipeptides_37283"),
    Access(pool=bound_37283, ceiling=4 / T).named("met_cndp1_dipeptides_37283_bound_access"),
    Conversion67376(
        enzyme=enzyme, glyhis=glyhis, histidine=histidine,
        glycine=glycine, bound_67376=bound_67376,
    ).named("met_cndp1_dipeptides_67376"),
    Access(pool=bound_67376, ceiling=4 / T).named("met_cndp1_dipeptides_67376_bound_access"),
)
start: dict[Stock, Quantity] = {
    anserine: 0 * U,
    methyl: 0 * U,
    alahis: 0 * U,
    glyhis: 0 * U,
    bound_59576: 0 * U,
    bound_37283: 0 * U,
    bound_67376: 0 * U,
}
