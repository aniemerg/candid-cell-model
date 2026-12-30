"""Brush-border MGAM releases glucose from alternative disaccharides.

Follow the outside-sugar convention of l10_si. Isomaltose competes
with SI at the same substrate pool. Glucose can enter SGLT1 and
fructose is available to GLUT5. All four routes release two hexoses
and pool free glucose anomers. For minor substrates assume occupancy
blocks both MGAM domains together. This can overstate competition
with the linear chains in l06_mgam. Keep brush-border supply optional.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_mgam import surface as enzyme
from runs.contributions.l10_ntsi import iso as isomaltose
from runs.contributions.l10_si import fructose
from runs.contributions.l10_si import glucose
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion68800(Component):
    source = (
        "RHEA:68800. O43451, PMID 27480812. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    nigerose: Stock = reads_amount(U)
    glucose: Stock = reads_amount(U)
    bound_68800: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * nigerose,
        per_cycle=[move(1, enzyme, bound_68800), spend(1, nigerose)],
    )
    release = cycle(
        rate=off * bound_68800,
        per_cycle=[move(1, bound_68800, enzyme), form(1, nigerose)],
    )
    convert = cycle(
        rate=turnover * bound_68800,
        per_cycle=[
            move(1, bound_68800, enzyme),
            form(2, glucose),
        ],
        publish_extent=True,
    )


class Conversion68804(Component):
    source = (
        "RHEA:68804. O43451, PMID 27480812. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    kojibiose: Stock = reads_amount(U)
    glucose: Stock = reads_amount(U)
    bound_68804: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * kojibiose,
        per_cycle=[move(1, enzyme, bound_68804), spend(1, kojibiose)],
    )
    release = cycle(
        rate=off * bound_68804,
        per_cycle=[move(1, bound_68804, enzyme), form(1, kojibiose)],
    )
    convert = cycle(
        rate=turnover * bound_68804,
        per_cycle=[
            move(1, bound_68804, enzyme),
            form(2, glucose),
        ],
        publish_extent=True,
    )


class Conversion68864(Component):
    source = (
        "RHEA:68864. O43451, PMID 27480812. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    isomaltose: Stock = reads_amount(U)
    glucose: Stock = reads_amount(U)
    bound_68864: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * isomaltose,
        per_cycle=[move(1, enzyme, bound_68864), spend(1, isomaltose)],
    )
    release = cycle(
        rate=off * bound_68864,
        per_cycle=[move(1, bound_68864, enzyme), form(1, isomaltose)],
    )
    convert = cycle(
        rate=turnover * bound_68864,
        per_cycle=[
            move(1, bound_68864, enzyme),
            form(2, glucose),
        ],
        publish_extent=True,
    )


class Conversion68808(Component):
    source = (
        "RHEA:68808. O43451, PMID 27480812. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    isomaltulose: Stock = reads_amount(U)
    glucose: Stock = reads_amount(U)
    fructose: Stock = reads_amount(U)
    bound_68808: Stock = reads_amount(U)
    capture = parameter(0.1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * isomaltulose,
        per_cycle=[move(1, enzyme, bound_68808), spend(1, isomaltulose)],
    )
    release = cycle(
        rate=off * bound_68808,
        per_cycle=[move(1, bound_68808, enzyme), form(1, isomaltulose)],
    )
    convert = cycle(
        rate=turnover * bound_68808,
        per_cycle=[
            move(1, bound_68808, enzyme),
            form(1, glucose),
            form(1, fructose),
        ],
        publish_extent=True,
    )


nigerose = cell.stock(cytosol, "nigerose_outside", U)
kojibiose = cell.stock(cytosol, "kojibiose_outside", U)
isomaltulose = cell.stock(cytosol, "isomaltulose_outside", U)
bound_68800 = cell.stock(cytosol, "outside_mgam_sugars_bound_nigerose_68800", U)
bound_68804 = cell.stock(cytosol, "outside_mgam_sugars_bound_kojibiose_68804", U)
bound_68864 = cell.stock(cytosol, "outside_mgam_sugars_bound_isomaltose_68864", U)
bound_68808 = cell.stock(cytosol, "outside_mgam_sugars_bound_isomaltulose_68808", U)
parts: tuple[Component, ...] = (
    Conversion68800(
        enzyme=enzyme, nigerose=nigerose, glucose=glucose,
        bound_68800=bound_68800,
    ).named("met_mgam_sugars_68800"),
    Access(pool=bound_68800, ceiling=4 / T).named("met_mgam_sugars_68800_bound_access"),
    Conversion68804(
        enzyme=enzyme, kojibiose=kojibiose, glucose=glucose,
        bound_68804=bound_68804,
    ).named("met_mgam_sugars_68804"),
    Access(pool=bound_68804, ceiling=4 / T).named("met_mgam_sugars_68804_bound_access"),
    Conversion68864(
        enzyme=enzyme, isomaltose=isomaltose, glucose=glucose,
        bound_68864=bound_68864,
    ).named("met_mgam_sugars_68864"),
    Access(pool=bound_68864, ceiling=4 / T).named("met_mgam_sugars_68864_bound_access"),
    Conversion68808(
        enzyme=enzyme, isomaltulose=isomaltulose, glucose=glucose,
        fructose=fructose, bound_68808=bound_68808,
    ).named("met_mgam_sugars_68808"),
    Access(pool=bound_68808, ceiling=4 / T).named("met_mgam_sugars_68808_bound_access"),
)
start: dict[Stock, Quantity] = {
    nigerose: 0 * U,
    kojibiose: 0 * U,
    isomaltulose: 0 * U,
    bound_68800: 0 * U,
    bound_68804: 0 * U,
    bound_68864: 0 * U,
    bound_68808: 0 * U,
}
