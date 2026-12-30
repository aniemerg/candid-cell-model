"""ER FA2H couples C18, C22 and C24 hydroxylation to cytochrome b5.

Each hydroxylation consumes one O2 and two ferrous b5 equivalents
and returns two ferric equivalents. Use the same b5 electron pools
as SC5D, treating transfer through the FA2H domain as rapid. Upstream
reductases pay for reducing b5. Do not also spend NADPH at this step.
Keep free stearate available to ACSL1 and distinguish C22 and C24
from their acyl-CoAs. Resolve R products for C18 and C24. Do not infer
the stereochemistry of C22 beyond its reaction annotation. Fatty acid
delivery across the ER surface is included in the capture estimates.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_csad import oxygen
from runs.contributions.l02_sc5d import oxidized
from runs.contributions.l02_sc5d import reduced
from runs.contributions.l05_fa2h import enzyme
from runs.contributions.l05_stearate import acid as c18
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion39815(Component):
    source = (
        "RHEA:39815. Q7L5A8, PMIDs 15337768, 15863841 and 17355976. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    c18: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    hydroxy18: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    bound_39815: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * c18,
        per_cycle=[move(1, enzyme, bound_39815), spend(1, c18)],
    )
    release = cycle(
        rate=off * bound_39815,
        per_cycle=[move(1, bound_39815, enzyme), form(1, c18)],
    )
    convert = cycle(
        rate=turnover * bound_39815 * oxygen / (half + oxygen) * reduced / (half + reduced) * reduced / (half + reduced),
        per_cycle=[
            move(1, bound_39815, enzyme),
            spend(1, oxygen),
            spend(2, reduced),
            form(1, hydroxy18),
            form(2, oxidized),
        ],
        publish_extent=True,
    )


class Conversion39819(Component):
    source = (
        "RHEA:39819. Q7L5A8, PMIDs 15337768, 15863841 and 17355976. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    c22: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    hydroxy22: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    bound_39819: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * c22,
        per_cycle=[move(1, enzyme, bound_39819), spend(1, c22)],
    )
    release = cycle(
        rate=off * bound_39819,
        per_cycle=[move(1, bound_39819, enzyme), form(1, c22)],
    )
    convert = cycle(
        rate=turnover * bound_39819 * oxygen / (half + oxygen) * reduced / (half + reduced) * reduced / (half + reduced),
        per_cycle=[
            move(1, bound_39819, enzyme),
            spend(1, oxygen),
            spend(2, reduced),
            form(1, hydroxy22),
            form(2, oxidized),
        ],
        publish_extent=True,
    )


class Conversion38559(Component):
    source = (
        "RHEA:38559. Q7L5A8, PMIDs 15337768, 15863841 and 17355976. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    c24: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    hydroxy24: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    bound_38559: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * c24,
        per_cycle=[move(1, enzyme, bound_38559), spend(1, c24)],
    )
    release = cycle(
        rate=off * bound_38559,
        per_cycle=[move(1, bound_38559, enzyme), form(1, c24)],
    )
    convert = cycle(
        rate=turnover * bound_38559 * oxygen / (half + oxygen) * reduced / (half + reduced) * reduced / (half + reduced),
        per_cycle=[
            move(1, bound_38559, enzyme),
            spend(1, oxygen),
            spend(2, reduced),
            form(1, hydroxy24),
            form(2, oxidized),
        ],
        publish_extent=True,
    )


c22 = cell.stock(cytosol, "docosanoate", U)
c24 = cell.stock(cytosol, "lignocerate", U)
hydroxy18 = cell.stock(cytosol, "r_2_hydroxystearate", U)
hydroxy22 = cell.stock(cytosol, "two_hydroxydocosanoate", U)
hydroxy24 = cell.stock(cytosol, "r_2_hydroxytetracosanoate", U)
bound_39815 = cell.stock(cytosol, "fa2h_lengths_bound_c18_39815", U)
bound_39819 = cell.stock(cytosol, "fa2h_lengths_bound_c22_39819", U)
bound_38559 = cell.stock(cytosol, "fa2h_lengths_bound_c24_38559", U)
parts: tuple[Component, ...] = (
    Conversion39815(
        enzyme=enzyme, c18=c18, oxygen=oxygen,
        reduced=reduced, hydroxy18=hydroxy18, oxidized=oxidized, bound_39815=bound_39815,
    ).named("met_fa2h_lengths_39815"),
    Access(pool=bound_39815, ceiling=4 / T).named("met_fa2h_lengths_39815_bound_access"),
    Conversion39819(
        enzyme=enzyme, c22=c22, oxygen=oxygen,
        reduced=reduced, hydroxy22=hydroxy22, oxidized=oxidized, bound_39819=bound_39819,
    ).named("met_fa2h_lengths_39819"),
    Access(pool=bound_39819, ceiling=4 / T).named("met_fa2h_lengths_39819_bound_access"),
    Conversion38559(
        enzyme=enzyme, c24=c24, oxygen=oxygen,
        reduced=reduced, hydroxy24=hydroxy24, oxidized=oxidized, bound_38559=bound_38559,
    ).named("met_fa2h_lengths_38559"),
    Access(pool=bound_38559, ceiling=4 / T).named("met_fa2h_lengths_38559_bound_access"),
)
start: dict[Stock, Quantity] = {
    c22: 0 * U,
    c24: 0 * U,
    hydroxy18: 0 * U,
    hydroxy22: 0 * U,
    hydroxy24: 0 * U,
    bound_39815: 0 * U,
    bound_39819: 0 * U,
    bound_38559: 0 * U,
}
