"""MCAD accepts longer matrix C14 and C16 acyl-CoA substrates.

The long-chain substrates and trans-2-enoyl products are the same
as in l03_long_chain and l03_slc25a20. This adds an alternative
catalyst in competition with VLCAD and LCAD. Retain the acyl chain
length and thioester. Follow l10_etf in resolving a two-electron
donation as reduction of two ETF molecules to semiquinone before
ETFDH recycles them. Assume the first ETF encounter controls turnover.
Do not infer the contribution of these activities in a given tissue.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_bbox1 import acyl_m as c16
from runs.contributions.l03_long_chain import c14
from runs.contributions.l03_long_chain import c14_enoyl as e14
from runs.contributions.l03_slc25a20 import enoyl as e16
from runs.contributions.l10_etf import mcad as enzyme
from runs.contributions.l10_etf import oxidized
from runs.contributions.l10_etf import radical
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Conversion47316(Component):
    source = (
        "RHEA:47316. P11310, PMIDs 21237683 and 8823175. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    c14: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    e14: Stock = reads_amount(U)
    radical: Stock = reads_amount(U)
    bound_47316: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * c14,
        per_cycle=[move(1, enzyme, bound_47316), spend(1, c14)],
    )
    release = cycle(
        rate=off * bound_47316,
        per_cycle=[move(1, bound_47316, enzyme), form(1, c14)],
    )
    convert = cycle(
        rate=turnover * bound_47316 * oxidized / (half + oxidized) * oxidized / (half + oxidized),
        per_cycle=[
            move(1, bound_47316, enzyme),
            spend(2, oxidized),
            form(1, e14),
            form(2, radical),
        ],
        publish_extent=True,
    )


class Conversion43448(Component):
    source = (
        "RHEA:43448. P11310, PMIDs 21237683 and 8823175. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    c16: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    e16: Stock = reads_amount(U)
    radical: Stock = reads_amount(U)
    bound_43448: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * c16,
        per_cycle=[move(1, enzyme, bound_43448), spend(1, c16)],
    )
    release = cycle(
        rate=off * bound_43448,
        per_cycle=[move(1, bound_43448, enzyme), form(1, c16)],
    )
    convert = cycle(
        rate=turnover * bound_43448 * oxidized / (half + oxidized) * oxidized / (half + oxidized),
        per_cycle=[
            move(1, bound_43448, enzyme),
            spend(2, oxidized),
            form(1, e16),
            form(2, radical),
        ],
        publish_extent=True,
    )


bound_47316 = cell.stock(matrix, "acadm_long_bound_c14_47316", U)
bound_43448 = cell.stock(matrix, "acadm_long_bound_c16_43448", U)
parts: tuple[Component, ...] = (
    Conversion47316(
        enzyme=enzyme, c14=c14, oxidized=oxidized,
        e14=e14, radical=radical, bound_47316=bound_47316,
    ).named("met_acadm_long_47316"),
    Access(pool=bound_47316, ceiling=4 / T).named("met_acadm_long_47316_bound_access"),
    Conversion43448(
        enzyme=enzyme, c16=c16, oxidized=oxidized,
        e16=e16, radical=radical, bound_43448=bound_43448,
    ).named("met_acadm_long_43448"),
    Access(pool=bound_43448, ceiling=4 / T).named("met_acadm_long_43448_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_47316: 0 * U,
    bound_43448: 0 * U,
}
