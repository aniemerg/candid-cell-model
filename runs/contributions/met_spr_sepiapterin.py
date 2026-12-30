"""Cytosolic SPR supplies 7,8-dihydrobiopterin to DHFR salvage.

Use the reductive direction of RHEA:18953. One NADPH reduces the
side chain of sepiapterin. The resulting 7,8-BH2 joins l10_dhfr_bh2.
A second reduction to BH4 requires DHFR and a second NADPH there.
The product differs from the quinonoid QDPR substrate. Assume one
effective sepiapterin-binding site per dimer and competition with
de novo pterin reduction. No sepiapterin supply is inferred.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_spr import dimer as enzyme
from runs.contributions.l05_txnrd1 import nadp
from runs.contributions.l05_txnrd1 import nadph
from runs.contributions.l10_dhfr_bh2 import bh2
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion18953(Component):
    source = (
        "RHEA:18953. P35270, PMIDs 10350607 and 11443547. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    nadph: Stock = reads_amount(U)
    bh2: Stock = reads_amount(U)
    nadp: Stock = reads_amount(U)
    bound_18953: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * precursor,
        per_cycle=[move(1, enzyme, bound_18953), spend(1, precursor)],
    )
    release = cycle(
        rate=off * bound_18953,
        per_cycle=[move(1, bound_18953, enzyme), form(1, precursor)],
    )
    convert = cycle(
        rate=turnover * bound_18953 * nadph / (half + nadph),
        per_cycle=[
            move(1, bound_18953, enzyme),
            spend(1, nadph),
            form(1, bh2),
            form(1, nadp),
        ],
        publish_extent=True,
    )


precursor = cell.stock(cytosol, "l_sepiapterin", U)
bound_18953 = cell.stock(cytosol, "spr_sepiapterin_bound_precursor_18953", U)
parts: tuple[Component, ...] = (
    Conversion18953(
        enzyme=enzyme, precursor=precursor, nadph=nadph,
        bh2=bh2, nadp=nadp, bound_18953=bound_18953,
    ).named("met_spr_sepiapterin_18953"),
    Access(pool=bound_18953, ceiling=4 / T).named("met_spr_sepiapterin_18953_bound_access"),
)
start: dict[Stock, Quantity] = {
    precursor: 0 * U,
    bound_18953: 0 * U,
}
