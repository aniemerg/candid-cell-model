"""PLD1 transfers an inner-leaflet phosphatidyl group to ethanol.

Assume rapid membrane recruitment and borrow the nonconsuming
PI(4,5)P2 gate with a 1 U midpoint from l09_pld1. Bind surface PC
and spend ethanol from the ADH1B pool only on successful transfer.
Return choline to CHKB and keep phosphatidylethanol in the membrane.
No phosphatidate or ethanolamine lipid is formed. PC hydrolysis and
this conditional route compete for free PLD1. Treat the choice of a
single state as a cohort assumption. Activation data do not quantify
transphosphatidylation by a particular phosphoform.
Only unmarked PLD1 contributes to this conditional cohort.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_atp8b1 import inner as pc
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l06_chkb import choline
from runs.contributions.l09_pld1 import basal as enzyme
from runs.contributions.l10_adh1b import ethanol
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion44868(Component):
    source = (
        "RHEA:44868. Q13393, PMIDs 8530346 and 20231899. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    pc: Stock = reads_amount(U)
    ethanol: Stock = reads_amount(U)
    peth: Stock = reads_amount(U)
    choline: Stock = reads_amount(U)
    bound_44868: Stock = reads_amount(U)
    pip2: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    ki = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * pc * pip2 / (ki + pip2),
        per_cycle=[move(1, enzyme, bound_44868), spend(1, pc)],
    )
    release = cycle(
        rate=off * bound_44868,
        per_cycle=[move(1, bound_44868, enzyme), form(1, pc)],
    )
    convert = cycle(
        rate=turnover * bound_44868 * ethanol / (half + ethanol),
        per_cycle=[
            move(1, bound_44868, enzyme),
            spend(1, ethanol),
            form(1, peth),
            form(1, choline),
        ],
        publish_extent=True,
    )


peth = cell.stock(cytosol, "surface_phosphatidylethanol", U)
bound_44868 = cell.stock(cytosol, "pld1_ethanol_bound_pc_44868", U)
parts: tuple[Component, ...] = (
    Conversion44868(
        enzyme=enzyme, pc=pc, ethanol=ethanol,
        peth=peth, choline=choline, bound_44868=bound_44868, pip2=pip2,
    ).named("met_pld1_ethanol_44868"),
    Access(pool=bound_44868, ceiling=4 / T).named("met_pld1_ethanol_44868_bound_access"),
)
start: dict[Stock, Quantity] = {
    peth: 0 * U,
    bound_44868: 0 * U,
}
