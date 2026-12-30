"""RDH11 can return 11-cis-retinal to the retinol pool in pigment epithelium.

Assume cytosol-facing ER sites and the reductive window of l11_rdh11.
Use the pigment epithelium stocks shared with RPE65 and RDH5. A
reduction opposing one NAD-dependent RDH5 oxidation spends one NADPH
and can produce one NADH without net retinoid loss. Keep 11-cis and
all-trans ligands distinct and leave the rod chromophore untouched.
The microsomal cofactor measurements do not fix this isomer's rate.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_txnrd1 import nadp
from runs.contributions.l05_txnrd1 import nadph
from runs.contributions.l11_rdh11 import enzyme
from runs.contributions.l11_rpe65 import alcohol as retinol
from runs.contributions.l11_rpe65 import retinal
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion54912(Component):
    source = (
        "RHEA:54912. Q8TC12, PMIDs 12036956 and 12226107. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    retinal: Stock = reads_amount(U)
    nadph: Stock = reads_amount(U)
    retinol: Stock = reads_amount(U)
    nadp: Stock = reads_amount(U)
    bound_54912: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * retinal,
        per_cycle=[move(1, enzyme, bound_54912), spend(1, retinal)],
    )
    release = cycle(
        rate=off * bound_54912,
        per_cycle=[move(1, bound_54912, enzyme), form(1, retinal)],
    )
    convert = cycle(
        rate=turnover * bound_54912 * nadph / (half + nadph),
        per_cycle=[
            move(1, bound_54912, enzyme),
            spend(1, nadph),
            form(1, retinol),
            form(1, nadp),
        ],
        publish_extent=True,
    )


bound_54912 = cell.stock(cytosol, "rdh11_cis11_bound_retinal_54912", U)
parts: tuple[Component, ...] = (
    Conversion54912(
        enzyme=enzyme, retinal=retinal, nadph=nadph,
        retinol=retinol, nadp=nadp, bound_54912=bound_54912,
    ).named("met_rdh11_cis11_54912"),
    Access(pool=bound_54912, ceiling=4 / T).named("met_rdh11_cis11_54912_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_54912: 0 * U,
}
