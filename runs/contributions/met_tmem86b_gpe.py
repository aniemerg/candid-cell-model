"""ER TMEM86B diverts a C16 alkenyl ethanolamine lipid from reacylation.

Restrict the otherwise chain-unspecified l01_lpeat2 acceptor to a
C16 vinyl ether cohort. Assume access from the same ER face as the
choline analogue. Hydrolysis releases one hexadecanal to the SGPL1
aldehyde pool and one glycerophosphoethanolamine for GPCPD1. Retain
the phosphate on glycerol. Outside this C16 cohort the aldehyde needs
chain resolution. Binding also competes with lysoplasmenylcholine.
Omit LPA inhibition without equivalent ethanolamine evidence.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_lpeat2 import lyso
from runs.contributions.l01_tmem86b import active as enzyme
from runs.contributions.l10_gpe import gpe
from runs.contributions.l12_sgpl1 import aldehyde
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion16905(Component):
    source = (
        "RHEA:16905. Q8N661, PMID 21515882. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    lyso: Stock = reads_amount(U)
    gpe: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    bound_16905: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * lyso,
        per_cycle=[move(1, enzyme, bound_16905), spend(1, lyso)],
    )
    release = cycle(
        rate=off * bound_16905,
        per_cycle=[move(1, bound_16905, enzyme), form(1, lyso)],
    )
    convert = cycle(
        rate=turnover * bound_16905,
        per_cycle=[
            move(1, bound_16905, enzyme),
            form(1, gpe),
            form(1, aldehyde),
        ],
        publish_extent=True,
    )


bound_16905 = cell.stock(cytosol, "tmem86b_gpe_bound_lyso_16905", U)
parts: tuple[Component, ...] = (
    Conversion16905(
        enzyme=enzyme, lyso=lyso, gpe=gpe,
        aldehyde=aldehyde, bound_16905=bound_16905,
    ).named("met_tmem86b_gpe_16905"),
    Access(pool=bound_16905, ceiling=4 / T).named("met_tmem86b_gpe_16905_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_16905: 0 * U,
}
