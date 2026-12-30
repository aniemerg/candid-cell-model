"""A conditional GK5 population phosphorylates cytosolic glycerol.

Treat the phylogenetic glycerol kinase assignment as a hypothesis.
Keep GK5 separate from canonical GK and do not transfer its measured
glycerol affinity. Glycerol released by LIPE can enter this branch.
Require ATP and return one ADP per glycerol 3-phosphate. The product
can enter GPD1, lipid synthesis or PGP turnover. No NADH is spent by
the kinase. Assume permissive magnesium.

The enzyme stock counts active sites. Effective supply includes
synthesis, assembly, maturation and delivery to the indicated face.
The population is optional. Zero initial abundance leaves activity
conditional on an explicit enzyme cohort. Only free sites undergo
first-order loss with an assumed 10 T mean residence. The 4/T access
limit allows binding alongside turnover at ordinary reference amounts.
Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_gpcpd1 import glycerol3p as g3p
from runs.contributions.l01_lipe import glycerol
from runs.contributions.l10_exchange import adp_c as adp
from runs.contributions.l10_exchange import atp_c as atp
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion21644(Component):
    source = (
        "RHEA:21644. Q6ZS86, GO:0004370 IBA. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    glycerol: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    g3p: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    bound_21644: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * glycerol,
        per_cycle=[move(1, enzyme, bound_21644), spend(1, glycerol)],
    )
    release = cycle(
        rate=off * bound_21644,
        per_cycle=[move(1, bound_21644, enzyme), form(1, glycerol)],
    )
    convert = cycle(
        rate=turnover * bound_21644 * atp / (half + atp),
        per_cycle=[
            move(1, bound_21644, enzyme),
            spend(1, atp),
            form(1, g3p),
            form(1, adp),
        ],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_gk5", U)
bound_21644 = cell.stock(cytosol, "gk5_bound_glycerol_21644", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enzyme, 0.1 / T, source="Assume a 10 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_gk5_enzyme_access"),
    Conversion21644(
        enzyme=enzyme, glycerol=glycerol, atp=atp,
        g3p=g3p, adp=adp, bound_21644=bound_21644,
    ).named("met_gk5_21644"),
    Access(pool=bound_21644, ceiling=4 / T).named("met_gk5_21644_bound_access"),
)
start: dict[Stock, Quantity] = {
    enzyme: 0 * U,
    bound_21644: 0 * U,
}
