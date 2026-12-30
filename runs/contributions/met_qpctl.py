"""Golgi QPCTL can cyclize a newly exposed N-terminal glutamine before granule entry.

Use a conditional late Golgi window after PC1 processing in
l02_trh. Assume the exposed glutamine cohort can encounter QPCTL
before granule entry. This timing and access to the TRH tracer are
hypotheses. The source annotation supports the generic reaction.
Count one cyclized site in the existing maturation pool and release
one ammonium in the Golgi lumen. Keep it apart from granule ammonium.
The same site can no longer be cyclized by QPCT in the granule.

The enzyme stock counts active sites. Effective supply includes
synthesis, assembly, maturation and delivery to the indicated face.
The population is optional. Zero initial abundance leaves activity
conditional on an explicit enzyme cohort. Only free sites undergo
first-order loss with an assumed 50 T mean residence. The 4/T access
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
from runs.contributions.l02_qpct import product as cyclized
from runs.contributions.l02_qpct import substrate as exposed
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion23652(Component):
    source = (
        "RHEA:23652. Q9NXS2, PMIDs 18486145 and 21288892. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    cyclized: Stock = reads_amount(U)
    ammonium: Stock = reads_amount(U)
    bound_23652: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * exposed,
        per_cycle=[move(1, enzyme, bound_23652), spend(1, exposed)],
    )
    release = cycle(
        rate=off * bound_23652,
        per_cycle=[move(1, bound_23652, enzyme), form(1, exposed)],
    )
    convert = cycle(
        rate=turnover * bound_23652,
        per_cycle=[
            move(1, bound_23652, enzyme),
            form(1, cyclized),
            form(1, ammonium),
        ],
        publish_extent=True,
    )


ammonium = cell.stock(cytosol, "golgi_ammonium", U)
enzyme = cell.stock(cytosol, "golgi_active_qpctl", U)
bound_23652 = cell.stock(cytosol, "qpctl_bound_exposed_23652", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enzyme, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_qpctl_enzyme_access"),
    Conversion23652(
        enzyme=enzyme, exposed=exposed, cyclized=cyclized,
        ammonium=ammonium, bound_23652=bound_23652,
    ).named("met_qpctl_23652"),
    Access(pool=bound_23652, ceiling=4 / T).named("met_qpctl_23652_bound_access"),
)
start: dict[Stock, Quantity] = {
    ammonium: 0 * U,
    enzyme: 0 * U,
    bound_23652: 0 * U,
}
