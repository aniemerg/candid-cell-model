"""Outer surface ALPI can supply glycerol and extracellular phosphate.

Assume a GPI-anchored, metal-loaded brush border population. Take
sn-glycerol 3-phosphate as a conditional substrate of the annotated
phosphate monoester class. A shared extracellular cohort can receive
the GDPD5 product if present. Do not withdraw cytosolic glycerol
3-phosphate. One glycerol returns to the AQP3 reservoir and one
phosphate to the apical transport reservoir. The assumed enzyme
and substrate overlap is not a measurement of intestinal exposure.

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
from runs.contributions.l06_plpp3 import phosphate as pi
from runs.contributions.l08_aqp3 import outside as glycerol
from runs.contributions.met_bath_g3p import g3p
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion15017(Component):
    source = (
        "RHEA:15017. P09923, Reactome R-HSA-8878787. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    g3p: Stock = reads_amount(U)
    glycerol: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bound_15017: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * g3p,
        per_cycle=[move(1, enzyme, bound_15017), spend(1, g3p)],
    )
    release = cycle(
        rate=off * bound_15017,
        per_cycle=[move(1, bound_15017, enzyme), form(1, g3p)],
    )
    convert = cycle(
        rate=turnover * bound_15017,
        per_cycle=[
            move(1, bound_15017, enzyme),
            form(1, glycerol),
            form(1, pi),
        ],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "outward_active_alpi", U)
bound_15017 = cell.stock(cytosol, "outside_alpi_bound_g3p_15017", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enzyme, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_alpi_enzyme_access"),
    Conversion15017(
        enzyme=enzyme, g3p=g3p, glycerol=glycerol,
        pi=pi, bound_15017=bound_15017,
    ).named("met_alpi_15017"),
    Access(pool=bound_15017, ceiling=4 / T).named("met_alpi_15017_bound_access"),
)
start: dict[Stock, Quantity] = {
    enzyme: 0 * U,
    bound_15017: 0 * U,
}
