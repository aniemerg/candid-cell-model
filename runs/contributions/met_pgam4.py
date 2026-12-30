"""Primed PGAM4 sites interconvert phosphoglycerates in the cytosol.

Count catalytically primed sites in an optional compatible cell.
Treat the transient bisphosphate as internal to each transfer.
Keep all three carbons and one free-metabolite phosphate. The
3-phosphoglycerate stock competes with PHGDH and the 2-isomer feeds
enolase. Assume symmetric effective rates as a reversible comparison,
without importing a fitted equilibrium or the PEP response of PGAM2.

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
from runs.contributions.l10_gapdh import pg3 as three
from runs.contributions.l10_phgdh import pg2 as two
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion15901(Component):
    source = (
        "RHEA:15901. Q8N0Y7, GO:0004619 IMP, PMID 22590500. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    bound_15901: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * three,
        per_cycle=[move(1, enzyme, bound_15901), spend(1, three)],
    )
    release = cycle(
        rate=off * bound_15901,
        per_cycle=[move(1, bound_15901, enzyme), form(1, three)],
    )
    convert = cycle(
        rate=turnover * bound_15901,
        per_cycle=[
            move(1, bound_15901, enzyme),
            form(1, two),
        ],
        publish_extent=True,
    )


class Conversion15901Reverse(Component):
    source = (
        "RHEA:15901. Q8N0Y7, GO:0004619 IMP, PMID 22590500. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    bound_15901_back: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * two,
        per_cycle=[move(1, enzyme, bound_15901_back), spend(1, two)],
    )
    release = cycle(
        rate=off * bound_15901_back,
        per_cycle=[move(1, bound_15901_back, enzyme), form(1, two)],
    )
    convert = cycle(
        rate=turnover * bound_15901_back,
        per_cycle=[
            move(1, bound_15901_back, enzyme),
            form(1, three),
        ],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_primed_pgam4", U)
bound_15901 = cell.stock(cytosol, "pgam4_bound_three_15901", U)
bound_15901_back = cell.stock(cytosol, "pgam4_bound_two_15901_back", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enzyme, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_pgam4_enzyme_access"),
    Conversion15901(
        enzyme=enzyme, three=three, two=two,
        bound_15901=bound_15901,
    ).named("met_pgam4_15901"),
    Access(pool=bound_15901, ceiling=4 / T).named("met_pgam4_15901_bound_access"),
    Conversion15901Reverse(
        enzyme=enzyme, two=two, three=three,
        bound_15901_back=bound_15901_back,
    ).named("met_pgam4_15901_back"),
    Access(pool=bound_15901_back, ceiling=4 / T).named("met_pgam4_15901_back_bound_access"),
)
start: dict[Stock, Quantity] = {
    enzyme: 0 * U,
    bound_15901: 0 * U,
    bound_15901_back: 0 * U,
}
