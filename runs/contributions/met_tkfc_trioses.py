"""Cytosolic TKFC admits two free trioses into distinct glycolytic pools.

GO:0050354 supports D-glyceraldehyde phosphorylation. GO:0004371
supports glycerone phosphorylation. Assume both compete at the same
active site. ALDOB cleavage of fructose 1-phosphate supplies one free
D-glyceraldehyde and one already phosphorylated ketone. Only the free
aldehyde incurs this second phosphorylation cost during that route.
The free glycerone cohort is separate, with no inferred supply.
Each three-carbon substrate gains a single phosphate from ATP and
the product preserves its aldehyde or ketone identity. Triose
phosphate isomerase can redistribute products after their release.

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
from runs.contributions.l10_aldob import glyceraldehyde as aldehyde
from runs.contributions.l10_exchange import adp_c as adp
from runs.contributions.l10_exchange import atp_c as atp
from runs.contributions.l10_fbp2 import dhap
from runs.contributions.l10_fbp2 import gap
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion13941(Component):
    source = (
        "RHEA:13941. Q3LXA3, PMID 32004446 (IDA). "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    bound_13941: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * aldehyde,
        per_cycle=[move(1, enzyme, bound_13941), spend(1, aldehyde)],
    )
    release = cycle(
        rate=off * bound_13941,
        per_cycle=[move(1, bound_13941, enzyme), form(1, aldehyde)],
    )
    convert = cycle(
        rate=turnover * bound_13941 * atp / (half + atp),
        per_cycle=[
            move(1, bound_13941, enzyme),
            spend(1, atp),
            form(1, gap),
            form(1, adp),
        ],
        publish_extent=True,
    )


class Conversion15773(Component):
    source = (
        "RHEA:15773. Q3LXA3, PMID 32004446 (IDA). "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    ketone: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    dhap: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    bound_15773: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * ketone,
        per_cycle=[move(1, enzyme, bound_15773), spend(1, ketone)],
    )
    release = cycle(
        rate=off * bound_15773,
        per_cycle=[move(1, bound_15773, enzyme), form(1, ketone)],
    )
    convert = cycle(
        rate=turnover * bound_15773 * atp / (half + atp),
        per_cycle=[
            move(1, bound_15773, enzyme),
            spend(1, atp),
            form(1, dhap),
            form(1, adp),
        ],
        publish_extent=True,
    )


ketone = cell.stock(cytosol, "dihydroxyacetone", U)
enzyme = cell.stock(cytosol, "active_tkfc", U)
bound_13941 = cell.stock(cytosol, "tkfc_trioses_bound_aldehyde_13941", U)
bound_15773 = cell.stock(cytosol, "tkfc_trioses_bound_ketone_15773", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enzyme, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_tkfc_trioses_enzyme_access"),
    Conversion13941(
        enzyme=enzyme, aldehyde=aldehyde, atp=atp,
        gap=gap, adp=adp, bound_13941=bound_13941,
    ).named("met_tkfc_trioses_13941"),
    Access(pool=bound_13941, ceiling=4 / T).named("met_tkfc_trioses_13941_bound_access"),
    Conversion15773(
        enzyme=enzyme, ketone=ketone, atp=atp,
        dhap=dhap, adp=adp, bound_15773=bound_15773,
    ).named("met_tkfc_trioses_15773"),
    Access(pool=bound_15773, ceiling=4 / T).named("met_tkfc_trioses_15773_bound_access"),
)
start: dict[Stock, Quantity] = {
    ketone: 0 * U,
    enzyme: 0 * U,
    bound_13941: 0 * U,
    bound_15773: 0 * U,
}
