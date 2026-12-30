"""Renalase returns noncanonical 1,2- and 1,6-dihydro-NADP to NADP+.

Use only the conditional cytosolic FAD enzyme from l06_rnls.
Secreted protein need not retain flavin (PMID 25910647). Occupancy
competes with nonphosphorylated isomers. Dissociation returns FAD
enzyme, whereas successful oxidation yields FADH2 enzyme. The existing
reset uses one O2 and forms one peroxide per reduced flavin returned
to FAD. Count both free redox forms and occupied complexes for enzyme
conservation. Recovered NADP+ enters the common cytosolic pool.
Do not spend ordinary 1,4-NADPH or transfer the measured rate ratio
of nonphosphorylated isomers to these alternative substrates.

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
from runs.contributions.l06_rnls import active as enzyme
from runs.contributions.l06_rnls import reduced
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion40399(Component):
    source = (
        "RHEA:40399. Q5VYX0, PMIDs 23964689 and 25531177. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    nadp: Stock = reads_amount(U)
    bound_40399: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * two,
        per_cycle=[move(1, enzyme, bound_40399), spend(1, two)],
    )
    release = cycle(
        rate=off * bound_40399,
        per_cycle=[move(1, bound_40399, enzyme), form(1, two)],
    )
    convert = cycle(
        rate=turnover * bound_40399,
        per_cycle=[
            move(1, bound_40399, reduced),
            form(1, nadp),
        ],
        publish_extent=True,
    )


class Conversion48000(Component):
    source = (
        "RHEA:48000. Q5VYX0, PMIDs 23964689 and 25531177. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    nadp: Stock = reads_amount(U)
    bound_48000: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * six,
        per_cycle=[move(1, enzyme, bound_48000), spend(1, six)],
    )
    release = cycle(
        rate=off * bound_48000,
        per_cycle=[move(1, bound_48000, enzyme), form(1, six)],
    )
    convert = cycle(
        rate=turnover * bound_48000,
        per_cycle=[
            move(1, bound_48000, reduced),
            form(1, nadp),
        ],
        publish_extent=True,
    )


two = cell.stock(cytosol, "dihydro_nadp_1_2", U)
six = cell.stock(cytosol, "dihydro_nadp_1_6", U)
bound_40399 = cell.stock(cytosol, "rnls_nadp_bound_two_40399", U)
bound_48000 = cell.stock(cytosol, "rnls_nadp_bound_six_48000", U)
parts: tuple[Component, ...] = (
    Conversion40399(
        enzyme=enzyme, two=two, nadp=nadp,
        bound_40399=bound_40399, reduced=reduced,
    ).named("met_rnls_nadp_40399"),
    Access(pool=bound_40399, ceiling=4 / T).named("met_rnls_nadp_40399_bound_access"),
    Conversion48000(
        enzyme=enzyme, six=six, nadp=nadp,
        bound_48000=bound_48000, reduced=reduced,
    ).named("met_rnls_nadp_48000"),
    Access(pool=bound_48000, ceiling=4 / T).named("met_rnls_nadp_48000_bound_access"),
)
start: dict[Stock, Quantity] = {
    two: 0 * U,
    six: 0 * U,
    bound_40399: 0 * U,
    bound_48000: 0 * U,
}
