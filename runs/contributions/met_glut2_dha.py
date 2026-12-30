"""Basolateral GLUT2 alternates between hexose and dehydroascorbate transport.

Treat the external dehydroascorbate accessible to GLUT14 and
GLUT1 as the same interstitial fluid in this cell. Couple both
directions to free GLUT2 through transient occupation. Preserve
the intact oxidized ascorbate until reduction by other enzymes.
No proton, sodium or redox cofactor is spent by GLUT2. Assume a
symmetric scale and comparable accessible volumes. The facilitated
transport annotation does not determine tissue-specific affinity.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_clic1 import dha as internal
from runs.contributions.l08_glut14 import external
from runs.contributions.l08_glut2 import carrier as enzyme
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion60380(Component):
    source = (
        "RHEA:60380. P11168, PMID 23396969. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    bound_60380: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * external,
        per_cycle=[move(1, enzyme, bound_60380), spend(1, external)],
    )
    release = cycle(
        rate=off * bound_60380,
        per_cycle=[move(1, bound_60380, enzyme), form(1, external)],
    )
    convert = cycle(
        rate=turnover * bound_60380,
        per_cycle=[
            move(1, bound_60380, enzyme),
            form(1, internal),
        ],
        publish_extent=True,
    )


class Conversion60380Reverse(Component):
    source = (
        "RHEA:60380. P11168, PMID 23396969. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    bound_60380_back: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * internal,
        per_cycle=[move(1, enzyme, bound_60380_back), spend(1, internal)],
    )
    release = cycle(
        rate=off * bound_60380_back,
        per_cycle=[move(1, bound_60380_back, enzyme), form(1, internal)],
    )
    convert = cycle(
        rate=turnover * bound_60380_back,
        per_cycle=[
            move(1, bound_60380_back, enzyme),
            form(1, external),
        ],
        publish_extent=True,
    )


bound_60380 = cell.stock(cytosol, "glut2_dha_bound_external_60380", U)
bound_60380_back = cell.stock(cytosol, "glut2_dha_bound_internal_60380_back", U)
parts: tuple[Component, ...] = (
    Conversion60380(
        enzyme=enzyme, external=external, internal=internal,
        bound_60380=bound_60380,
    ).named("met_glut2_dha_60380"),
    Access(pool=bound_60380, ceiling=4 / T).named("met_glut2_dha_60380_bound_access"),
    Conversion60380Reverse(
        enzyme=enzyme, internal=internal, external=external,
        bound_60380_back=bound_60380_back,
    ).named("met_glut2_dha_60380_back"),
    Access(pool=bound_60380_back, ceiling=4 / T).named("met_glut2_dha_60380_back_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_60380: 0 * U,
    bound_60380_back: 0 * U,
}
