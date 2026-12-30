"""A conditional LDHAL6B population couples L-lactate and NAD+ to pyruvate.

Assume competent soluble cytosolic sites in a compatible cell.
No tetramer composition is assigned. Both directions share the
lactate available to MCT1 and pyruvate supplied by PKLR. Oxidation
uses NAD+ and returns NADH. Reduction reverses both changes while
retaining the three-carbon skeleton. Keep D-lactate separate. The
symmetric apparent rates are a local approximation and do not set
a measured equilibrium or a ratio to canonical LDH activity.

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
from runs.contributions.l06_ldh4 import lactate
from runs.contributions.l06_ldh4 import nad
from runs.contributions.l06_ldh4 import nadh
from runs.contributions.l10_pyruvate import pyruvate
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion23444(Component):
    source = (
        "RHEA:23444. Q9BYZ2, GO:0004459 TAS, Reactome R-HSA-6807826. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    lactate: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    pyruvate: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    bound_23444: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * lactate,
        per_cycle=[move(1, enzyme, bound_23444), spend(1, lactate)],
    )
    release = cycle(
        rate=off * bound_23444,
        per_cycle=[move(1, bound_23444, enzyme), form(1, lactate)],
    )
    convert = cycle(
        rate=turnover * bound_23444 * nad / (half + nad),
        per_cycle=[
            move(1, bound_23444, enzyme),
            spend(1, nad),
            form(1, pyruvate),
            form(1, nadh),
        ],
        publish_extent=True,
    )


class Conversion23444Reverse(Component):
    source = (
        "RHEA:23444. Q9BYZ2, GO:0004459 TAS, Reactome R-HSA-6807826. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    pyruvate: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    lactate: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    bound_23444_back: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * pyruvate,
        per_cycle=[move(1, enzyme, bound_23444_back), spend(1, pyruvate)],
    )
    release = cycle(
        rate=off * bound_23444_back,
        per_cycle=[move(1, bound_23444_back, enzyme), form(1, pyruvate)],
    )
    convert = cycle(
        rate=turnover * bound_23444_back * nadh / (half + nadh),
        per_cycle=[
            move(1, bound_23444_back, enzyme),
            spend(1, nadh),
            form(1, lactate),
            form(1, nad),
        ],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_ldhal6b_sites", U)
bound_23444 = cell.stock(cytosol, "ldhal6b_bound_lactate_23444", U)
bound_23444_back = cell.stock(cytosol, "ldhal6b_bound_pyruvate_23444_back", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enzyme, 0.1 / T, source="Assume a 10 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_ldhal6b_enzyme_access"),
    Conversion23444(
        enzyme=enzyme, lactate=lactate, nad=nad,
        pyruvate=pyruvate, nadh=nadh, bound_23444=bound_23444,
    ).named("met_ldhal6b_23444"),
    Access(pool=bound_23444, ceiling=4 / T).named("met_ldhal6b_23444_bound_access"),
    Conversion23444Reverse(
        enzyme=enzyme, pyruvate=pyruvate, nadh=nadh,
        lactate=lactate, nad=nad, bound_23444_back=bound_23444_back,
    ).named("met_ldhal6b_23444_back"),
    Access(pool=bound_23444_back, ceiling=4 / T).named("met_ldhal6b_23444_back_bound_access"),
)
start: dict[Stock, Quantity] = {
    enzyme: 0 * U,
    bound_23444: 0 * U,
    bound_23444_back: 0 * U,
}
