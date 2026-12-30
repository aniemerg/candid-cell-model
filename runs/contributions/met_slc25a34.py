"""SLC25A34 can couple mitochondrial sulfate to L-malate counterexchange.

Select L-malate as a candidate dicarboxylate, without inferring a
measured preference. Assume sulfate access from the intermembrane
SUOX product and rapid outer membrane malate equilibration. Each
successful exchange moves one sulfate and one malate in opposite
directions. Matrix malate remains available to MDH2 and sulfate
to UCP5. Assume equal accessible volumes, symmetric encounter
parameters and no uniport. Sulfite and sulfate remain distinct.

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
from runs.contributions.l01_gphn import sulfate as so
from runs.contributions.l03_slc25a10 import malate_c as mo
from runs.contributions.l03_slc25a10 import malate_m as mi
from runs.contributions.l03_ucp5 import sulfate as si
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Conversion76595(Component):
    source = (
        "RHEA:76595. Q6PIV7, PMID 18682385. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    so: Stock = reads_amount(U)
    mi: Stock = reads_amount(U)
    si: Stock = reads_amount(U)
    mo: Stock = reads_amount(U)
    bound_76595: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * so,
        per_cycle=[move(1, enzyme, bound_76595), spend(1, so)],
    )
    release = cycle(
        rate=off * bound_76595,
        per_cycle=[move(1, bound_76595, enzyme), form(1, so)],
    )
    convert = cycle(
        rate=turnover * bound_76595 * mi / (half + mi),
        per_cycle=[
            move(1, bound_76595, enzyme),
            spend(1, mi),
            form(1, si),
            form(1, mo),
        ],
        publish_extent=True,
    )


class Conversion76595Reverse(Component):
    source = (
        "RHEA:76595. Q6PIV7, PMID 18682385. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    si: Stock = reads_amount(U)
    mo: Stock = reads_amount(U)
    so: Stock = reads_amount(U)
    mi: Stock = reads_amount(U)
    bound_76595_back: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * si,
        per_cycle=[move(1, enzyme, bound_76595_back), spend(1, si)],
    )
    release = cycle(
        rate=off * bound_76595_back,
        per_cycle=[move(1, bound_76595_back, enzyme), form(1, si)],
    )
    convert = cycle(
        rate=turnover * bound_76595_back * mo / (half + mo),
        per_cycle=[
            move(1, bound_76595_back, enzyme),
            spend(1, mo),
            form(1, so),
            form(1, mi),
        ],
        publish_extent=True,
    )


enzyme = cell.stock(matrix, "inner_membrane_slc25a34", U)
bound_76595 = cell.stock(matrix, "slc25a34_bound_so_76595", U)
bound_76595_back = cell.stock(matrix, "slc25a34_bound_si_76595_back", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enzyme, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_slc25a34_enzyme_access"),
    Conversion76595(
        enzyme=enzyme, so=so, mi=mi,
        si=si, mo=mo, bound_76595=bound_76595,
    ).named("met_slc25a34_76595"),
    Access(pool=bound_76595, ceiling=4 / T).named("met_slc25a34_76595_bound_access"),
    Conversion76595Reverse(
        enzyme=enzyme, si=si, mo=mo,
        so=so, mi=mi, bound_76595_back=bound_76595_back,
    ).named("met_slc25a34_76595_back"),
    Access(pool=bound_76595_back, ceiling=4 / T).named("met_slc25a34_76595_back_bound_access"),
)
start: dict[Stock, Quantity] = {
    enzyme: 0 * U,
    bound_76595: 0 * U,
    bound_76595_back: 0 * U,
}
