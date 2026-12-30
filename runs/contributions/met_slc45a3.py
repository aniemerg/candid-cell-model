"""A conditional SLC45A3 cohort takes up intact sucrose with a proton.

Use the annotated symport mode under an initial inward proton
drive. Surface access to the same external sucrose cohort as SI is
a scenario assumption. Each event admits one intact disaccharide
and one exchangeable proton. A competing SI turnover would instead
supply extracellular monosaccharides. No intracellular sucrose
breakdown or natural transporter abundance is assigned.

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
from runs.contributions.l10_mct1 import h_in
from runs.contributions.l10_mct1 import h_out
from runs.contributions.l10_si import sucrose as outside
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion72187(Component):
    source = (
        "RHEA:72187. Q96JT2, GO:0051119 TAS, Reactome R-HSA-8875902. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    h_out: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    h_in: Stock = reads_amount(U)
    bound_72187: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * outside,
        per_cycle=[move(1, enzyme, bound_72187), spend(1, outside)],
    )
    release = cycle(
        rate=off * bound_72187,
        per_cycle=[move(1, bound_72187, enzyme), form(1, outside)],
    )
    convert = cycle(
        rate=turnover * bound_72187 * h_out / (half + h_out),
        per_cycle=[
            move(1, bound_72187, enzyme),
            spend(1, h_out),
            form(1, inside),
            form(1, h_in),
        ],
        publish_extent=True,
    )


inside = cell.stock(cytosol, "sucrose", U)
enzyme = cell.stock(cytosol, "surface_competent_slc45a3", U)
bound_72187 = cell.stock(cytosol, "slc45a3_bound_outside_72187", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enzyme, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_slc45a3_enzyme_access"),
    Conversion72187(
        enzyme=enzyme, outside=outside, h_out=h_out,
        inside=inside, h_in=h_in, bound_72187=bound_72187,
    ).named("met_slc45a3_72187"),
    Access(pool=bound_72187, ceiling=4 / T).named("met_slc45a3_72187_bound_access"),
)
start: dict[Stock, Quantity] = {
    inside: 0 * U,
    enzyme: 0 * U,
    bound_72187: 0 * U,
}
