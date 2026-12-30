"""A conditional SLC25A47 route couples cytosolic and matrix NAD+.

Use only a hypothetical inner membrane population in the annotated
NAD+ transport mode. Assume rapid outer membrane access and net
uptake during matrix demand. Borrow the 8 U permissive respiratory
drive scale of l03_slc25a51 without transferring its affinity or
charging an unsupported proton stoichiometry. Each oxidized cofactor
withdrawn from LDH can enter mitochondrial oxidation. Keep NADH
and NADP+ separate. Neither specificity nor an in-cell uptake rate
is independently established by this conditional calculation.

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
from runs.contributions.l03_oxidation import nad as inside
from runs.contributions.l06_ldh4 import nad as outside
from runs.contributions.l10_respiration import gradient as drive
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Conversion65408(Component):
    source = (
        "RHEA:65408. Q6Q0C1, PMID 36804859, GO:0022857 IBA. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    bound_65408: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    ki = parameter(8 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * outside * drive / (ki + drive),
        per_cycle=[move(1, enzyme, bound_65408), spend(1, outside)],
    )
    release = cycle(
        rate=off * bound_65408,
        per_cycle=[move(1, bound_65408, enzyme), form(1, outside)],
    )
    convert = cycle(
        rate=turnover * bound_65408,
        per_cycle=[
            move(1, bound_65408, enzyme),
            form(1, inside),
        ],
        publish_extent=True,
    )


enzyme = cell.stock(matrix, "inner_membrane_slc25a47", U)
bound_65408 = cell.stock(matrix, "slc25a47_bound_outside_65408", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enzyme, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_slc25a47_enzyme_access"),
    Conversion65408(
        enzyme=enzyme, outside=outside, inside=inside,
        bound_65408=bound_65408, drive=drive,
    ).named("met_slc25a47_65408"),
    Access(pool=bound_65408, ceiling=4 / T).named("met_slc25a47_65408_bound_access"),
)
start: dict[Stock, Quantity] = {
    enzyme: 0 * U,
    bound_65408: 0 * U,
}
