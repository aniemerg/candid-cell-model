"""TIGAR hydrolyzes the PFKFB product to fructose 6-phosphate and phosphate.

Use a cytosolic population consistent with PMID 23185017. Preserve
the hexose and its C6 phosphate. Release only the C2 phosphate.
Existing PFKFB enzymes can restore the regulator using ATP or consume
it. FBP1 responds to its free amount. Do not remove the 1,6 isomer,
duplicate FBP1 catalysis, or infer that the 2,6 isomer dominates
TIGAR turnover in a particular tissue.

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
from runs.contributions.l01_pfkfb4 import f26bp as regulator
from runs.contributions.l10_fbp2 import f6p as sugar
from runs.contributions.l10_nak import phosphate_c as pi
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion17289(Component):
    source = (
        "RHEA:17289. Q9NQ88, GO:0004331, PMID 19015259 (IDA). "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bound_17289: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * regulator,
        per_cycle=[move(1, enzyme, bound_17289), spend(1, regulator)],
    )
    release = cycle(
        rate=off * bound_17289,
        per_cycle=[move(1, bound_17289, enzyme), form(1, regulator)],
    )
    convert = cycle(
        rate=turnover * bound_17289,
        per_cycle=[
            move(1, bound_17289, enzyme),
            form(1, sugar),
            form(1, pi),
        ],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "cytosolic_tigar", U)
bound_17289 = cell.stock(cytosol, "tigar_bound_regulator_17289", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enzyme, 0.1 / T, source="Assume a 10 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_tigar_enzyme_access"),
    Conversion17289(
        enzyme=enzyme, regulator=regulator, sugar=sugar,
        pi=pi, bound_17289=bound_17289,
    ).named("met_tigar_17289"),
    Access(pool=bound_17289, ceiling=4 / T).named("met_tigar_17289_bound_access"),
)
start: dict[Stock, Quantity] = {
    enzyme: 0 * U,
    bound_17289: 0 * U,
}
