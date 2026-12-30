"""Surface VNN2 hydrolyzes the extracellular R-pantetheine shared with VNN1.

Reactome R-HSA-8940388 provides plasma membrane context. Assume an
accessible outer site and the same external aliquot as VNN1. The
reduced amide yields one free R-pantothenate accessible to SMVT and
one cysteamine. No oxidation, disulfide cleavage, cytosolic pantetheine
transfer or direct delivery to pantothenate kinase is implied. Keep
the external thiol separate from intracellular cysteamine.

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
from runs.contributions.l08_smvt import vitamin
from runs.contributions.l10_vnn1 import substrate
from runs.contributions.l10_vnn1 import thiol
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion13445(Component):
    source = (
        "RHEA:13445. O95498, GO:0017159, PMID 11491533 (IDA). "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    vitamin: Stock = reads_amount(U)
    thiol: Stock = reads_amount(U)
    bound_13445: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * substrate,
        per_cycle=[move(1, enzyme, bound_13445), spend(1, substrate)],
    )
    release = cycle(
        rate=off * bound_13445,
        per_cycle=[move(1, bound_13445, enzyme), form(1, substrate)],
    )
    convert = cycle(
        rate=turnover * bound_13445,
        per_cycle=[
            move(1, bound_13445, enzyme),
            form(1, vitamin),
            form(1, thiol),
        ],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "surface_vnn2_pantetheinase", U)
bound_13445 = cell.stock(cytosol, "outside_vnn2_bound_substrate_13445", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enzyme, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_vnn2_enzyme_access"),
    Conversion13445(
        enzyme=enzyme, substrate=substrate, vitamin=vitamin,
        thiol=thiol, bound_13445=bound_13445,
    ).named("met_vnn2_13445"),
    Access(pool=bound_13445, ceiling=4 / T).named("met_vnn2_13445_bound_access"),
)
start: dict[Stock, Quantity] = {
    enzyme: 0 * U,
    bound_13445: 0 * U,
}
