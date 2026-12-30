"""Conditional DCPH1 hydrolysis diverts fructose 1-phosphate from ALDOB.

Assume access to the cytosolic KHK product and rapid anomer
equilibration. Only beta-D-fructose 1-phosphate is captured. Restore
free D-fructose and one orthophosphate without producing the two
trioses of ALDOB. Rephosphorylation by KHK would spend one ATP per
pass. The phosphatase itself does not consume ATP or fructose
6-phosphate. Tissue activity and localization remain unresolved.
Assume a beta fraction of 0.25 for capture from the mixed pool.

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
from runs.contributions.l10_aldob import f1p
from runs.contributions.l10_khk import fructose
from runs.contributions.l10_nak import phosphate_c as pi
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion35603(Component):
    source = (
        "RHEA:35603. Q9H993, GO:0103026, PMID 32682077 (IDA). "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    f1p: Stock = reads_amount(U)
    fructose: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bound_35603: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * 0.25 * enzyme * f1p,
        per_cycle=[move(1, enzyme, bound_35603), spend(1, f1p)],
    )
    release = cycle(
        rate=off * bound_35603,
        per_cycle=[move(1, bound_35603, enzyme), form(1, f1p)],
    )
    convert = cycle(
        rate=turnover * bound_35603,
        per_cycle=[
            move(1, bound_35603, enzyme),
            form(1, fructose),
            form(1, pi),
        ],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "cytosol_accessible_dcph1", U)
bound_35603 = cell.stock(cytosol, "dcph1_fructose_bound_f1p_35603", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enzyme, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_dcph1_fructose_enzyme_access"),
    Conversion35603(
        enzyme=enzyme, f1p=f1p, fructose=fructose,
        pi=pi, bound_35603=bound_35603,
    ).named("met_dcph1_fructose_35603"),
    Access(pool=bound_35603, ceiling=4 / T).named("met_dcph1_fructose_35603_bound_access"),
)
start: dict[Stock, Quantity] = {
    enzyme: 0 * U,
    bound_35603: 0 * U,
}
