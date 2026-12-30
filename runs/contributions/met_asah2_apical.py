"""Apical ASAH2 separates the two hydrophobic chains left after GalCer digestion.

Use a neutral extracellular site conditional on delivery to the
apical surface. The prior galactose cleavage is owned by LCT. Count
only a dietary N-palmitoylsphingosine pulse. Its amide yields one
external palmitate for the FABP1 uptake cohort and one extracellular
sphingosine, shared with the PLPP3 product. Both require subsequent
entry to reach cytosolic reactions. Assume mixing of these external
aliquots. Do not use lysosomal ASAH1 or CERT-accessible ceramide.
The acyl identity and apical expression are replaceable assumptions.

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
from runs.contributions.l01_lct import lipid as cer
from runs.contributions.l06_plpp3 import outside_base as base
from runs.contributions.l08_fabp1 import bath as acid
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion20856(Component):
    source = (
        "RHEA:20856. Q9NR71, GO:0017040, PMID 30154232 (IDA). "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    cer: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    bound_20856: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * cer,
        per_cycle=[move(1, enzyme, bound_20856), spend(1, cer)],
    )
    release = cycle(
        rate=off * bound_20856,
        per_cycle=[move(1, bound_20856, enzyme), form(1, cer)],
    )
    convert = cycle(
        rate=turnover * bound_20856,
        per_cycle=[
            move(1, bound_20856, enzyme),
            form(1, base),
            form(1, acid),
        ],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "apical_asah2", U)
bound_20856 = cell.stock(cytosol, "outside_asah2_apical_bound_cer_20856", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enzyme, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_asah2_apical_enzyme_access"),
    Conversion20856(
        enzyme=enzyme, cer=cer, base=base,
        acid=acid, bound_20856=bound_20856,
    ).named("met_asah2_apical_20856"),
    Access(pool=bound_20856, ceiling=4 / T).named("met_asah2_apical_20856_bound_access"),
)
start: dict[Stock, Quantity] = {
    enzyme: 0 * U,
    bound_20856: 0 * U,
}
