"""Outward GDPD5 recovers external choline from glycerophosphocholine.

Use the outside-label convention of l08_cht1 and assume soluble
substrate access to an outward-facing cohort. The fixed reaction
identity comes from UniProt. Activity evidence for a membrane enzyme
does not set the exposure or supply of this soluble substrate.
Cleavage leaves phosphate on extracellular glycerol 3-phosphate
and gives one free choline to CHT1. Keep this pool separate from
cytosolic GPCPD1 and any protein-anchor processing.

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
from runs.contributions.l08_cht1 import outside as choline
from runs.contributions.met_bath_g3p import g3p
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion16061(Component):
    source = (
        "RHEA:16061. Q8WTR4, GO:0004620 IDA, PMID 27693046. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    gpc: Stock = reads_amount(U)
    g3p: Stock = reads_amount(U)
    choline: Stock = reads_amount(U)
    bound_16061: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * gpc,
        per_cycle=[move(1, enzyme, bound_16061), spend(1, gpc)],
    )
    release = cycle(
        rate=off * bound_16061,
        per_cycle=[move(1, bound_16061, enzyme), form(1, gpc)],
    )
    convert = cycle(
        rate=turnover * bound_16061,
        per_cycle=[
            move(1, bound_16061, enzyme),
            form(1, g3p),
            form(1, choline),
        ],
        publish_extent=True,
    )


gpc = cell.stock(cytosol, "outside_glycerophosphocholine", U)
enzyme = cell.stock(cytosol, "surface_outward_gdpd5", U)
bound_16061 = cell.stock(cytosol, "outside_gdpd5_bound_gpc_16061", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enzyme, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_gdpd5_enzyme_access"),
    Conversion16061(
        enzyme=enzyme, gpc=gpc, g3p=g3p,
        choline=choline, bound_16061=bound_16061,
    ).named("met_gdpd5_16061"),
    Access(pool=bound_16061, ceiling=4 / T).named("met_gdpd5_16061_bound_access"),
)
start: dict[Stock, Quantity] = {
    gpc: 0 * U,
    enzyme: 0 * U,
    bound_16061: 0 * U,
}
