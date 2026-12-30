"""PGGHG hydrolyzes glucose from a glucosylgalactosylhydroxylysine site.

Use a conditional accessible cohort of collagen-derived peptide
sites. Cytosolic exposure and transport after collagen breakdown
are uncharacterized here. In particular, the unseparated folded
procollagen cohort of l02_plod1 cannot be allocated as a uniformly
diglycosylated substrate. Keep the peptide and galactose together
on hydroxylysine. Release one glucose into the free pool used by
hexokinase. No peptide hydrolysis or secondary galactose release
occurs. No continuing input of collagen fragments is assumed.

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
from runs.contributions.l08_trarg1 import glucose
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion11068(Component):
    source = (
        "RHEA:11068. Q32M88, PMID 26682924. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    glucose: Stock = reads_amount(U)
    bound_11068: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * capped,
        per_cycle=[move(1, enzyme, bound_11068), spend(1, capped)],
    )
    release = cycle(
        rate=off * bound_11068,
        per_cycle=[move(1, bound_11068, enzyme), form(1, capped)],
    )
    convert = cycle(
        rate=turnover * bound_11068,
        per_cycle=[
            move(1, bound_11068, enzyme),
            form(1, exposed),
            form(1, glucose),
        ],
        publish_extent=True,
    )


capped = cell.stock(cytosol, "collagen_peptide_glc_gal_hyl", U)
exposed = cell.stock(cytosol, "collagen_peptide_gal_hyl", U)
enzyme = cell.stock(cytosol, "collagen_fragment_pgghg", U)
bound_11068 = cell.stock(cytosol, "pgghg_collagen_bound_capped_11068", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enzyme, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_pgghg_collagen_enzyme_access"),
    Conversion11068(
        enzyme=enzyme, capped=capped, exposed=exposed,
        glucose=glucose, bound_11068=bound_11068,
    ).named("met_pgghg_collagen_11068"),
    Access(pool=bound_11068, ceiling=4 / T).named("met_pgghg_collagen_11068_bound_access"),
)
start: dict[Stock, Quantity] = {
    capped: 0 * U,
    exposed: 0 * U,
    enzyme: 0 * U,
    bound_11068: 0 * U,
}
