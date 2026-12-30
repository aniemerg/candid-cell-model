"""A conditional cytosolic HDDC2 population dephosphorylates dGMP.

Treat dGMP access and cytosolic localization as assumptions in
the phylogenetically annotated 5-prime deoxynucleotidase class.
Keep ribose GMP separate. Free dGMP is shared with GUK1 and DCK.
The released deoxyguanosine and phosphate can feed PNP. Do not
release free guanine before that separate phosphorolysis step.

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
from runs.contributions.l10_dck import dgmp as nucleotide
from runs.contributions.l10_nak import phosphate_c as pi
from runs.contributions.l10_pnp_dg import dg as nucleoside
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion36167(Component):
    source = (
        "RHEA:36167. Q7Z4H3, GO:0002953 IBA. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    nucleoside: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bound_36167: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * nucleotide,
        per_cycle=[move(1, enzyme, bound_36167), spend(1, nucleotide)],
    )
    release = cycle(
        rate=off * bound_36167,
        per_cycle=[move(1, bound_36167, enzyme), form(1, nucleotide)],
    )
    convert = cycle(
        rate=turnover * bound_36167,
        per_cycle=[
            move(1, bound_36167, enzyme),
            form(1, nucleoside),
            form(1, pi),
        ],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_hddc2", U)
bound_36167 = cell.stock(cytosol, "hddc2_bound_nucleotide_36167", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enzyme, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_hddc2_enzyme_access"),
    Conversion36167(
        enzyme=enzyme, nucleotide=nucleotide, nucleoside=nucleoside,
        pi=pi, bound_36167=bound_36167,
    ).named("met_hddc2_36167"),
    Access(pool=bound_36167, ceiling=4 / T).named("met_hddc2_36167_bound_access"),
)
start: dict[Stock, Quantity] = {
    enzyme: 0 * U,
    bound_36167: 0 * U,
}
