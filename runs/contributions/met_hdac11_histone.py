"""A conditional HDAC11 cohort hydrolyzes an acetylated histone H4 site.

RHEA:58196 describes hydrolytic histone deacetylation. Use one
existing H4 lysine cohort as a representative substrate. The selected
site is a hypothesis and carries no claim of physiological preference.
Binding temporarily withholds the marked site from competing readers.
Hydrolysis restores the site for acetyltransferases and releases one
acetate. Assume rapid acetate access to cytosol through nuclear pores.
There is no free histone synthesis, NAD consumption or ADP-ribose
release on this leg. Use a conservative 0.05/T turnover reference for
a minor histone substrate, independent of other HDAC11 activities.
Use H4 K16 from the nuclear H4 acetylation cohort for this comparison.

The enzyme stock counts active sites. Effective supply includes
synthesis, assembly, maturation and delivery to the indicated face.
The population is optional. Zero initial abundance leaves activity
conditional on an explicit enzyme cohort. Only free sites undergo
first-order loss with an assumed 10 T mean residence. The 4/T access
limit allows binding alongside turnover at ordinary reference amounts.
Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 0.05/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_acy1 import acetate
from runs.contributions.l07_h4 import h4k16_ac as marked
from runs.contributions.l07_h4 import h4k16_free as unmarked
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class Conversion58196(Component):
    source = (
        "RHEA:58196. Q96DB2, PMID 11948178. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    unmarked: Stock = reads_amount(U)
    acetate: Stock = reads_amount(U)
    bound_58196: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    turnover = parameter(0.05 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * marked,
        per_cycle=[move(1, enzyme, bound_58196), spend(1, marked)],
    )
    release = cycle(
        rate=off * bound_58196,
        per_cycle=[move(1, bound_58196, enzyme), form(1, marked)],
    )
    convert = cycle(
        rate=turnover * bound_58196,
        per_cycle=[
            move(1, bound_58196, enzyme),
            form(1, unmarked),
            form(1, acetate),
        ],
        publish_extent=True,
    )


enzyme = cell.stock(nucleus, "nuclear_active_hdac11", U)
bound_58196 = cell.stock(nucleus, "hdac11_histone_bound_marked_58196", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enzyme, 0.1 / T, source="Assume a 10 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_hdac11_histone_enzyme_access"),
    Conversion58196(
        enzyme=enzyme, marked=marked, unmarked=unmarked,
        acetate=acetate, bound_58196=bound_58196,
    ).named("met_hdac11_histone_58196"),
    Access(pool=bound_58196, ceiling=4 / T).named("met_hdac11_histone_58196_bound_access"),
)
start: dict[Stock, Quantity] = {
    enzyme: 0 * U,
    bound_58196: 0 * U,
}
