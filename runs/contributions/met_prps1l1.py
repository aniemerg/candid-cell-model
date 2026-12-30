"""PRPS1L1 supplies phosphoribosyl diphosphate from ribose 5-phosphate.

Assume the phylogenetically assigned activity in a conditional
cytosolic population, permissive Mg and phosphate, and rapidly
exchanging PRPP through nuclear pores as in l01_rbks. RBKS and
ADPRM supply ribose 5-phosphate. One ATP yields one AMP and
transfers both remaining phosphates to PRPP available to NAMPT.
There is no free PPi release at this step. Keep PRPS1 distinct.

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
from runs.contributions.l05_adprm import r5p as pentose
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l10_exchange import atp_c as atp
from runs.contributions.l12_nampt import prpp
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion15609(Component):
    source = (
        "RHEA:15609. P21108, GO:0004749 IBA. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    pentose: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    prpp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    bound_15609: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * pentose,
        per_cycle=[move(1, enzyme, bound_15609), spend(1, pentose)],
    )
    release = cycle(
        rate=off * bound_15609,
        per_cycle=[move(1, bound_15609, enzyme), form(1, pentose)],
    )
    convert = cycle(
        rate=turnover * bound_15609 * atp / (half + atp),
        per_cycle=[
            move(1, bound_15609, enzyme),
            spend(1, atp),
            form(1, prpp),
            form(1, amp),
        ],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_prps1l1", U)
bound_15609 = cell.stock(cytosol, "prps1l1_bound_pentose_15609", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enzyme, 0.1 / T, source="Assume a 10 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_prps1l1_enzyme_access"),
    Conversion15609(
        enzyme=enzyme, pentose=pentose, atp=atp,
        prpp=prpp, amp=amp, bound_15609=bound_15609,
    ).named("met_prps1l1_15609"),
    Access(pool=bound_15609, ceiling=4 / T).named("met_prps1l1_15609_bound_access"),
)
start: dict[Stock, Quantity] = {
    enzyme: 0 * U,
    bound_15609: 0 * U,
}
