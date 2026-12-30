"""Cytosolic NT5C1B returns AMP to adenosine and orthophosphate.

Assume AMP is an accessible representative of the annotated
ribonucleoside 5-prime monophosphate class. No kinetic preference
or deoxynucleotide hydrolysis is inferred. Occupancy withholds AMP
from AK1. Each hydrolysis releases one phosphate and adenosine for
ENT1 exchange without cleaving its glycosidic bond. Treat allosteric
state as part of the active fraction.

The enzyme stock counts active sites. Effective supply includes
synthesis, assembly, maturation and delivery to the indicated face.
Assume a low maintained population. Initial supply balances loss of
0.05 U free sites, independent of substrate. Only free sites undergo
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
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l08_ent1 import cyt as adenosine
from runs.contributions.l10_nak import phosphate_c as pi
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion12484(Component):
    source = (
        "RHEA:12484. Q96P26, GO:0008253 TAS, Reactome R-HSA-109415. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    adenosine: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bound_12484: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * amp,
        per_cycle=[move(1, enzyme, bound_12484), spend(1, amp)],
    )
    release = cycle(
        rate=off * bound_12484,
        per_cycle=[move(1, bound_12484, enzyme), form(1, amp)],
    )
    convert = cycle(
        rate=turnover * bound_12484,
        per_cycle=[
            move(1, bound_12484, enzyme),
            form(1, adenosine),
            form(1, pi),
        ],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_nt5c1b", U)
bound_12484 = cell.stock(cytosol, "nt5c1b_bound_amp_12484", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0.05 * 0.02 * U / T, source="Assume effective delivery balancing 0.05 U free enzyme."),
    degradation(enzyme, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_nt5c1b_enzyme_access"),
    Conversion12484(
        enzyme=enzyme, amp=amp, adenosine=adenosine,
        pi=pi, bound_12484=bound_12484,
    ).named("met_nt5c1b_12484"),
    Access(pool=bound_12484, ceiling=4 / T).named("met_nt5c1b_12484_bound_access"),
)
start: dict[Stock, Quantity] = {
    enzyme: 0.05 * U,
    bound_12484: 0 * U,
}
