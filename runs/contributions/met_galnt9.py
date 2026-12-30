"""Golgi GALNT9 initiates a compatible O-GalNAc cohort for core 1 synthesis.

Interpret the accessible sites of l01_galnt1 as a conditional
shared serine cohort compatible with GALNT9, GALNT1 and C1GALT1.
No sequence-specific acceptance is inferred. Both initiating
transferases compete for UDP-GalNAc and bare sites. Each new site
releases one luminal UDP and retains one GalNAc for core 1 extension.
Assume competent Mn-loaded enzyme and rapid luminal donor mixing.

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
from runs.contributions.l01_galnt1 import bare
from runs.contributions.l01_galnt1 import donor
from runs.contributions.l01_galnt1 import initiated as modified
from runs.contributions.l03_dystroglycan import udp
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion23956(Component):
    source = (
        "RHEA:23956. Q9HCQ5, PMID 12407114. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    bound_23956: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * bare,
        per_cycle=[move(1, enzyme, bound_23956), spend(1, bare)],
    )
    release = cycle(
        rate=off * bound_23956,
        per_cycle=[move(1, bound_23956, enzyme), form(1, bare)],
    )
    convert = cycle(
        rate=turnover * bound_23956 * donor / (half + donor),
        per_cycle=[
            move(1, bound_23956, enzyme),
            spend(1, donor),
            form(1, modified),
            form(1, udp),
        ],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "golgi_active_galnt9", U)
bound_23956 = cell.stock(cytosol, "galnt9_bound_bare_23956", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0.05 * 0.02 * U / T, source="Assume effective delivery balancing 0.05 U free enzyme."),
    degradation(enzyme, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_galnt9_enzyme_access"),
    Conversion23956(
        enzyme=enzyme, bare=bare, donor=donor,
        modified=modified, udp=udp, bound_23956=bound_23956,
    ).named("met_galnt9_23956"),
    Access(pool=bound_23956, ceiling=4 / T).named("met_galnt9_23956_bound_access"),
)
start: dict[Stock, Quantity] = {
    enzyme: 0.05 * U,
    bound_23956: 0 * U,
}
