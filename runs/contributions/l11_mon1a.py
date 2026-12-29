"""Optional MON1A recruitment into the same Rab conversion as MON1B.

A pulse of soluble trimer feeds the active membrane pool. Only free complex
is retired here. Count occupied GEF in both trimer and Rab7A totals.
Vary GTP availability and compare late endosome acquisition of Rab7A-GTP.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, spend, flow, parameter, proportional, reads_amount, share
from runs.contributions import l08_mcc as mcc
from runs.contributions.l10_cyclase import gdp as released, gtp as donor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MembraneBinding(Component):
    source = (
        "CPX-8153 Description (ECO:0005546), unspecified subunit counts. "
        "PMC7239660, reconstituted Mon1-Ccz1 membrane association: 21% "
        "neutral vs 34% with PI3P and PI(3,5)P2. Borrow the latter fraction "
        "as a scale for this variant, not a human occupancy measurement. "
        "At fixed 1 U early membrane, 0.34/(0.34+0.66) gives that fraction "
        "without loss. Assume 1 T relaxation and protection while bound."
    )
    early: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    recruitment = parameter(0.34 / (U * T), nonnegative=True)
    release = parameter(0.66 / T, nonnegative=True)
    ceiling = parameter(1 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    recruit = flow(source=free, target=bound, rate=recruitment * early * free)
    detach = flow(source=bound, target=free, rate=release * bound)


class Rab7Exchange(Component):
    source = (
        "PMC7239660 Rab5-dependent exchange in reconstituted systems. "
        "Binding alone need not confer activity. Use remaining early "
        "membrane as the RAB5 signal as in l08_mcc. Borrow its synthetic "
        "specific activity for GDP release. Q86VX9 PMID 23084991, "
        "doi:10.1038/s41467-020-19032-0 human trimer and Rab7. "
        "Assume nucleotide-free Rab7 retains membrane GEF through "
        "1/(U T) GTP capture. MON1B remains buffered. Limit combined exchange "
        "to one GDP-bound pool per T, twice the initial MON1B-only hazard."
    )
    enzyme: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(1 / T, nonnegative=True)
    access = share(gdp, capacity=ceiling * gdp, grant=proportional)
    empty: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    unload = cycle(rate=activity * enzyme * early * gdp,
                   per_cycle=[move(1, gdp, empty), spend(1, enzyme), form(1, released)])
    activate = cycle(rate=loading * empty * donor,
                     per_cycle=[move(1, empty, gtp), spend(1, donor), form(1, enzyme)],
                     publish_extent=True)


free = cell.stock(cytosol, "soluble_mon1a_ccz1_c18orf8", U)
bound = cell.stock(cytosol, "endosomal_mon1a_ccz1_c18orf8", U)
empty = cell.stock(cytosol, "mon1a_ccz1_c18orf8_empty_rab7a", U)
binding = MembraneBinding(early=mcc.early, free=free, bound=bound)
exchange = Rab7Exchange(enzyme=bound, early=mcc.early, gdp=mcc.gdp, gtp=mcc.gtp,
                        empty=empty, donor=donor, released=released)
supply = synthesis(free, 0 * U / T, source="Pulse only unless ongoing trimer supply is specified.")
loss = degradation(free, 0.1 / T, source="Assume the same 10 T lifetime as MON1B for soluble trimer.")
parts: tuple[Component, ...] = (supply, loss, binding, exchange,
                                Access(pool=bound).named('mon1a_detach_or_exchange'))
# Reference uses MON1B alone. Endogenous MON1A abundance is unknown.
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U, empty: 0 * U}

