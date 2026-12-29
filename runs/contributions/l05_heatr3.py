"""Q7Z4Q2 Q9H7B2 and PMID 37291423. Transfer the fungal Syo1
assembly order to a conditional human HEATR3 pulse. PMC9647041
supports HEATR3 association with both proteins in humans. Resolve
a second fate of the same imported RPL5 and RPL11 pair. The carrier
can remain through 5S RNA capture, returning only upon RPF2/RRS1
handoff. Lump its nuclear exit into that transition.

Set transit here to 1/T and direct release in l05_rpl11 to zero
for this comparison. Vary RPF2 for return of free HEATR3 and
subsequent cargo capture. Count a carrier and both proteins in each
new state. The later one also holds a 5S RNA. After handoff the
existing RRS1 route owns the loaded particle and factor return.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l05_rpl11 as paired, l05_rrs1 as docking
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class Heatr3Escort(Component):
    source = "Optional paired transit. Match 1 T unit-input 5S assembly and RRS1 recruitment."
    loaded: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    rpf2: Stock = reads_amount(U)
    rrs1: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    transit = parameter(0 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    recruitment = parameter(1 / (U * U * T), nonnegative=True)
    enter = flow(source=loaded, target=imported, rate=transit * loaded)
    capture = cycle(rate=binding * imported * rna,
                    per_cycle=[move(1, imported, precursor), spend(1, rna)])
    exchange = cycle(rate=recruitment * precursor * rpf2 * rrs1,
                     per_cycle=[move(1, precursor, ready), spend(1, rpf2), spend(1, rrs1), form(1, carrier)],
                     publish_extent=True)


imported = cell.stock(nucleus, "heatr3_rpl11_rpl5", U)
precursor = cell.stock(nucleus, "heatr3_5s_rnp", U)
parts: tuple[Component, ...] = (
    Heatr3Escort(loaded=paired.loaded, imported=imported, rna=paired.five.rna, precursor=precursor,
                 rpf2=docking.rpf2, rrs1=docking.rrs1, carrier=paired.scaffold, ready=docking.held),
    Access(pool=paired.loaded).named("heatr3_import_access"),
    Access(pool=paired.five.rna).named("free_5s_rna_access"),
)
start: dict[Stock, Quantity] = {imported: 0 * U, precursor: 0 * U}
