"""Q8N5I9. Conditional handoff of PAQosome-bound NOP58 to ZNHIT6.

PMID 33367824 Fig 8D proposes a switch from NOPCHAP1 on empty or
ADP-loaded RUVBL to ZNHIT6 on the ATP state. Model this hypothesis
as an alternative exit from l05_nopchap1 capture. Fold transport
into the encounter with nuclear ZNHIT6 and return of the PAQosome.
Do not produce a second free NOP58 at handoff. Default direct release
remains available and shared ZNHIT6 can still capture free NOP58.

At fixed new NOP58 compare U3 and U8 assembly with handoff present
or absent. One PAQosome ring exchanges its tracked ADP for ATP,
releases NOPCHAP1 and holds NOP58 with ZNHIT6 until hydrolysis.
Return ADP-loaded ring and one phosphate. Count bound nucleotide and
both proteins in the intermediate. Water and proton buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l05_nopchap1 as early, l06_znhit6 as late
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class NopHandoff(Component):
    source = (
        "Assume effective 1/T capture at unit ATP and ZNHIT6 as in basal "
        "release. Borrow l12_r2tp_cycle ring rate (6 x 0.132 Pi/min per "
        "protomer, doi:10.3390/biom10040605) assuming 1 T locally 1 min."
    )
    original: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    switching: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    slot: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    hydrolysis = parameter((6 * 0.132) / T, nonnegative=True)
    handoff = cycle(rate=exchange * original * atp * acceptor,
                    per_cycle=[move(1, original, switching), spend(1, acceptor),
                               form(1, released), move(1, atp, adp)])
    finish = cycle(rate=hydrolysis * switching,
                   per_cycle=[move(1, switching, loaded), form(1, slot), form(1, phosphate)],
                   publish_extent=True)


held = cell.stock(nucleus, "paq_atp_znhit6_nop58", U)
parts: tuple[Component, ...] = (
    NopHandoff(original=early.occupied, acceptor=late.free, switching=held,
               released=early.factor, slot=early.paqosome, loaded=late.loaded,
               atp=early.atp_c, adp=early.adp_c, phosphate=early.phosphate_c),
    RemodelerAccess(pool=early.occupied).named("nopchap1_handoff_access"),
    RemodelerAccess(pool=late.free).named("znhit6_handoff_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
