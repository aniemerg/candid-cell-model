"""CPX-26417 and RefSeq Gene 4809. SNU13 binds U4 RNA.
Supply optional nuclear U4 with the complete heptameric Sm core
(SmB,D1,D2,D3,E,F,G). Reserve one SNU13 then a matched PRPF3
and PRPF4 allotment per U4 unit entering SART3-mediated pairing.
Treat the last commitment as availability for di-snRNP assembly,
without assigning exact protein arrival relative to U6 annealing.
Count committed partners through U4 recycling. Existing preloaded
U4 routes are independent inputs.

Compare fixed SNU13 and U3 inputs with and without U4 cores for
NUFIP1 engagement and U4/U6 pairing. Count one SNU13 in held and
one per completion, one Sm core per supplied RNA, and equal
commitment of PRPF3 and PRPF4.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l04_u46 import u4
from runs.contributions.l06_nufip1 import snu
from runs.nuclear_inventory import cell, nucleus


class U4Recruitment(Component):
    source = "Borrow 1 T unit-partner capture from NUFIP1 and SmE placement."
    core: Stock = reads_amount(U)
    snu: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=association * core * snu,
                 per_cycle=[move(1, core, held), spend(1, snu)])
    finish = cycle(rate=association * held * partners,
                   per_cycle=[move(1, held, particle), spend(1, partners)], publish_extent=True)


core = cell.stock(nucleus, "u4_sm_core", U)
held = cell.stock(nucleus, "u4_sm_snu13", U)
partners = cell.stock(nucleus, "available_prpf3_prpf4", U)
parts: tuple[Component, ...] = (U4Recruitment(core=core, snu=snu, held=held, partners=partners, particle=u4),)
start: dict[Stock, Quantity] = {s: 0 * U for s in (core, held, partners)}
