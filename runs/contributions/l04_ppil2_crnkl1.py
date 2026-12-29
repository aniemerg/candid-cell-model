"""PMIDs 15189447 and 15946952, Q13356 interaction annotation.
Human minor B-act (PMID 33509932, PDB 7DVQ including CRNKL1)
places PPIL2 at U5 loop I. Model a resolved subset of this state,
assuming co-recruitment to SCNM1-bearing particles. Alternative
buffered activation remains for untracked copies. Assume occupancy
blocks the same PPIL2 pool from p53 capture. No ligase turnover or
isomerase activity assigned to this structural role.

At fixed nuclear PPIL2 vary CRNKL1 for p53 recognition and U5 return.
Count held with one minor RNA, U11/U12 capacity, ZRSR2, SCNM1, U5,
minor pair and both additional proteins until activation. Recycle at
the same boundary as l04_minor_preb.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_minor_preb as minor, l09_ppil2 as ligase
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class MinorLoopContact(Component):
    source = (
        "Assume 1 T capture at unit protein amounts and the existing "
        "4/T activation after docking. No independent U5 allocation."
    )
    ppil2: Stock = reads_amount(U)
    crnkl1: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    recognition: Stock = reads_amount(U)
    scnm1: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    u5: Stock = reads_amount(U)
    contact = parameter(1 / (U * U * T), nonnegative=True)
    dock = cycle(rate=contact * ppil2 * crnkl1 * substrate,
                 per_cycle=[move(1, substrate, held), spend(1, ppil2), spend(1, crnkl1)])
    release = cycle(
        rate=minor.assembly.activation * held,
        per_cycle=[move(1, held, activated), form(1, reader), form(1, recognition), form(1, scnm1),
                   form(1, pair), form(1, u5), form(1, ppil2), form(1, crnkl1)],
        publish_extent=True,
    )


crnkl1 = cell.stock(nucleus, "available_crnkl1", U)
held = cell.stock(nucleus, "minor_scnm1_ppil2_crnkl1", U)
parts: tuple[Component, ...] = (
    Access(pool=minor.stabilized, ceiling=8 / T).named("minor_scnm1_access"),
    MinorLoopContact(ppil2=ligase.active, crnkl1=crnkl1, substrate=minor.stabilized, held=held,
                     activated=minor.activated, reader=minor.zrsr2, recognition=minor.recognition,
                     scnm1=minor.scnm1, pair=minor.minor.pair, u5=minor.u5),
)
start: dict[Stock, Quantity] = {crnkl1: 0 * U, held: 0 * U}
