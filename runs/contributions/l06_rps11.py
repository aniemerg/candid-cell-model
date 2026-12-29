"""P62280 human uS17 in the SSU processome and mature subunit
(PMIDs 34516797, 23636399). Distinct from RPS17, eS17 (P08708).
Resolve one uS17 capture before eS17 in a subset of processing sets,
without claiming an obligatory order. Reallocate sets from l05_rps17
for this comparison. Scarce uS17 retains precursor and delays eS17
use, whereas producing uS17 occupies existing translation capacity.
Count incorporated protein by cumulative load through 40S use.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l05_rps17 as early, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Rps11Arrival(Component):
    source = (
        "Borrow RPL27A import at 1.5/T including transit to nucleolus. "
        "Use free losses across compartments without mapping total "
        "hepatocyte half-lives to unincorporated protein."
    )
    protein: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    transit = parameter(1.5 / T, nonnegative=True)
    enter = flow(source=protein, target=imported, rate=transit * protein)


message, inactive, engaged, protein = (
    cell.stock(cytosol, key, U) for key in (
        "rps11_message", "rps11_short_tail", "rps11_engaged", "free_rps11",
    )
)
sets = cell.stock(nucleus, "ssu_sets_requiring_rps11_rps17", U)
waiting = cell.stock(nucleus, "ssu_waiting_rps11", U)
free = cell.stock(nucleus, "free_nucleolar_rps11", U)
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein).named("translate_rps11"),
    tr.MessageDecay(message=message, inactive=inactive).named("rps11_decay"),
    Rps11Arrival(protein=protein, imported=free),
    early.body.EarlyBodyAssembly(sets=sets, precursor=early.body.next_step.pre_rrna,
                                 waiting=waiting, free=free, loaded=early.waiting).named("rps11_loading"),
    Access(pool=protein).named("rps11_cyt_access"),
    Access(pool=free).named("rps11_nuclear_access"),
    degradation(protein, 0.2 / T, source="Borrow cytosolic RPL27A free loss."),
    degradation(free, 0.1 / T, source="Borrow nucleolar RPS17 free loss."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, inactive, engaged, protein, sets, waiting, free)}
