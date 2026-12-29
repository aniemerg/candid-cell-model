"""R-HSA-373734 PMIDs 11733557, 14570703 and 11562357.
Retain KIRREL1 and FYN at podocin capture. Select one accessible
nephrin tail in the paired contact. Starting at Tyr1158, assume
FYN re-engages and completes Tyr1176, Tyr1193 and Tyr1217 on
that same tail. Three ATP per completion, buffered Mg and H.
The dimer is already withdrawn from l10_nephrin motif supply.

Use one available raft oligomer per contact with copy number
unresolved. Compare free FYN and Tyr1158 substrate allocation as
podocin varies. Count one FYN in both complete and retained, four
phosphates on one tail, three unmodified NCK sites on the other.
Assume scaffold capture delays FYN escape while the oligomer binds.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_slit_fyn import marked, fyn, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PodocinContact(Component):
    source = (
        "Borrow FYN unit mark rate divided by three. Assume 1 T "
        "capture at unit partner, 1 T FYN and 2 T raft residence."
    )
    first: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    detached: Stock = reads_amount(U)
    raft: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter((1 / 3) / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    finish = cycle(rate=activity * first * kinase * atp,
                   per_cycle=[move(1, first, complete), spend(1, kinase), move(3, atp, adp)], publish_extent=True)
    separate = cycle(rate=off * complete, per_cycle=[move(1, complete, detached), form(1, kinase)])
    rebind = cycle(rate=binding * kinase * detached, per_cycle=[move(1, detached, complete), spend(1, kinase)])
    capture = cycle(rate=binding * complete * raft,
                    per_cycle=[move(1, complete, held), spend(1, raft)], publish_extent=True)
    leave = cycle(rate=release * held, per_cycle=[move(1, held, complete), form(1, raft)])


raft, complete, detached, held = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "podocin_raft_oligomer", "nphs1_4py_kirrel_fyn", "nphs1_4py_kirrel", "podocin_nphs1_4py_kirrel_fyn",
    )
)
parts: tuple[Component, ...] = (
    PodocinContact(first=marked, kinase=fyn, complete=complete, detached=detached, raft=raft, held=held,
                   atp=atp_c, adp=adp_c),
    Access(pool=complete).named("slit_fyn_podocin_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
