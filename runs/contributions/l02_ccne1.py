"""R-HSA-390470, PMID 9819444. Human cell and reticulocyte
lysate work supports capture of newly translated cyclin E by CCT
and ATP-dependent release. Select E1 and keep upstream delivery
independent of E2. At matched CCNE1 message compare tubulin and
ACTB occupancy with nuclear CDK2 assembly and RB phosphorylation.
Replace preloaded E1 when isolating this cohort. Count one CCT
slot per held cyclin, released before nuclear delivery.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l02_folding import cct
from runs.contributions.l04_cdk2 import e1
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CyclinMaturation(Component):
    source = (
        "Recruit directly with unidentified upstream factors buffered. "
        "Borrow ACTB handoff and residence at 1 U ATP. One ATP per "
        "productive release is a lower bound on ring energy cost. "
        "Assume 1 T import with transport machinery permissive."
    )
    nascent: Stock = reads_amount(U)
    cage: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(3 / (U * T), nonnegative=True)
    release = parameter(1 / (U * T), nonnegative=True)
    entry = parameter(1 / T, nonnegative=True)
    load = cycle(rate=capture * nascent * cage,
                 per_cycle=[move(1, nascent, held), spend(1, cage)])
    finish = cycle(rate=release * held * atp,
                   per_cycle=[move(1, held, folded), form(1, cage), move(1, atp, adp), form(1, pi)],
                   publish_extent=True)
    enter = flow(source=folded, target=nuclear, rate=entry * folded)


message, busy, nascent, held, folded = states = tuple(cell.stock(cytosol, "ccne1_" + name, U)
    for name in ("template", "ribosomes", "nascent", "cct", "folded"))
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=busy, product=nascent).named("ccne1_translation"),
    CyclinMaturation(nascent=nascent, cage=cct, held=held, folded=folded, nuclear=e1,
                     atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
