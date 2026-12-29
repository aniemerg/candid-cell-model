"""R-HSA-9014610. Conditional local ROBO3.2 translation.

PMID 23746841 mouse commissural neurons supports translation-dependent
decay. Apply to a selected human transcript cohort with translation
already permitted and one downstream junction retained. Count the EJC
from the onset of tracking with the pooled junction inventory. Capture
represents accounting for prior splicing, not de novo axonal deposition.
The cytosolic compartment includes axonal material in this comparison.

Resolve the first and subsequent rounds separately before commitment.
Reuse the post-termination UPF3B-EJC state, including its competing
SURF and basal routes. Do not credit generic candidate translation a
second time. End protein tracking at newly made chain, buffering
membrane targeting and rapid ribosome recycling as in Translation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l10_upf3b as nmd, translation as tr
from runs.contributions.l04_ejc import free as junction
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LocalSurveillance(Component):
    source = (
        "Assume 1 T junction allocation, initiation and UPF3B capture "
        "at unit partners. Borrow 1/T translation completion. A slow "
        "UPF3B handoff retains EJC and permits another start."
    )
    message: Stock = reads_amount(U)
    ejc: Stock = reads_amount(U)
    eligible: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    terminated: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    selected: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    allocate = cycle(rate=capture * message * ejc,
                     per_cycle=[move(1, message, eligible), spend(1, ejc)])
    initiate = cycle(rate=capture * eligible * free,
                     per_cycle=[move(1, eligible, engaged), spend(1, free)])
    finish = cycle(rate=turnover * engaged,
                   per_cycle=[move(1, engaged, terminated), form(1, free), form(1, product)],
                   publish_extent=True)
    # R-HSA-9014652 and PMID 23746841. Continued protein production
    # while post-termination RNA remains available. Borrow the first
    # initiation coefficient. Assume one ribosome at a time and loss
    # of initiation competence upon committed UPF3B recruitment.
    # Each repeat retains the downstream junction. In this cohort
    # completion extent equals initial plus repeat starts less ongoing
    # engagements, without any new RNA or EJC credit.
    repeat = cycle(rate=capture * terminated * free,
                   per_cycle=[move(1, terminated, engaged), spend(1, free)], publish_extent=True)
    select = cycle(rate=capture * terminated * factor,
                   per_cycle=[move(1, terminated, selected), spend(1, factor)], publish_extent=True)


message, eligible, engaged, product, terminated = (cell.stock(cytosol, "robo3_2_" + key, U)
    for key in ("message", "ejc", "ejc_80s", "chain", "terminated_ejc"))
parts: tuple[Component, ...] = (
    LocalSurveillance(message=message, ejc=junction, eligible=eligible, free=tr.free, engaged=engaged,
                      product=product, terminated=terminated, factor=nmd.upf3b, selected=nmd.bound),
    Access(pool=terminated).named("robo32_restart_access"),
    Access(pool=nmd.upf3b).named("upf3b_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, eligible, engaged, product, terminated)}
