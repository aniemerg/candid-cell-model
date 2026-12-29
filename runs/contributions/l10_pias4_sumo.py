"""R-HSA-3968362, PIASy and the Wnt effector Tcf-4 (TCF7L2).

PMID 15831457 reports K35-dependent enhancement of Tcf-4 SUMOylation
and transcription in transfected cells. Represent the modification
increment for an optional nuclear TCF7L2 pulse. No generic increase in
ligase activity is inferred. Keep the VHL transfer coefficient identical
for both forms. Both compete with TCF7L2 for the same charged UBC9.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_arf import charged, free, released
from runs.contributions.l09_pias4 import VhlSumoylation, active, marked, vhl
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class LigaseModification(Component):
    source = (
        "Assume slow direct UBC9 transfer as for PCNA (10 T at 1 U). "
        "Match l09_pias4 loss of unmodified PIAS4 at 0.1/T. "
        "Assume tag recovery during disposal. Keep synthesis upstream. "
        "Borrow VHL transfer scale for one effective TCF7L2 modification."
    )
    ligase: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    sumo: Stock = reads_amount(U)
    tcf: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    label = parameter(0.1 / (U * T), nonnegative=True)
    loss = parameter(0.1 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    prime = cycle(
        rate=label * ligase * donor,
        per_cycle=[move(1, ligase, modified), move(1, donor, empty)],
    )
    dispose = cycle(
        rate=loss * modified,
        per_cycle=[spend(1, modified), form(1, sumo)],
    )
    transfer = cycle(
        rate=activity * modified * donor * tcf,
        per_cycle=[move(1, tcf, tagged), move(1, donor, empty)],
        publish_extent=True,
    )


primed = cell.stock(nucleus, "sumo1_k35_pias4", U)
tcf = cell.stock(nucleus, "tcf7l2", U)
product = cell.stock(nucleus, "sumo1_tcf7l2", U)
reaction = LigaseModification(
    ligase=active, modified=primed, donor=charged, empty=free,
    sumo=released, tcf=tcf, tagged=product,
)
parallel = VhlSumoylation(
    ligase=primed, donor=charged, discharged=free, client=vhl, modified=marked,
).named("primed_pias4_vhl")
# SUMO tagging, TNIK, Wnt sites and the l11_lcell_gcg enhancer all draw on free TCF7L2.
parts: tuple[Component, ...] = (reaction, parallel, Access(pool=active).named("pias4_access"),
                                Access(pool=tcf).named("nuclear_tcf7l2_access"))
start: dict[Stock, Quantity] = {primed: 0 * U, tcf: 0 * U, product: 0 * U}
