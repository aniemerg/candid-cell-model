"""Q7Z5Q1, PMID 18752464 insulin-responsive HIF1A UTR in
SK-N-MC cells. Represent increased translation as a pooled INSR
signal at initiation, without assigning the increase to CPEB2
alone. PMID 22157746 reports eEF2-dependent elongation slowing
on CPEB2-bound HIF1A under normoxia. Resolve one limiting step
on short-lived translating complexes. Assume rapid termination
and import of a surviving subset. Other turnover and modification
beyond nuclear FIH are outside this short pulse.

Use a neuronal message pulse only. Compare eEF2 left for Ile
delivery and p300 occupancy at matched surface INSR. Count one
message and 80S per busy state, one eEF2 and GTP per moving
state, one CPEB2 per bound or slowed message.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_insr import active as signal
from runs.contributions.l06_eef2 import active
from runs.contributions.l07_hif1an import alpha
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l09_turnover import Access
from runs.contributions.translation import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HifTranslation(Component):
    source = (
        "Assume initiation rises from half to standard unit loading "
        "with 1 U INSR midpoint. Allow CPEB2 capture before factor "
        "docking. Assume 1 T unit encounters and a twofold longer "
        "dwell under repression. One GTP hydrolysis per resolved step."
    )
    message: Stock = reads_amount(U)
    ribosome: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    busy: Stock = reads_amount(U)
    repressor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    eef2: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    moving: Stock = reads_amount(U)
    slow: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    load = parameter(0.5 / (U * T), nonnegative=True)
    bind = parameter(1 / (U * T), nonnegative=True)
    dock = parameter(1 / (U * U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    pause = parameter(0.5 / T, nonnegative=True)
    start_chain = cycle(rate=load * message * ribosome * (1 + signal / (1 * U + signal)),
                        per_cycle=[move(1, message, busy), spend(1, ribosome)])
    capture = cycle(rate=bind * busy * repressor,
                    per_cycle=[move(1, busy, bound), spend(1, repressor)])
    direct = cycle(rate=dock * busy * eef2 * donor,
                   per_cycle=[move(1, busy, moving), spend(1, eef2), spend(1, donor)])
    delay = cycle(rate=dock * bound * eef2 * donor,
                  per_cycle=[move(1, bound, slow), spend(1, eef2), spend(1, donor)])
    finish = cycle(rate=turnover * moving,
                   per_cycle=[move(1, moving, message), form(1, ribosome), form(1, eef2),
                              form(1, gdp), form(1, pi), form(1, product)], publish_extent=True)
    recover = cycle(rate=pause * slow,
                    per_cycle=[move(1, slow, message), form(1, ribosome), form(1, eef2),
                               form(1, gdp), form(1, pi), form(1, product), form(1, repressor)],
                    publish_extent=True)


message, repressor, busy, bound, moving, slow = (
    cell.stock(cytosol, name, U) for name in (
        "hif1a_mrna", "free_cpeb2", "hif1a_80s", "cpeb2_hif1a_80s",
        "eef2_hif1a_80s", "eef2_cpeb2_hif1a_80s",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=busy).named("hif1a_cpeb2_choice"),
    HifTranslation(message=message, ribosome=free, signal=signal, busy=busy,
                   repressor=repressor, bound=bound, eef2=active, donor=gtp,
                   moving=moving, slow=slow, gdp=gdp, pi=phosphate_c, product=alpha),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, repressor, busy, bound, moving, slow)}
