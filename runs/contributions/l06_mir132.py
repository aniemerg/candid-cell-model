"""R-HSA-9021183 and PMID 17994015, neuronal miR-132 regulation of
MeCP2 translation. Select the responsive MECP2 message cohort. Borrow
one AGO2 per guide from l05_ago2. Represent TNRC6C as an available
GW182 family alternative. Assume only the assembled repressed state
blocks new starts. Existing chains finish. No guide-directed slicing.

Track input guides separately from generic other miRNAs. One guide,
AGO2 and TNRC6C per held message. Protein completion includes rapid
nuclear arrival into the MeCP2 pool competing for BDNF and other sites.
Compare promoter capture at fixed background methylation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l05_ago2 as ago, translation as tr
from runs.contributions.l07_mecp2 import mecp2
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Mecp2Target(Component):
    source = (
        "Borrow AGO2 loading and 0.25/T guide loss with recycling. "
        "Assume rapid target and effector capture at 1/T at unit inputs "
        "and 1 T residence as for miR-10b. Stable effector allotment. "
        "Ignore loss of MeCP2 over the short pulse as in l07_mecp2."
    )
    guide: Stock = reads_amount(U)
    ago2: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    effector: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    load = cycle(rate=ago.reaction.binding * guide * ago2,
                 per_cycle=[move(1, ago2, loaded), spend(1, guide)])
    unload = flow(source=loaded, target=ago2, rate=ago.reaction.turnover * loaded)
    repress = cycle(rate=capture * loaded * effector * message,
                    per_cycle=[move(1, message, bound), spend(1, loaded), spend(1, effector)],
                    publish_extent=True)
    resume = cycle(rate=off * bound,
                   per_cycle=[move(1, bound, message), form(1, loaded), form(1, effector)])


guide, loaded, effector, message, bound, engaged, inactive = (
    cell.stock(cytosol, key, U) for key in (
        "mir132", "ago2_mir132", "available_tnrc6c", "mecp2_message",
        "mecp2_mir132_ago2_tnrc6c", "mecp2_engaged", "mecp2_short_tail",
    )
)
parts: tuple[Component, ...] = (
    Mecp2Target(guide=guide, ago2=ago.ago2, loaded=loaded, effector=effector, message=message, bound=bound),
    Access(pool=loaded).named("mir132_loaded_access"),
    Access(pool=message).named("mecp2_message_access"),
    tr.MessageDecay(message=message, inactive=inactive).named("mecp2_message_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=mecp2).named("translate_mecp2"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (guide, loaded, effector, message, bound, engaged, inactive)}
