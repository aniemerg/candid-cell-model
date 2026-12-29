"""P62424 PMID 23636399 and 32669547. Compare binding of new
RPL7A to its own message versus assembly on a pre-60S cohort.
PMC1134697 reports apparent in vitro Kd 75 nM for L7a mRNA and
85 nM for 28S RNA. Assume local 1 U = 100 nM and transfer both
affinities for illustration only. Assume a bound message cannot start.
Cellular autoregulation and accessibility in particles are uncertain.

Redistribute some eL37-deficient RNA sets to waiting below. Compare
RPL7A starts and eL37 uptake across message-binding rates. Count
one captured chain per bound template, associated RNA or completed
loading. No template loss. RNA sets already carry eL31 and uL15.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import translation, l05_rpl37
from runs.contributions.l05_rps3a import Es1Import
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class L7aRnaBinding(Component):
    source = "Borrow 2/(U T) cap association. Scale off rates by Kd. Assume 1 T commitment."
    new: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    capture = parameter(2 / (U * T), nonnegative=True)
    loading = parameter(2 / (U * T), nonnegative=True)
    lock = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * new * message, per_cycle=[move(1, message, held), spend(1, new)])
    release = cycle(rate=(1.5 / T) * held, per_cycle=[move(1, held, message), form(1, new)])
    associate = cycle(rate=loading * nuclear * waiting,
                      per_cycle=[move(1, waiting, loaded), spend(1, nuclear)])
    dissociate = cycle(rate=(1.7 / T) * loaded, per_cycle=[move(1, loaded, waiting), form(1, nuclear)])
    commit = flow(source=loaded, target=ready, rate=lock * loaded, publish_total=True)


message, engaged, new, held = (cell.stock(cytosol, name, U) for name in (
    "rpl7a_mrna", "rpl7a_ribosomes", "new_rpl7a", "rpl7a_on_message",
))
nuclear, waiting, loaded = (cell.stock(nucleus, name, U) for name in (
    "nuclear_rpl7a", "pre60s_without_rpl7a_rpl37", "rpl7a_associated_28s",
))
parts: tuple[Component, ...] = (
    translation.Translation(message=message, free=translation.free, engaged=engaged, product=new).named("translate_rpl7a"),
    Es1Import(new=new, arrived=nuclear).named("import_rpl7a"),
    Access(pool=new).named("rpl7a_access"),
    degradation(new, 0.2 / T, source="Borrow eS1 loss without mapping hepatocyte hours."),
    L7aRnaBinding(new=new, message=message, held=held, nuclear=nuclear, waiting=waiting,
                  loaded=loaded, ready=l05_rpl37.waiting),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, engaged, new, held, nuclear, waiting, loaded)}
