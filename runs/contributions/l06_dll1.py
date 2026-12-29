"""Vary DLL1 template load at fixed guide input and follow NOTCH1 starts.
Either bound state holds one message and one AGO2-guide unit. Inactivation
recycles the guide. No signaling between distinct cells is inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import translation as tr
from runs.contributions.l04_mir34 import loaded as mir34
from runs.contributions.l05_mir449 import loaded as mir449
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class DeltaRepression(Component):
    source = (
        "Reactome 99 R-HSA-9949538, PMID 21602795. Restrict to a "
        "multiciliated precursor context. Approximate mutually exclusive "
        "binding by the two guide families. Use 1 T mean capture at unit "
        "inputs and borrow NOTCH1 release, inactivation and access limits. "
        "Unbound template alone initiates. No direct slicing assumed."
    )
    loaded: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    silencing = parameter(0.25 / T, nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    outcomes = share(occupied, capacity=ceiling * occupied, grant=proportional)
    bind = cycle(rate=association * loaded * template,
                 per_cycle=[move(1, template, occupied), spend(1, loaded)])
    detach = cycle(rate=release * occupied,
                   per_cycle=[move(1, occupied, template), form(1, loaded)])
    silence = cycle(rate=silencing * occupied,
                    per_cycle=[move(1, occupied, inactive), form(1, loaded)], publish_extent=True)


class DeltaAccess(Component):
    source = "Allow three unit exits per T including basal message shortening."
    message: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    allocation = share(message, capacity=ceiling * message, grant=proportional)


message, bound34, bound449, inactive, engaged, precursor = (
    cell.stock(cytosol, name, U) for name in (
        "dll1_mrna", "dll1_mir34_ago2", "dll1_mir449_ago2",
        "dll1_inactive_mrna", "dll1_ribosomes", "dll1_precursor",
    )
)
binding34 = DeltaRepression(loaded=mir34, template=message, occupied=bound34, inactive=inactive).named("dll1_mir34")
binding449 = DeltaRepression(loaded=mir449, template=message, occupied=bound449, inactive=inactive).named("dll1_mir449")
decay = tr.MessageDecay(message=message, inactive=inactive).named("dll1_decay")
translation = tr.Translation(message=message, free=tr.free, engaged=engaged,
                             product=precursor).named("translate_dll1")
loss = degradation(precursor, 0.05 / T, source="Illustrative 20 T precursor lifetime.")
parts: tuple[Component, ...] = (DeltaAccess(message=message), binding34, binding449, decay, translation, loss)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, bound34, bound449, inactive, engaged, precursor)}
