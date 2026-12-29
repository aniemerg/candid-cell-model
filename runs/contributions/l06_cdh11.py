"""Compare mature guide pulses at equal CDH11 message. Count AGO2 once
in each loaded and occupied unit. Message persists through reversible
binding, then can enter shared-style clearance. Already engaged ribosomes
finish independently, yielding precursor only, with ER insertion buffered.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import translation as tr
from runs.contributions.l05_ago2 import ago2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class CadherinGuide(Component):
    source = (
        "Reactome 99 R-HSA-9759950, PMID 23497265 support the candidate "
        "miR-200c-3p/CDH11 interaction. Assume AGO2 loading, one effective "
        "site blocking initiation, and possible inactivation. Borrow "
        "l05_mir10b 1 T unit binding and release, 4 T guide retirement "
        "and bound message inactivation. Allow two unit exits per T. "
        "Context-dependent input only, no inference of tissue phenotype."
    )
    guide: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    retire = parameter(0.25 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    available = share(loaded, capacity=ceiling * loaded, grant=proportional)
    targets = share(message, capacity=ceiling * message, grant=proportional)
    outcomes = share(occupied, capacity=ceiling * occupied, grant=proportional)
    load = cycle(rate=bind * guide * carrier, per_cycle=[move(1, carrier, loaded), spend(1, guide)])
    unload = flow(source=loaded, target=carrier, rate=retire * loaded, publish_total=True)
    engage = cycle(rate=bind * message * loaded,
                   per_cycle=[move(1, loaded, occupied), spend(1, message)])
    detach = cycle(rate=release * occupied,
                   per_cycle=[move(1, occupied, loaded), form(1, message)])
    silence = cycle(rate=retire * occupied,
                    per_cycle=[move(1, occupied, loaded), form(1, inactive)], publish_extent=True)


guide, loaded, message, occupied, inactive, engaged, precursor = (
    cell.stock(cytosol, name, U) for name in (
        "mir200c_3p", "ago2_mir200c_3p", "cdh11_mrna", "cdh11_ago2_mir200c_3p",
        "cdh11_inactive_mrna", "cdh11_ribosomes", "cdh11_precursor",
    )
)
binding = CadherinGuide(guide=guide, carrier=ago2, loaded=loaded, message=message,
                        occupied=occupied, inactive=inactive)
decay = tr.MessageDecay(message=message, inactive=inactive).named("cdh11_decay")
translation = tr.Translation(message=message, free=tr.free, engaged=engaged,
                             product=precursor).named("translate_cdh11")
loss = degradation(precursor, 0.05 / T, source="Assume precursor lifetime 20 T.")
parts: tuple[Component, ...] = (binding, decay, translation, loss)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (guide, loaded, message, occupied, inactive, engaged, precursor)
}
