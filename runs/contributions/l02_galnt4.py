"""Q8N4A0 RHEA:23956, PMIDs 10984485 and 29208955, NCBI Gene 8693.

Use GalNAc-T4 follow-up activity on a partially glycosylated MUC1
repeat. Count one existing O-GalNAc and one accessible neighboring
position per optional repeat. Both GalNAc sites enter C1GALT1 after
completion. A bypass hands off only the first site and preserves the
unfilled position outside the general initiation pool. Count sites,
not repeat molecules, after handoff.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_galnt1 import donor, initiated
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.protein_turnover import degradation, synthesis


class RepeatCompletion(Component):
    source = (
        "Assume Mn-loaded enzyme, GALNT1 transfer scale at unit donor "
        "and 1 T mean opportunity before handoff. Each completed pair "
        "spends one additional UDP-GalNAc. H+ implicit."
    )
    enzyme: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    missed: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    complete = cycle(
        rate=activity * enzyme * partial * sugar,
        per_cycle=[spend(1, partial), move(1, sugar, spent), form(2, sites)],
        publish_extent=True,
    )
    bypass = cycle(rate=release * partial,
                   per_cycle=[move(1, partial, sites), form(1, missed)],
                   publish_extent=True)


active = golgi_stock("active_galnt4")
partial = golgi_stock("muc1_primed_pair")
missed = golgi_stock("muc1_unfilled_neighbor")
parts: tuple[Component, ...] = (
    RepeatCompletion(enzyme=active, partial=partial, sugar=donor, spent=udp,
                     sites=initiated, missed=missed),
    synthesis(active, 0.05 * U / T, source="Assume balanced Golgi supply at 1 U."),
    degradation(active, 0.05 / T, source="Borrow GALNT1 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, partial: 0 * U, missed: 0 * U}
