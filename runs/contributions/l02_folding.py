"""Optional ACTB handling. All rates and capacity amounts are synthetic.

Translation and filament return feed one monomer stock. Scale capture
by engaged ACTB ribosomes as a proxy for ongoing synthesis. Even recycled
monomers may enter during synthesis. No exclusive client specificity,
obligatory folding or age tracking implied.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.translation import actb_engaged
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell


class ActinHandling(Component):
    source = (
        "R03 CPX-6149 Description (ECO:0005547, inferred) supports client "
        "transfer to CCT. P60709 Reactome rows 576038-9 and P50990 row "
        "561092 (IEA) link actin folding to this route. Count one capacity "
        "unit per client, not CCT8 subunits. Assume productive release with "
        "implicit ATP and immediate reuse of each vacated capacity unit."
    )
    monomer: Stock = reads_amount(U)
    translating: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    folding: Stock = reads_amount(U)
    capture = parameter(4 / (U * U * T), nonnegative=True)
    transfer = parameter(3 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * translating * carrier * monomer,
        per_cycle=[spend(1, monomer), spend(1, carrier), form(1, loaded)],
        publish_extent=True,
    )
    handoff = cycle(
        rate=transfer * loaded * acceptor,
        per_cycle=[spend(1, loaded), spend(1, acceptor), form(1, carrier), form(1, folding)],
        publish_extent=True,
    )
    finish = cycle(
        rate=release * folding,
        per_cycle=[spend(1, folding), form(1, acceptor), form(1, monomer)],
        publish_extent=True,
    )


class PoolAccess(Component):
    source = "Assume fixed throughput shared proportionally. Individual demands vanish at depletion."
    available: Stock = reads_amount(U)
    ceiling = parameter(4 * U / T, nonnegative=True)
    sharing = share(available, capacity=ceiling, grant=proportional)


pfd = cell.stock(cytosol, "free_prefoldin", U)
cct = cell.stock(cytosol, "free_cct", U)
on_pfd = cell.stock(cytosol, "actb_prefoldin", U)
on_cct = cell.stock(cytosol, "actb_cct", U)

handling = ActinHandling(
    monomer=actb_protein, translating=actb_engaged, carrier=pfd, loaded=on_pfd,
    acceptor=cct, folding=on_cct,
)
monomer_access = PoolAccess(available=actb_protein).named("actb_access")
cct_access = PoolAccess(available=cct).named("cct_access")
parts: tuple[Component, ...] = (handling, monomer_access, cct_access)
# Start the tracked cohort empty, with both capacity pools fully available.
start: dict[Stock, Quantity] = {pfd: 0.5 * U, cct: 0.4 * U, on_pfd: 0 * U, on_cct: 0 * U}
