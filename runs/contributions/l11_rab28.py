"""Follow INPP5E delivery after adding a farnesylated RAB28-GTP cohort.

Count loaded in PDE6D and RAB28 totals. Both loaded and delivered
RAB28 retain GTP until its own reset, independent of ARL3 hydrolysis.
No outer-segment shedding or renewed RAB28 exchange over this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_pde6d import carrier, switch, recycling
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PrenylDelivery(Component):
    source = (
        "P51157 RHEA:19669 PMID 8647132. PMID 30228185 murine "
        "photoreceptor RAB28 interaction with prenyl-binding carrier. "
        "Assume the GTP-loaded human form is accessible to PDE6D, "
        "ARL3-dependent displacement and 1 T encounters at unit inputs "
        "as for INPP5E. Share carrier above two pools/T. Assume "
        "protection until delivery and 4 T subsequent mean GTP "
        "residence as for RAB7A. Buffer water and protons."
    )
    cargo: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    switch: Stock = reads_amount(U)
    returning: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    displacement = parameter(1 / (U * T), nonnegative=True)
    hydrolysis = parameter(0.25 / T, nonnegative=True)
    bind = cycle(rate=association * cargo * free,
                 per_cycle=[move(1, cargo, loaded), spend(1, free)])
    deliver = cycle(rate=displacement * loaded * switch,
                    per_cycle=[move(1, loaded, delivered), move(1, switch, returning)],
                    publish_extent=True)
    reset = cycle(rate=hydrolysis * delivered,
                  per_cycle=[move(1, delivered, inactive), form(1, pi)], publish_extent=True)


cargo = cell.stock(cytosol, "farnesylated_rab28_gtp", U)
loaded = cell.stock(cytosol, "pde6d_rab28_gtp", U)
delivered = cell.stock(cilium, "rab28_gtp", U)
inactive = cell.stock(cilium, "rab28_gdp", U)
route = PrenylDelivery(cargo=cargo, free=carrier, loaded=loaded, switch=switch, returning=recycling,
                       delivered=delivered, inactive=inactive, pi=phosphate_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {cargo: 0 * U, loaded: 0 * U, delivered: 0 * U, inactive: 0 * U}
