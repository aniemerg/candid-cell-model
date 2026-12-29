"""Resolve miR-34 RISC binding to the airway NOTCH1 message pulse.

R-HSA-9960303 and PMC5787261 Fig 5 support NOTCH1 3' UTR-dependent
repression by miR-34a. Extrapolate the reporter direction to the
multiciliogenesis context, leaving guide abundance conditional. Assume
one accessible target per message. Bound templates cannot initiate or
enter miR-449 repression until dissociation. Existing ribosomes finish.
No direct slicing. Retire messages into the shared inactive pool.

Compare equal NOTCH1 and miR-449 inputs with and without added mature
miR-34. Track free AGO2, miR-449 loading and S2 stub formation. Include
bound RNA in the message total and both loaded and target-bound states
in the AGO2 balance. Guide retirement extent accounts for lost guide.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l05_mir449 as notch
from runs.contributions.l05_ago2 import ago2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Notch34(Component):
    source = (
        "R-HSA-9960303. Borrow miR-10b 1/T unit encounters and release, "
        "0.25/T unbound RISC turnover and bound message inactivation, "
        "and 3/T access limits. Use shared AGO2 and NOTCH1 allocations."
    )
    guide: Stock = reads_amount(U)
    ago: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    turnover = parameter(0.25 / T, nonnegative=True)
    repression = parameter(0.25 / T, nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(loaded, capacity=ceiling * loaded, grant=proportional)
    resolution = share(bound, capacity=ceiling * bound, grant=proportional)
    load = cycle(rate=loading * guide * ago,
                 per_cycle=[spend(1, guide), spend(1, ago), form(1, loaded)])
    retire = flow(source=loaded, target=ago, rate=turnover * loaded, publish_total=True)
    bind = cycle(rate=capture * loaded * message,
                 per_cycle=[spend(1, loaded), spend(1, message), form(1, bound)])
    unbind = cycle(rate=release * bound,
                   per_cycle=[spend(1, bound), form(1, loaded), form(1, message)])
    silence = cycle(rate=repression * bound,
                    per_cycle=[spend(1, bound), form(1, loaded), form(1, inactive)],
                    publish_extent=True)


guide = cell.stock(cytosol, "mir34_family", U)
loaded = cell.stock(cytosol, "ago2_mir34", U)
bound = cell.stock(cytosol, "notch1_mir34_ago2", U)
targeting = Notch34(guide=guide, ago=ago2, loaded=loaded, message=notch.message,
                    bound=bound, inactive=notch.inactive)
parts: tuple[Component, ...] = (targeting,)
start: dict[Stock, Quantity] = {guide: 0 * U, loaded: 0 * U, bound: 0 * U}
