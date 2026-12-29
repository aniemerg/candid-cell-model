"""Q9H4H8. PMID 18485706, human mitotic spindle. CHICA binds
microtubules and is needed for Kid localization on the spindle.
Treat the unassisted l01_kif22 capture as residual intrinsic binding.
Assume one lattice equivalent occupied before delivery and prompt
CHICA recycling at handoff. Coimmunoprecipitation does not determine
stoichiometry or release timing. No change to chromosome association.

At matched mitotic inputs vary CHICA, compare spindle Kid against
CDK1-accessible free Kid. Include docked in polymer and CHICA totals,
and the existing bound Kid once in both polymer and Kid totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_kif22 import free, bound, polymer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpindleDelivery(Component):
    source = __doc__
    chica: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    kid: Stock = reads_amount(U)
    localized: Stock = reads_amount(U)
    # Borrow Kid encounter and residence scales for CHICA. Assume
    # unit handoff per T at 1 U mobile Kid, with 2/T total exit cap.
    limit = parameter(2 / T, nonnegative=True)
    access = share(docked, capacity=limit * docked, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=bind * chica * site, per_cycle=[move(1, site, docked), spend(1, chica)])
    release = cycle(rate=off * docked, per_cycle=[move(1, docked, site), form(1, chica)])
    deliver = cycle(rate=transfer * docked * kid, publish_extent=True,
                    per_cycle=[move(1, kid, localized), spend(1, docked), form(1, chica)])


chica = cell.stock(cytosol, "mitotic_fam83d", U)
docked = cell.stock(cytosol, "spindle_fam83d", U)
parts: tuple[Component, ...] = (
    SpindleDelivery(chica=chica, site=polymer, docked=docked, kid=free, localized=bound),
)
start: dict[Stock, Quantity] = {chica: 0 * U, docked: 0 * U}
