"""Conditional Nav1.3 delivery and Na load during a depolarizing interval.

R03 CPX-8663 Complex properties and roster Q9NY72, Q9NY46, Q8IWT1
(1 each, ECO:0005546 by paralogy). Assume covalent beta4 attachment
to alpha first. Track the remaining noncovalent beta3 assembly step. Count only
this complete variant, leaving other functional channel forms outside
the cohort. Coat-bound trimer counts once toward shared COPII occupancy.

Borrow the slower recovery direction and approximate threefold change
with beta3 from human Nav1.3 in CHO cells (PMID 12220575). Application to
a beta4-containing assembly is hypothetical. Coarse gating rates in T are
synthetic. Assume persistent inward electrical drive, fixed depolarization
and no feedback of charge on voltage. No spike or current prediction.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l05_nav19 import beta3, beta4
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Nav13Recruitment(Component):
    source = "Assume a 1 T wait for beta3 at one available unit, followed by shared COPII transit."
    alpha: Stock = reads_amount(U)
    covalent: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    beta3_access = share(beta, capacity=ceiling * beta, grant=proportional)
    beta4_access = share(covalent, capacity=ceiling * covalent, grant=proportional)
    link = cycle(
        rate=association * alpha * covalent,
        per_cycle=[spend(1, alpha), spend(1, covalent), form(1, pair)],
    )
    complete = cycle(
        rate=association * pair * beta, per_cycle=[spend(1, pair), spend(1, beta), form(1, trimer)],
        publish_extent=True,
    )


class Nav13Gating(Component):
    source = (
        "Use sequential opening, fast inactivation and recovery to available "
        "surface state. One open U requests 10% of bath sodium per T. "
        "Compare Na/K pump extent with fixed delivery and varied recovery."
    )
    closed: Stock = reads_amount(U)
    conducting: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    activation = parameter(2 / T, nonnegative=True)
    inactivation = parameter(4 / T, nonnegative=True)
    recovery = parameter(1 / T, nonnegative=True)
    slowing = parameter(3, within=(0.01, 100))
    conductance = parameter(0.1 / (U * T), nonnegative=True)
    expose = flow(source=closed, target=conducting, rate=activation * closed)
    block = flow(source=conducting, target=inactive, rate=inactivation * conducting)
    reset = flow(source=inactive, target=closed, rate=recovery * inactive / slowing)
    enter = flow(source=bath, target=internal, rate=conductance * conducting * bath, publish_total=True)


alpha = cell.stock(cytosol, "scn3a", U)
pair, trimer, loaded, outbound, golgi, closed, opened, inactive = (
    cell.stock(cytosol, "nav13_" + state, U)
    for state in ("scn3a_scn4b", "assembled", "loaded", "outbound", "golgi", "closed", "open", "inactive")
)
assembly = Nav13Recruitment(alpha=alpha, covalent=beta4, pair=pair, beta=beta3, trimer=trimer)
transport = coat.Budding(
    cargo=trimer, capacity=coat.free, loaded=loaded, outbound=outbound, arrived=golgi,
).named("nav13_export")
delivery = coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("nav13_dispatch")
gating = Nav13Gating(
    closed=closed, conducting=opened, inactive=inactive, bath=sodium_out, internal=sodium_in,
)
parts: tuple[Component, ...] = (assembly, transport, delivery, gating)
# Add a pulse of SCN3A and the same beta3 and beta4 used by Nav1.9.
# No turnover before removal from this closed cohort. Count beta4 in the pair as well.
start: dict[Stock, Quantity] = {
    x: 0 * U for x in (alpha, pair, trimer, loaded, outbound, golgi, closed, opened, inactive)
}
