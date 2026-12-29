"""Q86VW0. PMID 20164195 reports calcium-sensitive lipid
binding and enhanced receptor-mediated TRPC5 activation in cells.
Select an additional Gi2-driven opening route as a family-level
extrapolation from l08_trpc4. Preserve the existing direct calcium
response. Compare sodium uptake and PLC substrate at equal channels.
Return intact lipid upon undocking, without hydrolysis by SESTD1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_trpc4 import pip2, gi2, calcium
from runs.contributions.l08_trpc5 import ready, opened, pulse
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LipidGating(Component):
    source = (
        "Assume one PIP2 per scaffold. Borrow TRPC5 Ca midpoint for "
        "nondepleting docking bias, 1 T unit capture and 2 T residence. "
        "Treat channel contact as transient and match opening to 1/T "
        "at unit docked scaffold under saturating Gi2."
    )
    scaffold: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activation = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=binding * scaffold * lipid * ca / (pulse.half + ca),
                 per_cycle=[move(1, scaffold, bound), spend(1, lipid)])
    detach = cycle(rate=release * bound, per_cycle=[move(1, bound, scaffold), form(1, lipid)])
    gate = cycle(rate=activation * bound * ready * signal / (1 * U + signal),
                 per_cycle=[move(1, ready, opened)], publish_extent=True)


scaffold = cell.stock(cytosol, "available_sestd1", U)
bound = cell.stock(cytosol, "pip2_sestd1", U)
parts: tuple[Component, ...] = (
    LipidGating(scaffold=scaffold, lipid=pip2, bound=bound, ca=calcium,
                signal=gi2, ready=ready, opened=opened),
    Access(pool=ready).named("trpc5_opening_access"),
    # l01_trpc4_sestd1 docks this lipid-loaded scaffold on TRPC4.
    Access(pool=bound).named("pip2_sestd1_access"),
)
start: dict[Stock, Quantity] = {scaffold: 0 * U, bound: 0 * U}
