"""Q86Y38 RHEA:50192. Follow Golgi XT-I alongside XT-II.

PMID 15294915 supports inhibition by UDP. Do not assign variant Ki
values to native XT-I. Select a shared accessible serine class, not
an isoform-exclusive substrate. Each GlcA linker precursor begins with
one UDP-Xyl transfer and supplies the same B4GALT7 reaction. UDP from
later stages can inhibit this branch. No soluble XT-I activity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l02_b4galt7 import xyl
from runs.contributions.l02_xylt2 import site
from runs.contributions.l03_dystroglycan import golgi_stock, udp, xylose
from runs.protein_turnover import degradation, synthesis


class XylosyltransferaseOne(Component):
    source = (
        "Borrow XT-II 0.95 U acceptor half-response for the reporter. "
        "Assume permissive metals, linear donor dependence and half "
        "inhibition at 1 U UDP. Share two site pools per T."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    inhibition = parameter(1 / U, nonnegative=True)
    half = parameter(0.95 * U, within=(0.001, 1000))
    limit = parameter(2 / T, nonnegative=True)
    access = share(site, capacity=limit * site, grant=proportional)
    transfer = cycle(
        rate=activity * enzyme * donor * site / (half + site) / (1 + inhibition * released),
        per_cycle=[move(1, site, product), move(1, donor, released)],
        publish_extent=True,
    )


active = golgi_stock("active_xylt1")
parts: tuple[Component, ...] = (
    XylosyltransferaseOne(enzyme=active, donor=xylose, site=site, product=xyl, released=udp),
    synthesis(active, 0.1 * U / T, source="Assume balanced supply at 1 U."),
    degradation(active, 0.1 / T, source="Borrow XT-II mean lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
