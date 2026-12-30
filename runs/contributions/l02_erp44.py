"""Q9BS26 PMID 15652484. Direct luminal inhibition of type 1 IP3
receptors in Ca imaging and single-channel experiments. Select channels
with accessible reduced thiols at permissive pH. Assume one functional
ERp44 site per closed tetramer. No covalent bond or response of ITPR2/3
inferred. Free ER calcium amount proxies concentration at fixed volume.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_itpr1 import closed, stored
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class StoreFeedback(Component):
    source = (
        "PMC2254711 supports preferential association at low luminal "
        "calcium. Assume half suppression at 1 U stored, 1 T capture "
        "at unit free protein in depleted stores and 2 T residence. "
        "Allow opening at 2/T and capture at 1/T at unit ERp44."
    )
    sensor: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    store: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    sensor_access = share(sensor, capacity=limit * sensor, grant=proportional)
    channel_access = share(channel, capacity=limit * channel, grant=proportional)
    half = parameter(1 * U, within=(0.001, 1000))
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    inhibit = cycle(rate=capture * sensor * channel * half / (half + store),
                    per_cycle=[move(1, channel, blocked), spend(1, sensor)], publish_extent=True)
    detach = cycle(rate=off * blocked,
                   per_cycle=[move(1, blocked, channel), form(1, sensor)])


free = cell.stock(cytosol, "er_luminal_erp44", U)
blocked = cell.stock(cytosol, "erp44_itpr1_inhibited", U)
parts: tuple[Component, ...] = (
    StoreFeedback(sensor=free, channel=closed, store=stored, blocked=blocked),
    synthesis(free, 0.05 * U / T, source="Assume balanced unit delivery of accessible ERp44."),
    degradation(free, 0.05 / T, source="Illustrative 20 T lifetime. No hepatic hours mapping."),
)
# Compare SERCA ATP use at matched IP3 and varying ERp44. Each
# blocked state removes four subunits from gating and no calcium.
start: dict[Stock, Quantity] = {free: 1 * U, blocked: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_erp44 = measured_lifetime("ERP44", free)
parts = life_erp44.renew(parts)
start.update(life_erp44.start)
