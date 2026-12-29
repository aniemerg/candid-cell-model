"""O43286 RHEA:31495, PMID 24498430. Distinct Golgi B4GALT5.

Consume only lumen-facing GlcCer delivered through l11_b4galt6.
Each transfer releases UDP and supplies the shared ST3GAL5 versus
B3GNT5 branch. No duplicate lipid import or independent LacCer seed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l02_b4galt3 import laccer
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l11_b4galt6 import inner
from runs.contributions.l12_lactose import gal
from runs.protein_turnover import degradation, synthesis


class GolgiB4Galt5(Component):
    source = (
        "Borrow l11_b4galt6 amount scales from human tubular preparation "
        "PMID 3099851, 3 U GlcCer and 0.5 U UDP-Gal. Neither value "
        "is isoform specific. Match turnover at saturation and permit "
        "two substrate pool equivalents per T. Metal and H+ buffered."
    )
    active: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(lipid, capacity=limit * lipid, grant=proportional)
    convert = cycle(
        rate=turnover * active * lipid / (lipid + 3 * U) * donor / (donor + 0.5 * U),
        per_cycle=[move(1, lipid, product), move(1, donor, released)],
        publish_extent=True,
    )


active = golgi_stock("active_b4galt5")
parts: tuple[Component, ...] = (
    GolgiB4Galt5(active=active, lipid=inner, donor=gal, product=laccer, released=udp),
    synthesis(active, 0.05 * U / T, source="Match B4GALT6 assumed supply."),
    degradation(active, 0.05 / T, source="Borrow B4GALT6 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
