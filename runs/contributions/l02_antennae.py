"""R-HSA-975919. Transfer the uncapped GnT-IV/V products to
the terminal-GlcNAc inventory used by B4GALT1 and B4GALT2. Count
three sites on each triantennary chain and four on tetraantennary.
PMC5461401 supports terminal GlcNAc elaboration into LacNAc.
Assume equal accessibility, without predicting modification order.

Each backbone leaves the branching pool once. Exposure adds no
sugars. Each actual galactosylation still spends one UDP-Gal and
returns one UDP through the existing enzyme routes. Compare terminal
LacNAc with MGAT5 supply and fixed UDP-Gal. Earlier transit competes
with fourth-branch addition on the GnT-IV isomer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l02_mgat4b import branched
from runs.contributions.l02_mgat5 import tri, tetra
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l12_lactose import site


class AntennaPresentation(Component):
    source = "Assume 2 T transit into the terminal processing pool and 2/T GnT-IV product access."
    iv: Stock = reads_amount(U)
    v: Stock = reads_amount(U)
    both: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    transit = parameter(0.5 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(iv, capacity=limit * iv, grant=proportional)
    from_iv = cycle(rate=transit * iv, per_cycle=[move(1, iv, three), form(3, sites)], publish_extent=True)
    from_v = cycle(rate=transit * v, per_cycle=[move(1, v, three), form(3, sites)], publish_extent=True)
    from_both = cycle(rate=transit * both, per_cycle=[move(1, both, four), form(4, sites)], publish_extent=True)


three = golgi_stock("triantennary_presented_backbones")
four = golgi_stock("tetraantennary_presented_backbones")
route = AntennaPresentation(iv=branched, v=tri, both=tetra, sites=site, three=three, four=four)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {three: 0 * U, four: 0 * U}
