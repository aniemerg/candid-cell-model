"""PMID 31467083, RPE-1 cells. TRAPPC14 links TRAPPII and Rabin8
and interacts with CEP83 and FBF1. Follow a tether-assisted route
beside the existing direct docking approximation. Treat a fraction
of Golgi TRAPPII as exchangeable with preciliary carriers, already
containing TRAPPC14. No extra TRAPPII synthesis or Rab exchange.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l11_rab1b import gef
from runs.contributions.l11_cep164 import loaded, rab, basal, assembled, docked
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PreciliaryTether(Component):
    source = (
        "Assume one accessible TRAPPC14 site per participating TRAPPII, "
        "one loaded Rab11A:GTP-Rabin8 carrier and one unprimed appendage "
        "per tether. Borrow CEP164 unit-input encounter scale. Assume "
        "2 T escape and 1 T docking, with rapid return of coat and "
        "Rab11A. While tethered exclude TRAPPII from Golgi Rab1B exchange."
    )
    complex_: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    tether: Stock = reads_amount(U)
    attached: Stock = reads_amount(U)
    targeting: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    allocation = share(complex_, capacity=limit * complex_, grant=proportional)
    exits = share(tether, capacity=limit * tether, grant=proportional)
    competent = parameter(1, within=(0, 1))
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    arrival = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=binding * competent * complex_ * carrier * site,
                    per_cycle=[move(1, site, tether), spend(1, carrier), spend(1, complex_)])
    escape = cycle(rate=release * tether,
                   per_cycle=[move(1, tether, site), form(1, carrier), form(1, complex_)])
    dock = cycle(rate=arrival * tether, publish_extent=True,
                 per_cycle=[move(1, tether, attached), form(1, complex_),
                            form(1, targeting), form(1, delivered)])


tether = cell.stock(cytosol, "trappc14_rabin8_cep83_tether", U)
parts: tuple[Component, ...] = (
    PreciliaryTether(complex_=gef, carrier=loaded, site=assembled, tether=tether,
                     attached=docked, targeting=rab, delivered=basal),
)
# Compare basal Rab8 activation and Golgi Rab1B exchange across competent
# fractions. Include tether in TRAPPII, loaded carrier and appendage totals.
start: dict[Stock, Quantity] = {tether: 0 * U}
