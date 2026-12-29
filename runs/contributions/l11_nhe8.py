"""NHE8 trades Golgi proton availability for NCKX5 sodium supply.

Vary active exchanger at fixed TMEM165 and NCKX5. Luminal sodium gain
equals cytosolic proton gain on this route. Account separately for
divalent exchange, other surface fluxes and ATP-dependent gradients.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l09_tmem165 import protons
from runs.contributions.l10_mct1 import h_in
from runs.contributions.l10_nak import sodium_in
from runs.contributions.l11_nckx5 import na
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GolgiProtonExchange(Component):
    source = (
        "Q9Y2E8 RHEA:29419, PMID 15522866 mid/trans-Golgi localization "
        "and lumen alkalinization in human cells. Select sodium mode. "
        "Use reported 130 mM apparent Na Km with hypothetical 10 mM/U "
        "reference on both faces. Treat proton stocks as exchangeable "
        "equivalents with 1 U half-scale, no pH inference. Symmetric "
        "independent occupancies, 1:1 exchange and 1/T maximal turnover "
        "to approach TMEM165 scale with dilute sodium. Share available "
        "luminal Na at one pool/T with four-Na NCKX5 export."
    )
    carrier: Stock = reads_amount(U)
    na_c: Stock = reads_amount(U)
    na_g: Stock = reads_amount(U)
    h_c: Stock = reads_amount(U)
    h_g: Stock = reads_amount(U)
    half = parameter(13 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    limit = parameter(1 / T, nonnegative=True)
    access = share(na_g, capacity=limit * na_g, grant=proportional)
    _scale = turnover * carrier / ((half + na_c + na_g) * (h_c + h_g + 1 * U))
    load = cycle(rate=_scale * na_c * h_g,
                 per_cycle=[move(1, na_c, na_g), move(1, h_g, h_c)], publish_extent=True)
    unload = cycle(rate=_scale * na_g * h_c,
                   per_cycle=[move(1, na_g, na_c), move(1, h_c, h_g)], publish_extent=True)


carrier = cell.stock(cytosol, "golgi_active_slc9a8", U)
route = GolgiProtonExchange(carrier=carrier, na_c=sodium_in, na_g=na, h_c=h_in, h_g=protons)
supply = synthesis(carrier, 0 * U / T, source="Optional mature NHE8 pulse only.")
loss = degradation(carrier, 0.1 / T, source="Borrow NCKX5 10 T Golgi lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {carrier: 0 * U}
