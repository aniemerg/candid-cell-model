"""Reduced osmotic response on the plasma membrane.

R03 O94778 79794 (water channel, IDA) and 79832 (membrane, ISS).
PMC8749175 Figs 1-2, oocytes expressing human AQP8 swelled in hypotonic
medium. Borrow direction only. Water amounts proxy two finite volumes.
Include Na, K and Cl in an ideal osmole proxy. Ignore other solutes, pressure,
electroneutrality constraints and feedback of dilution into existing rates.
These volume units are independent of water buffered in chemical reactions.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l10_nak import sodium_in, sodium_out, potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class WaterExchange(Component):
    source = (
        "Net influx is proportional to Si*Wo - So*Wi for osmoles S and "
        "water W. This gives the sign and equilibrium of Si/Wi - So/Wo "
        "with finite, volume-dependent mobility. The two nonnegative "
        "terms are bookkeeping, not measured unidirectional fluxes. At "
        "14 U total osmoles and 1 U channels choose relaxation time 1 T."
    )
    channels: Stock = reads_amount(U)
    na_i: Stock = reads_amount(U)
    na_o: Stock = reads_amount(U)
    k_i: Stock = reads_amount(U)
    k_o: Stock = reads_amount(U)
    cl_i: Stock = reads_amount(U)
    cl_o: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    mobility = parameter((1 / 14) / (U * U * T), nonnegative=True)
    inward = flow(source=outside, target=inside,
                  rate=mobility * channels * outside * (na_i + k_i + cl_i))
    outward = flow(source=inside, target=outside,
                   rate=mobility * channels * inside * (na_o + k_o + cl_o))


channels = cell.stock(cytosol, "surface_aqp8", U)
inside = cell.stock(cytosol, "water_inside", U)
outside = cell.stock(cytosol, "water_outside", U)
exchange = WaterExchange(
    channels=channels, na_i=sodium_in, na_o=sodium_out, k_i=potassium_in,
    k_o=potassium_out, cl_i=chloride_in, cl_o=chloride_out, inside=inside, outside=outside,
)
parts: tuple[Component, ...] = (
    exchange,
    synthesis(channels, 0.1 * U / T, source="Assume balanced insertion of assembled pores."),
    degradation(channels, 0.1 / T, source="Borrow 10 T surface lifetime from sodium pump."),
)
# Initial volume ratio matches the 6:8 reference osmole ratio so only
# changes in shared solutes or an imposed imbalance generate net movement.
start: dict[Stock, Quantity] = {channels: 1 * U, inside: 6 * U, outside: 8 * U}
