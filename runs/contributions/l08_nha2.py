"""Optional plasma membrane route, separate from intracellular NHA2.

Q86UD5 rows 514948-9 and GO:0005886. PMC3476291 MDCK experiments
support cation efflux driven by inward H+ gradients and surface V-ATPase
coupling. Borrow direction under an acid-out pulse. Equal effective
volumes and electroneutral 1:1 exchange assumed. No pH calibration.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l08_zinc import ProtonRecovery
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Nha2(Component):
    source = (
        "Allow reversal as the gradients change. Assume a forward hazard "
        "of 0.2/T at 1 U active NHA2 and 2 U external protons. Share "
        "mobilizable intracellular protons with the dedicated surface pump."
    )
    carrier: Stock = reads_amount(U)
    na_i: Stock = reads_amount(U)
    na_o: Stock = reads_amount(U)
    h_i: Stock = reads_amount(U)
    h_o: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(h_i, capacity=limit * h_i, grant=proportional)
    efflux = cycle(rate=activity * carrier * na_i * h_o,
                   per_cycle=[move(1, na_i, na_o), move(1, h_o, h_i)], publish_extent=True)
    influx = cycle(rate=activity * carrier * na_o * h_i,
                   per_cycle=[move(1, na_o, na_i), move(1, h_i, h_o)], publish_extent=True)


nha2 = cell.stock(cytosol, "surface_nha2", U)
pump = cell.stock(cytosol, "active_surface_v_atpase", U)
h_o = cell.stock(cytosol, "external_exchangeable_protons", U)
h_i = cell.stock(cytosol, "internal_surface_protons", U)
exchange = Nha2(carrier=nha2, na_i=sodium_in, na_o=sodium_out, h_i=h_i, h_o=h_o)
# Reuse the 10 H per 3 ATP ideal stoichiometry for a separate surface
# population. Only ATP and ADP are shared with organelle proton pumps.
restore = ProtonRecovery(pump=pump, acid=h_o, displaced=h_i, atp=atp_c, adp=adp_c).named("surface_v_atpase")
parts: tuple[Component, ...] = (exchange, restore, *(
    process for protein in (nha2, pump) for process in (
        synthesis(protein, 0 * U / T, source="Closed surface insertion pulse."),
        degradation(protein, 0.1 / T, source="Assume 10 T mean residence as in SGLT1."),
    )
))
# Supply 1 U each carrier and pump. Compare ATP spent by both surface
# pumps and sodium partitions. H_i + H_o remains 2 U.
start: dict[Stock, Quantity] = {nha2: 0 * U, pump: 0 * U, h_o: 2 * U, h_i: 0 * U}
