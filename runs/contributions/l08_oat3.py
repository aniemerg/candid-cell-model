"""MAR11223. Select the inward homovanillate direction of the
reversible exchange under outward alpha-ketoglutarate (AKG) drive.
Assume renal human OAT3 accepts the rat ortholog substrate in this
optional setting. Endothelial evidence does not set renal abundance.

At fixed external homovanillate compare OAT1 competition for AKG
and NaDC3 recovery. Track one AKG outward per inward homovanillate.
Keep COMT-dependent formation separate when balancing homovanillate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter
from runs.contributions.l05_dopac import hva
from runs.contributions.l08_nadc3 import akg, akg_out
from runs.contributions.l08_oat1 import RenalAnionExchange
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HomovanillateExchange(RenalAnionExchange):
    source = (
        "doi:10.1097/01.WCB.0000050062.57184.75 rat OAT3 in oocytes "
        "Km 274 micromolar. Borrow at NaDC3 external scale 1 mM/U. "
        "Assume OAT1 1 U AKG midpoint and 1/T saturated turnover."
    )
    half = parameter(0.274 * U, within=(0.001, 1000))
    uptake = cycle(
        rate=RenalAnionExchange.turnover * RenalAnionExchange.carrier
        * RenalAnionExchange.free / (half + RenalAnionExchange.free)
        * RenalAnionExchange.donor / (RenalAnionExchange.keto_half + RenalAnionExchange.donor),
        per_cycle=[move(1, RenalAnionExchange.free, RenalAnionExchange.inside),
                   move(1, RenalAnionExchange.donor, RenalAnionExchange.returned)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "basolateral_slc22a8", U)
bath = cell.stock(cytosol, "outside_homovanillate", U)
parts: tuple[Component, ...] = (
    HomovanillateExchange(carrier=active, free=bath, inside=hva, donor=akg, returned=akg_out),
    synthesis(active, 0 * U / T, source="Optional basolateral renal delivery."),
    degradation(active, 0.1 / T, source="Borrow assumed NaDC3 10 T residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U, bath: 0 * U}
