"""Q9NRM0 RHEA:60368. Use long GLUT9a at the basolateral face,
separate from apical URAT1 and OAT10. Human SLC2A9 urate transport
in oocytes (PMIDs 18327257, 18842065). Adopt the packet's 900 µM
apparent Km as a proxy for both directions. At the OAT10 scale of
1 mM/U this is 0.9 U. Keep the separate 433 µM assay (PMID 29967582)
as an alternative rather than pooling affinity estimates.

A luminal pulse can move via apical lactate exchange to cytosol and
then the finite interstitial compartment. Removing cytosolic urate
reduces reverse OAT10 exchange. Count urate in all three locations.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l11_urat1 import urate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BasolateralUrate(Component):
    source = (
        "Illustrative zero-voltage limit of reversible uniport, equal "
        "effective volumes, shared saturation and no sugar stimulation. "
        "Borrow OAT10 1/T turnover. Allow two intracellular pools per T "
        "for competing exits. No Na or lactate coupling at this face."
    )
    carrier: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    blood: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    km = parameter(0.9 * U, within=(0.001, 1000))
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(inside, capacity=ceiling * inside, grant=proportional)
    _rate = turnover * carrier / (km + inside + blood)
    exit_cell = cycle(rate=_rate * inside, per_cycle=[move(1, inside, blood)], publish_extent=True)
    return_cell = cycle(rate=_rate * blood, per_cycle=[move(1, blood, inside)], publish_extent=True)


carrier = cell.stock(cytosol, "basolateral_glut9a", U)
blood = cell.stock(cytosol, "interstitial_urate", U)
route = BasolateralUrate(carrier=carrier, inside=urate, blood=blood)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Optional renal pulse without continued insertion."),
    degradation(carrier, 0.1 / T, source="Borrow OAT10 surface residence of 10 T."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U, blood: 0 * U}
