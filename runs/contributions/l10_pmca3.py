"""A second destination for the l01_cardiac exchangeable calcium pulse.

Q16720 GO:0005388 and GO:1990034. Borrow one Ca per ATP from reconstituted
erythrocyte pump liposomes (PMID 6135511), not an ATP2B3 measurement.
Buffer proton countertransport and voltage. Assume permissive calmodulin
at the surface. The coexpression with SERCA2a is a synthetic comparison.
Track bath return versus store uptake at equal starting calcium.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfaceCalciumPump(Component):
    source = (
        "Match l10_serca uninhibited half occupancy and maximal ATP request "
        "at equal active amount. Assume noncooperative calcium binding and "
        "low ATP regime. Reuse l10_serca calcium and l10_exchange ATP access."
    )
    active: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(0.4 / (U * T), nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    export = cycle(
        rate=activity * active * atp * inside / (half + inside),
        per_cycle=[spend(1, inside), form(1, outside), spend(1, atp),
                   form(1, adp), form(1, phosphate)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "surface_pmca3", U)
reaction = SurfaceCalciumPump(active=active, inside=calcium, outside=bath,
                              atp=atp_c, adp=adp_c, phosphate=phosphate_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, }
