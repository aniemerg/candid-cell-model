"""Human-GEM MAR05446. PMID 16586096, human MRP4 in membrane
vesicles, apparent urate midpoint 1.5 ± 0.3 mM and Hill coefficient
1.7 ± 0.2. Use 1 mM per cytosolic U as for GLUT9. The reported
47 pmol/min/mg maximum does not calibrate turnover per pump.

In an optional proximal tubule pulse compare basolateral GLUT9
delivery and apical URAT1 recapture at matched XDH input with
varying surface MRP4. Sum cytosolic, apical and interstitial
urate. Debit one ATP per apical export as in the reconstruction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, function, move, parameter, reads_amount
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_urat1 import urate, urate_o
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


@function(units_of="active")
def occupied(active: Quantity, amount: Quantity, midpoint: Quantity) -> Quantity:
    weight = (max(0, amount.value) / midpoint.value) ** 1.7
    return active * (weight / (1 + weight))


class ApicalMrpFour(Component):
    source = (
        "Use Hill dependence without inferring a subunit count. "
        "Assume mature apical pumps with negligible competing cargo, "
        "1 U ATP midpoint, GLUT9 1/T maximum, buffered Mg, water and protons."
    )
    active: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1.5 * U, within=(0.001, 1000))
    export = cycle(
        rate=turnover * occupied.of(active, inside, half) * donor / (1 * U + donor),
        per_cycle=[move(1, inside, bath), move(1, donor, spent), form(1, phosphate)],
        publish_extent=True,
    )


carrier = cell.stock(cytosol, "apical_abcc4", U)
route = ApicalMrpFour(active=carrier, inside=urate, bath=urate_o, donor=atp_c,
                      spent=adp_c, phosphate=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Conditional pre-existing renal surface cohort."),
    degradation(carrier, 0.1 / T, source="Match OAT10 illustrative surface lifetime."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}
