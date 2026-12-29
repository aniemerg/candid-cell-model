"""R-HSA-8855648, PMID 26321637. A presynaptic LAR-RPTP contact
captures two postsynaptic SALM3 units. Select compatible meB-positive
PTPσ, for which PMC7360590 supports 2:2 assembly by SAXS. Its external
cohort is distinct from this cell's PTPRS available to neural agrin.

Use the pre-scaffolded limit. A pair of SALM3:DLG4 units can dimerize
and retain PSD95 through trans contact. Assume contact dissolution
and dimer separation precede scaffold exchange. Compare NR2B capture
and SALM2 occupancy with varying presynaptic opportunities. Count
two SALM3 and two PSD95 in both higher states, plus two PTPσ only
in the trans assembly. No phosphatase action across the junction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_salm_dlg4 import third
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SalmBridge(Component):
    source = (
        "Assume dimerization at 0.5/(U T), trans capture lumped at "
        "1/(U^2 T) and both dwell times 4 T like scaffold binding."
    )
    single: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    opposing: Stock = reads_amount(U)
    junction: Stock = reads_amount(U)
    pair = parameter(0.5 / (U * T), nonnegative=True)
    dock = parameter(1 / (U * U * T), nonnegative=True)
    loss = parameter(0.25 / T, nonnegative=True)
    assemble = cycle(rate=pair * single * single, per_cycle=[spend(2, single), form(1, dimer)])
    split = cycle(rate=loss * dimer, per_cycle=[spend(1, dimer), form(2, single)])
    capture = cycle(rate=dock * dimer * opposing * opposing,
                    per_cycle=[move(1, dimer, junction), spend(2, opposing)], publish_extent=True)
    release = cycle(rate=loss * junction,
                    per_cycle=[move(1, junction, dimer), form(2, opposing)])


dimer, opposing, junction = states = tuple(cell.stock(cytosol, label, U) for label in (
    "salm3_dlg4_dimer", "apposed_meb_ptprs", "salm3_dlg4_ptprs_bridge",
))
parts: tuple[Component, ...] = (
    SalmBridge(single=third, dimer=dimer, opposing=opposing, junction=junction),
    Access(pool=third).named("salm3_dlg4_access"),
    Access(pool=dimer).named("salm3_dimer_access"),
    # The SALM3 bridge here and the LRFN5 bridge in l12_lrfn5_ptprs both
    # spend this apposed cohort, so its owner declares its one policy.
    Access(pool=opposing).named("apposed_meb_ptprs_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
