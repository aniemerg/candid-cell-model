"""A8MUP2 RHEA:55544 PMID 28887308. PMC5663892 reports inhibition
of human METTL12-dependent CS methylation by oxaloacetate and SAH,
and lower CS activity after in vitro methylation. Follow one Lys395
per CS site equivalent. Use an initially unmarked accessible cohort
and the same stable CS assumption as l03_pdk4 over the pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_mettl8 import sam, sah
from runs.contributions.l03_pdk4 import cs, oxaloacetate, acetyl_coa, citrate, coa
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CitrateMarking(Component):
    source = (
        "Assume equal dilute methylation rates at all three stages "
        "and independent inhibition with 1 U midpoints. Use the "
        "l03_pdk4 condensation coefficient with illustrative 10% "
        "decrements per mark. No calibration to cellular CS activity."
    )
    writer: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    oaa: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    _rate = transfer * writer * donor * (1 * U) / (1 * U + oaa) * (1 * U) / (1 * U + spent)
    first = cycle(rate=_rate * bare, per_cycle=[move(1, bare, mono), move(1, donor, spent)])
    second = cycle(rate=_rate * mono, per_cycle=[move(1, mono, di), move(1, donor, spent)])
    third = cycle(rate=_rate * di, per_cycle=[move(1, di, tri), move(1, donor, spent)])
    condense = cycle(
        rate=activity * (0.9 * mono + 0.8 * di + 0.7 * tri) * oaa * acetyl,
        per_cycle=[spend(1, oaa), spend(1, acetyl), form(1, free), form(1, product)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_cskmt", U)
mono, di, tri = (cell.stock(matrix, f"citrate_synthase_k395_me{i}", U) for i in (1, 2, 3))
route = CitrateMarking(writer=active, bare=cs, mono=mono, di=di, tri=tri, donor=sam, spent=sah,
                       oaa=oxaloacetate, acetyl=acetyl_coa, free=coa, product=citrate)
parts: tuple[Component, ...] = (
    route, synthesis(active, 0.05 * U / T, source="Assume unit imported activity."),
    degradation(active, 0.05 / T, source="Borrow PDK4 mean lifetime."),
)
# Compare total condensation across both routes. CS sites are conserved.
# Mono + twice di + three times tri counts SAM used by this enzyme.
start: dict[Stock, Quantity] = {active: 1 * U, mono: 0 * U, di: 0 * U, tri: 0 * U}
