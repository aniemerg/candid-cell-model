"""P26885 RHEA:16237. Optional beta-cell ER proinsulin cohort.

PMC9855983 reports human beta-cell FKBP2 and cis-to-trans activity on
a proinsulin peptide. Assume the trans state can commit to folding.
The intact precursor's required conformation is uncertain. Accelerate
both directions equally so FKBP2 does not change equilibrium in the
absence of folding. Count one export slot per folded cargo equivalent.
Stop at Golgi arrival, without mature insulin or secretion claims.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ProinsulinIsomerization(Component):
    source = (
        "Assume 9:1 trans bias and a slow 0.1/T spontaneous cis exit. "
        "At 1 U FKBP2 match the 1/T effective commitment hazard "
        "borrowed from FKBP10. Disulfide maturation is implicit. "
        "No hepatocyte half-life extrapolation."
    )
    enzyme: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    trans: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    basal = parameter(0.1 / T, nonnegative=True)
    acceleration = parameter(0.9 / (U * T), nonnegative=True)
    commitment = parameter(1 / T, nonnegative=True)
    _exchange = basal + acceleration * enzyme
    forward = flow(source=cis, target=trans, rate=_exchange * cis, publish_total=True)
    reverse = flow(source=trans, target=cis, rate=_exchange * trans * (1 / 9))
    fold = flow(source=trans, target=folded, rate=commitment * trans, publish_total=True)


active = cell.stock(cytosol, "er_active_fkbp2", U)
cis, trans, folded, loaded, outbound, arrived = (
    cell.stock(cytosol, "proinsulin_" + stage, U)
    for stage in ("er_cis", "er_trans", "er_folded", "copii", "outbound", "golgi")
)
parts: tuple[Component, ...] = (
    ProinsulinIsomerization(enzyme=active, cis=cis, trans=trans, folded=folded),
    Budding(cargo=folded, capacity=free, loaded=loaded, outbound=outbound,
            arrived=arrived).named("proinsulin_export"),
    synthesis(active, 0.1 * U / T, source="Assume ER delivery at 1 U steady abundance."),
    degradation(active, 0.1 / T, source="Borrow FKBP10 illustrative lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {
    active: 1 * U, **{s: 0 * U for s in (cis, trans, folded, loaded, outbound, arrived)},
}
