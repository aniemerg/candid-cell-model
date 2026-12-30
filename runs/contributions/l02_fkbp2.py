"""P26885 RHEA:16237. Optional beta-cell ER proinsulin cohort.

PMC9855983 reports human beta-cell FKBP2 and cis-to-trans activity on
a proinsulin peptide. Assume the trans state can commit to folding.
The intact precursor's required conformation is uncertain. Accelerate
both directions equally so FKBP2 does not change equilibrium in the
absence of folding. Count one export slot per folded cargo equivalent.
R-HSA-264997 and doi:10.1007/s00125-020-05192-7 support a
productive in vitro P4HB route. Track one disulfide per exchange,
three per exported chain. Select successful pairings without assuming
a specific bond order or exclusive in vivo oxidase. Supply oxidized
PDI or ERO1B and oxygen for this branch. Compare ZnT8-dependent
granule storage across equal total PDI with different redox ratios.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, flow, parameter, reads_amount
from runs.contributions.l02_ero1b import oxidized, reduced
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ProinsulinIsomerization(Component):
    source = (
        "Assume 9:1 trans bias and a slow 0.1/T spontaneous cis exit. "
        "At 1 U FKBP2 match the 1/T effective commitment hazard "
        "borrowed from FKBP10. Commitment begins oxidation. "
        "No hepatocyte half-life extrapolation."
    )
    enzyme: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    trans: Stock = reads_amount(U)
    oxidant: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    basal = parameter(0.1 / T, nonnegative=True)
    acceleration = parameter(0.9 / (U * T), nonnegative=True)
    commitment = parameter(1 / (U * T), nonnegative=True)
    _exchange = basal + acceleration * enzyme
    forward = flow(source=cis, target=trans, rate=_exchange * cis, publish_total=True)
    reverse = flow(source=trans, target=cis, rate=_exchange * trans * (1 / 9))
    initiate = cycle(rate=commitment * trans * oxidant,
                     per_cycle=[move(1, trans, first), move(1, oxidant, spent)])
    continue_fold = cycle(rate=commitment * first * oxidant,
                          per_cycle=[move(1, first, second), move(1, oxidant, spent)])
    fold = cycle(rate=commitment * second * oxidant,
                 per_cycle=[move(1, second, folded), move(1, oxidant, spent)], publish_extent=True)


active = cell.stock(cytosol, "er_active_fkbp2", U)
cis, trans, first, second, folded, loaded, outbound, arrived = (
    cell.stock(cytosol, "proinsulin_" + stage, U)
    for stage in ("er_cis", "er_trans", "one_ss", "two_ss", "er_folded", "copii", "outbound", "golgi")
)
parts: tuple[Component, ...] = (
    ProinsulinIsomerization(enzyme=active, cis=cis, trans=trans, oxidant=oxidized,
                             spent=reduced, first=first, second=second, folded=folded),
    Access(pool=trans).named("proinsulin_trans_access"),
    Budding(cargo=folded, capacity=free, loaded=loaded, outbound=outbound,
            arrived=arrived).named("proinsulin_export"),
    synthesis(active, 0.1 * U / T, source="Assume ER delivery at 1 U steady abundance."),
    degradation(active, 0.1 / T, source="Borrow FKBP10 illustrative lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {
    active: 1 * U, **{s: 0 * U for s in (cis, trans, first, second, folded, loaded, outbound, arrived)},
}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_fkbp2 = measured_lifetime("FKBP2", active)
parts = life_fkbp2.renew(parts)
start.update(life_fkbp2.start)
