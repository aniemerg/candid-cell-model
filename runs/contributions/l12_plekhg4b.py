"""PMIDs 32203420 and 33310911, CDC42 exchange and junctional
actin remodeling. PMC10881155 Fig 8 supports PI(4,5)P2, ANXA2 and
calcium-dependent junctional accumulation. Model intracellular ANXA2
sites separately from PCSK9-facing extracellular annexin in l08_ldlr.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_fgd5 import gdp as resting, gtp as active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class JunctionTransfer(Component):
    source = (
        "Assume lipid association precedes ANXA2 capture, one of each "
        "retained. Use rapid calcium sensing with negligible depletion "
        "and 1 U half-effect. Borrow l12_dnmbp docking, dissociation "
        "and exchange scales. Only junctional GEF accesses this CDC42 "
        "cohort. No direct RhoA regulation inferred."
    )
    mobile: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    annexin: Stock = reads_amount(U)
    junction: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    switched: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(mobile, capacity=limit * mobile, grant=proportional)
    partition = share(basal, capacity=limit * basal, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=association * mobile * lipid,
                 per_cycle=[move(1, mobile, basal), spend(1, lipid)])
    detach = cycle(rate=off * basal, per_cycle=[move(1, basal, mobile), form(1, lipid)])
    localize = cycle(rate=association * basal * annexin * ca / (ca + 1 * U),
                     per_cycle=[move(1, basal, junction), spend(1, annexin)])
    leave = cycle(rate=off * junction, per_cycle=[move(1, junction, basal), form(1, annexin)])
    exchange = cycle(rate=activity * junction * inactive * donor,
                     per_cycle=[move(1, inactive, switched), move(1, donor, released)],
                     publish_extent=True)


mobile, basal, annexin, junction = (
    cell.stock(cytosol, name, U) for name in (
        "mobile_plekhg4b", "pip2_plekhg4b", "junctional_anxa2_sites", "anxa2_pip2_plekhg4b",
    )
)
parts: tuple[Component, ...] = (
    JunctionTransfer(mobile=mobile, lipid=pip2, basal=basal, ca=calcium, annexin=annexin,
                     junction=junction, inactive=resting, switched=active, donor=gtp, released=gdp),
    Access(pool=junction).named("junctional_plekhg4b_access"),
    synthesis(mobile, 0 * U / T, source="Optional epithelial GEF supply."),
    degradation(mobile, 0.1 / T, source="Assume 10 T mobile lifetime as for Tuba."),
)
# Compare Par6 occupancy under equal calcium input with varying ANXA2.
# Count basal and junction in the PIP2 balance and all three GEF states.
start: dict[Stock, Quantity] = {s: 0 * U for s in (mobile, basal, annexin, junction)}
