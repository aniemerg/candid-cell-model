"""Mobile PARVA partitions between TESK1 and the existing IPP route.

Compare cofilin phosphorylation with and without ILK-LIMS2 sets at
matched mobile PARVA, TESK1 and cofilin. Count alpha-parvin in both
IPP states and in the inhibited kinase. Count each ATP debit as one
phosphocofilin until dephosphorylation, outside this early interval.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_parvin import alpha
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class KinaseRetention(Component):
    source = (
        "R-HSA-446372 and PMID 15817463. Direct actopaxin association "
        "inhibits TESK1 in vitro. Consider the pre-spreading interval "
        "before adhesion-dependent dissociation. Assume full inhibition, "
        "one mobile PARVA per kinase and no ternary assembly in this "
        "cohort. Match l02_parvin capture and sharing scales, assume "
        "2 T residence, buffered Mg and 1/T per free kinase at unit inputs."
    )
    parvin: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    sites = share(parvin, capacity=ceiling * parvin, grant=proportional)
    available = share(kinase, capacity=ceiling * kinase, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=capture * kinase * parvin,
                 per_cycle=[spend(1, kinase), spend(1, parvin), form(1, inhibited)])
    release = cycle(rate=off * inhibited,
                    per_cycle=[spend(1, inhibited), form(1, kinase), form(1, parvin)])
    mark = cycle(rate=activity * kinase * substrate * atp,
                 per_cycle=[move(1, substrate, product), move(1, atp, adp)], publish_extent=True)


active = cell.stock(cytosol, "active_tesk1", U)
bound = cell.stock(cytosol, "tesk1_parva", U)
cofilin = cell.stock(cytosol, "cofilin1", U)
marked = cell.stock(cytosol, "cofilin1_pser3", U)
route = KinaseRetention(
    parvin=alpha, kinase=active, inhibited=bound, substrate=cofilin, product=marked,
    atp=atp_c, adp=adp_c,
)
# Newly supplied TESK1 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_tesk1
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as tesk1_location
from runs.nuclear_inventory import cell as tesk1_inventory
from runs.contributions.l09_turnover import Access as tesk1_access
tesk1_unloaded = tesk1_inventory.stock(tesk1_location, "tesk1_unloaded", U)
tesk1_retirement = 0.05 / T

parts: tuple[Component, ...] = (
    route,
    synthesis(tesk1_unloaded, 0 * U / T, source="Optional TESK1 pulse without continued input."),
    degradation(tesk1_unloaded, tesk1_retirement, source="Assume 20 T lifetime of free kinase only."),
)
start: dict[Stock, Quantity] = {active: 0 * U, bound: 0 * U, cofilin: 0 * U, marked: 0 * U}
start[tesk1_unloaded] = 0 * U
parts = (*parts,
    tesk1_access(pool=tesk1_unloaded).named("bl_tesk1_unloaded_access"),
)
