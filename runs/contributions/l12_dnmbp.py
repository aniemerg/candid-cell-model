"""Q6XZF7, PMID 17015620. Tuba localizes through ZO-1 at apical
epithelial junctions and acts as a CDC42 GEF. Approximate recruitment
before stable actin linkage. Require departure before the existing
linking step as a timing hypothesis, without asserting overlapping sites.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_tjp1 import docked
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l11_fgd5 import gdp as resting, gtp as active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TubaRecruitment(Component):
    source = (
        "Borrow ZO-1 docking and release at 1 T unit-input encounter "
        "and 2 T residence. One recruited GEF per scaffold. Assume "
        "only recruited Tuba accesses this CDC42 cohort. Borrow FGD5 "
        "exchange at unit GTP. Existing GAPs and intrinsic reset "
        "handle subsequent hydrolysis, PIX allocates GDP-CDC42."
    )
    enzyme: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    switched: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    enzyme_access = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    scaffold_access = share(scaffold, capacity=ceiling * scaffold, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    dock = cycle(rate=capture * enzyme * scaffold,
                 per_cycle=[move(1, enzyme, recruited), spend(1, scaffold)])
    leave = cycle(rate=release * recruited,
                  per_cycle=[move(1, recruited, enzyme), form(1, scaffold)])
    exchange = cycle(rate=activity * recruited * inactive * donor,
                     per_cycle=[move(1, inactive, switched), move(1, donor, displaced)],
                     publish_extent=True)


free = cell.stock(cytosol, "available_dnmbp", U)
bound = cell.stock(cytosol, "junctional_tjp1_dnmbp", U)
parts: tuple[Component, ...] = (
    TubaRecruitment(enzyme=free, scaffold=docked, recruited=bound,
                    inactive=resting, switched=active, donor=gtp, displaced=gdp),
    synthesis(free, 0 * U / T, source="Optional epithelial Tuba supply."),
    degradation(free, 0.1 / T, source="Assume FGD5 lifetime for mobile Tuba."),
)
# Compare Par6 capture with matched CDC42 and variable junction supply.
# Bound retains one junction site, ZO-1 and Tuba through each exchange.
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
