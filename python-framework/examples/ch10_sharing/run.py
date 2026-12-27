"""Change only the starting stock, then change only the policy."""

from cellmodel import Cell, T, U, compose, run

from .supply import Claimant, Pool, PriorityPool

cell = Cell("cell", source="Four units in stock, no replenishment. All invented.")
pool = cell.subject("pool", "common supply")
first = cell.subject("first", "first contributor")
second = cell.subject("second", "second contributor")
supply = cell.stock(pool, "material", U)
work_1 = cell.stock(first, "work", U)
work_2 = cell.stock(second, "work", U)

synthesis = Claimant(supply=supply, work=work_1).named("synthesis")
other = Claimant(supply=supply, work=work_2).named("other")

# Two perfectly reasonable rules, and no policy.
no_policy = run(
    compose(cell, synthesis, other),
    label="two claimants, no policy",
    until=3 * T,
    start={supply: 4 * U, work_1: 0 * U, work_2: 0 * U},
    parameters={other.request: 1 * U / T},
)

four_proportional = no_policy.with_model(
    compose(cell, synthesis, other, Pool(supply=supply)), label="four, proportional"
)
two_proportional = four_proportional.changing({supply: 2 * U}, label="two, proportional")
four_priority = no_policy.with_model(
    compose(cell, synthesis, other, PriorityPool(supply=supply, first=synthesis.use)),
    label="four, first claimant has priority",
)
