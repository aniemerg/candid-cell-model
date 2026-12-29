"""Q9UKV8 GO:0035198 and GO:0035278. Human cellular studies
(Mol Cancer Res 12, 1535, 2014, miR-26a/b and CDC6) support
repression of CDC6. Model a supplied endogenous miR-26 family cohort
and other guides competing for initially free cytosolic AGO2. Assume
equal loading and guide lifetimes. No claim of measured occupancy.

Count a loss of translation competence through the existing inactive
message state. Existing commitments complete. No direct slicing assumed.
At unit guide assume loading within 1 T, 4 T residence before guide
turnover, and a repression coefficient matching basal shortening at
1 U loaded AGO2. Only free AGO2 retires. Each return total counts one
lost guide. Supply both guides explicitly for the competition case."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import flow, share, proportional
from runs.contributions.l04_cdc6 import message, inactive


class GuideCompetition(Component):
    source = __doc__
    ago2: Stock = reads_amount(U)
    guide: Stock = reads_amount(U)
    other: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(0.25 / T, nonnegative=True)
    repression = parameter(0.25 / (U * T), nonnegative=True)
    limit = parameter(3 / T, nonnegative=True)
    access = share(ago2, capacity=limit * ago2, grant=proportional)
    demand = share(message, capacity=limit * message, grant=proportional)
    load = cycle(rate=binding * ago2 * guide,
                 per_cycle=[spend(1, ago2), spend(1, guide), form(1, loaded)])
    compete = cycle(rate=binding * ago2 * other,
                    per_cycle=[spend(1, ago2), spend(1, other), form(1, occupied)])
    recycle = flow(source=loaded, target=ago2, rate=turnover * loaded, publish_total=True)
    free_other = flow(source=occupied, target=ago2, rate=turnover * occupied, publish_total=True)
    silence = flow(source=message, target=inactive, rate=repression * loaded * message,
                   publish_total=True)


ago2 = cell.stock(cytosol, "free_ago2", U)
guide = cell.stock(cytosol, "mir26_family", U)
other = cell.stock(cytosol, "other_mirna", U)
loaded = cell.stock(cytosol, "ago2_mir26", U)
occupied = cell.stock(cytosol, "ago2_other_mirna", U)
reaction = GuideCompetition(
    ago2=ago2,
    guide=guide,
    other=other,
    loaded=loaded,
    occupied=occupied,
    message=message,
    inactive=inactive,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (ago2,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    ago2: 1 * U,
    guide: 0 * U,
    other: 0 * U,
    loaded: 0 * U,
    occupied: 0 * U,
}
