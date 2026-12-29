"""Q8NCM2 RHEA:29463. PMID 11943152, human EAG1 and EAG2
coexpression supports dominant slow activation of mixed channels.
Channelpedia Kv10.2, oocyte comparison, about fourfold slower EAG2
activation. Transfer that ratio to an imposed depolarization only.
Choose 2:2 for the mixed tetramer as an illustrative occupancy.

At fixed total dimers vary EAG2 and compare early K loss and Na/K
pump recovery. Count two parental dimers per homomer and one of
each per mixed channel. Limit to a single sustained depolarization
without closing, voltage feedback or subunit turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EagPulse(Component):
    source = (
        "Assume random dimer pairing with equal surface delivery "
        "rates. Count both orders for mixed assembly. Use 1 T "
        "assembly at two identical dimers and 1 T EAG2 opening. "
        "Borrow TRESK K permeability under outward drive."
    )
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    fast: Stock = reads_amount(U)
    slow: Stock = reads_amount(U)
    mixed: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    both: Stock = reads_amount(U)
    ki: Stock = reads_amount(U)
    ko: Stock = reads_amount(U)
    assembly = parameter(0.25 / (U * T), nonnegative=True)
    opening = parameter(1 / T, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    homo1 = cycle(rate=assembly * one * one, per_cycle=[spend(2, one), form(1, fast)])
    homo2 = cycle(rate=assembly * two * two, per_cycle=[spend(2, two), form(1, slow)])
    hetero = cycle(rate=2 * assembly * one * two,
                   per_cycle=[spend(1, one), spend(1, two), form(1, mixed)])
    open1 = flow(source=fast, target=first, rate=4 * opening * fast)
    open2 = flow(source=slow, target=second, rate=opening * slow)
    open12 = flow(source=mixed, target=both, rate=opening * mixed)
    exit_k = flow(source=ki, target=ko, rate=permeability * (first + second + both) * ki,
                  publish_total=True)


one, two, fast, slow, mixed, first, second, both = (
    cell.stock(cytosol, "eag_" + name, U) for name in (
        "kcnh1_dimer", "kcnh5_dimer", "closed1", "closed2", "closed12", "open1", "open2", "open12",
    )
)
route = EagPulse(one=one, two=two, fast=fast, slow=slow, mixed=mixed,
                 first=first, second=second, both=both, ki=potassium_in, ko=potassium_out)
parts: tuple[Component, ...] = (
    route, Access(pool=one).named("eag1_access"), Access(pool=two).named("eag2_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (one, two, fast, slow, mixed, first, second, both)}
