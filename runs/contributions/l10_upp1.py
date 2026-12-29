"""Compare UCK1 access with equal UPP1 sites during a phosphate
pulse versus a ribose 1-P pulse. PGM2 competes for the reverse donor.
Each direction conserves pyrimidine, pentose and phosphorus separately.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_pnp import ribose
from runs.contributions.l01_upp2 import uracil
from runs.contributions.l09_uck1 import uridine
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OrderedUridineExchange(Component):
    source = (
        "Q16831 RHEA:24388. Human UPP1 PMID 20226755 supports Pi "
        "binding before uridine, uracil leaving before ribose 1-P. "
        "Approximate ordered occupancy by excluding singly bound "
        "nucleoside and base states. Ignore cooperativity. Borrow all "
        "scales including 0.76 U uridine from l01_upp2 so both routes "
        "share the same illustrative unconstrained equilibrium."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    forward = parameter(1 / T, nonnegative=True)
    reverse = parameter(2 / T, nonnegative=True)
    _p = pi / (1 * U)
    _r = sugar / (1 * U)
    _loaded = _p * substrate / (0.76 * U)
    _returning = _r * base / (1 * U)
    _free = enzyme / (1 + _p + _loaded + _returning + _r)
    split = cycle(rate=forward * _free * _loaded,
                  per_cycle=[move(1, substrate, base), move(1, pi, sugar)], publish_extent=True)
    rebuild = cycle(rate=reverse * _free * _returning,
                    per_cycle=[move(1, base, substrate), move(1, sugar, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_upp1", U)
route = OrderedUridineExchange(enzyme=active, substrate=uridine, pi=phosphate_c,
                                base=uracil, sugar=ribose)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume balanced supply at 1 U."),
    degradation(active, 0.05 / T, source="Borrow UPP2 illustrative 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
