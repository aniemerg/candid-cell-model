"""Reactome R-HSA-9969546. PMID 37934199 associates ZMYND12,
TTC29 and DNAH1 in flagella. Transfer this association to the airway
cohort as a hypothesis. Assume a 1:1 accessory pair recruits one
heavy chain and one shared DNALI1-containing set before TTC12-dependent
maturation in l01_dnah1. This is a lumped ordering, not a measured
intermediate sequence. Supply loose chains instead of preloading pending.

At limiting DNALI1 compare DNAH3 and DNAH12 completion with varying
TTC29. Count one TTC29 and ZMYND12 in every pair and subsequent d
state, including cumulative installation. Do not duplicate IFT demand.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_dnah1 import pending
from runs.contributions.l12_ida_ac import accessory
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ArmDPartners(Component):
    source = __doc__
    ttc29: Stock = reads_amount(U)
    zmynd12: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    dnah1: Stock = reads_amount(U)
    light: Stock = reads_amount(U)
    immature: Stock = reads_amount(U)
    # Match 1/T unit encounter of other single heads. Assume a
    # two-T reversible pair residence and shared 2/T exit capacity.
    limit = parameter(2 / T, nonnegative=True)
    access = share(pair, capacity=limit * pair, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    complete = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=association * ttc29 * zmynd12,
                 per_cycle=[move(1, ttc29, pair), spend(1, zmynd12)])
    unbind = cycle(rate=release * pair, per_cycle=[move(1, pair, ttc29), form(1, zmynd12)])
    deliver = cycle(rate=complete * pair * dnah1 * light, publish_extent=True,
                    per_cycle=[move(1, pair, immature), spend(1, dnah1), spend(1, light)])


ttc29, zmynd12, pair, dnah1 = (
    cell.stock(cytosol, name, U) for name in (
        "available_ttc29", "available_zmynd12", "ttc29_zmynd12", "available_dnah1",
    )
)
parts: tuple[Component, ...] = (
    ArmDPartners(ttc29=ttc29, zmynd12=zmynd12, pair=pair, dnah1=dnah1, light=accessory, immature=pending),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ttc29, zmynd12, pair, dnah1)}
