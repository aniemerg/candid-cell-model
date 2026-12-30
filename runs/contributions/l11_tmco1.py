"""Compare SERCA2b reuptake and CLCC1 response at fixed initial ER load.

Include four TMCO1 chains per pore and count calcium across ER and
cytosol. Loading controls association without binding a counted ion.
Use only the optional noncardiac ER cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l11_tmem64 import stored
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LoadDependentRelease(Component):
    source = (
        "Q9UM00 RHEA:29671 PMID 27212239 load-dependent oligomerization "
        "and channel model. Exclude translocon-associated protein. "
        "Assume prelocalized monomers, effective first-order chain "
        "recruitment and complementary dissociation around an illustrative "
        "1 U lumenal midpoint. At saturated load use 1/T assembly, "
        "matching chain supply to BK assembly scale. Set 1/T passage "
        "per pore unit with sustained outward driving force. Share "
        "unassembled chains with turnover above two pools/T."
    )
    free: Stock = reads_amount(U)
    pore: Stock = reads_amount(U)
    er: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    half = parameter(1 * U, within=(0.001, 1000))
    assembly = parameter(1 / T, nonnegative=True)
    separation = parameter(1 / T, nonnegative=True)
    permeability = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=assembly * free * er / (half + er) / 4,
                     per_cycle=[spend(4, free), form(1, pore)])
    separate = cycle(rate=separation * pore * half / (half + er),
                     per_cycle=[spend(1, pore), form(4, free)])
    release = flow(source=er, target=cyt, rate=permeability * pore * er, publish_total=True)


free = cell.stock(cytosol, "er_free_tmco1", U)
pore = cell.stock(cytosol, "er_tmco1_tetramer", U)
route = LoadDependentRelease(free=free, pore=pore, er=stored, cyt=calcium)
supply = synthesis(free, 0 * U / T, source="Optional load-sensitive pool.")
loss = degradation(free, 0.02 / T, source="Borrow SERCA2b 50 T mean residence for free chains.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {free: 0 * U, pore: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_tmco1 = measured_lifetime("TMCO1", free)
parts = life_tmco1.renew(parts)
start.update(life_tmco1.start)
