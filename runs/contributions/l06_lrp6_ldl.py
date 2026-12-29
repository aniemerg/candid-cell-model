"""O75581. Compare DKK1 and Frizzled capture at matched native
LDL, varying recycled surface LDLR. Count one particle per loaded
complex until acid release, then follow delivered cargo and LDLR
through the existing lysosome and Commander routes. LRP6 returns
independently. No additional surface supply or direct lipid release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l02_dkk1 import receptor, pit
from runs.contributions.l02_galnt11 import ldl, delivered
from runs.contributions.l08_ldlr import surface, internal
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LipoproteinEntry(Component):
    source = (
        "PMID 22128165 wild-type LRP6, LDLR and clathrin association "
        "and uptake in CHO cells. Transfer LDLR-dependent arm only. "
        "Assume one available LRP6 and LDLR per particle, rapid "
        "adaptor recruitment with ARH nonlimiting. Borrow l11_tmem97 "
        "unit encounter and 2 T dissociation time. Assume 1/T entry "
        "at unit pit capacity and 2 T LRP6 recycling. Exclude Wnt "
        "capture during occupancy as a limiting spatial assumption."
    )
    coreceptor: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    pits: Stock = reads_amount(U)
    returning: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    recruitment = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    uptake = parameter(1 / (U * T), nonnegative=True)
    recycling = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=recruitment * coreceptor * receptor * particle,
                 per_cycle=[move(1, coreceptor, loaded), spend(1, receptor), spend(1, particle)])
    leave = cycle(rate=escape * loaded,
                  per_cycle=[move(1, loaded, coreceptor), form(1, receptor), form(1, particle)])
    enter = cycle(rate=uptake * loaded * pits,
                  per_cycle=[move(1, loaded, returning), form(1, internal), form(1, delivered)],
                  publish_extent=True)
    recycle = flow(source=returning, target=coreceptor, rate=recycling * returning)


loaded = cell.stock(cytosol, "surface_lrp6_ldlr_ldl", U)
returning = cell.stock(cytosol, "ldl_recycling_lrp6", U)
parts: tuple[Component, ...] = (
    LipoproteinEntry(coreceptor=receptor, receptor=surface, particle=ldl, loaded=loaded,
                     pits=pit, returning=returning, internal=internal, delivered=delivered),
    Access(pool=loaded).named("lrp6_ldlr_ldl_access"),
    Access(pool=receptor).named("free_surface_lrp6_access"),
)
start: dict[Stock, Quantity] = {loaded: 0 * U, returning: 0 * U}
