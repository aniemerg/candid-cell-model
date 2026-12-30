"""O43670, PMIDs 24462186 and 24462187 support BuGZ-dependent
BUB3 stabilization and kinetochore loading. Consider a mitotic cohort
at accessible MELT sites as in l10_ttk. Add free BUB3 and preprimed
BUB1 instead of the corresponding primed complex pulse. With delayed
BUB1, compare protected BUB3 and subsequent MAD1 template production.
One BUB3 in each bound form including TTK products. Resolve no
interchange with the preassembled BUBR1:BUB3 cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_ttk import primed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class BubProtection(Component):
    source = (
        "Assume alternative 1:1 occupancy and spontaneous release "
        "before BUB1 capture. Match 1/T unit-input TTK marking for "
        "both binding rates and assign two T mean protected residence. "
        "Treat BUB1 recruitment as committed over this pulse."
    )
    free: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    use = share(free, capacity=limit * free, grant=proportional)
    access = share(factor, capacity=limit * factor, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    shield = cycle(rate=bind * factor * free,
                   per_cycle=[spend(1, factor), move(1, free, protected)])
    release = cycle(rate=off * protected,
                    per_cycle=[form(1, factor), move(1, protected, free)])
    recruit = cycle(rate=bind * acceptor * free,
                    per_cycle=[spend(1, acceptor), move(1, free, ready)], publish_extent=True)


free, factor, protected, acceptor = states = tuple(
    cell.stock(cytosol, name, U) for name in
    ("free_bub3", "mitotic_znf207", "znf207_bub3", "free_bub1_ps459")
)
parts: tuple[Component, ...] = (
    BubProtection(free=free, factor=factor, protected=protected, acceptor=acceptor, ready=primed),
    synthesis(factor, 0 * U / T, source="Conditional mitotic BuGZ supply."),
    degradation(factor, 0.05 / T, source="Assumed 20 T lifetime. Hepatocyte hours do not calibrate mitotic T."),
    synthesis(free, 0 * U / T, source="Optional pulse of newly available BUB3."),
    degradation(free, 0.5 / T, source="Illustrative two T unprotected lifetime, no loss in complexes."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_bub3 = measured_lifetime("BUB3", free)
parts = life_bub3.renew(parts)
start.update(life_bub3.start)


life_znf207 = measured_lifetime("ZNF207", factor)
parts = life_znf207.renew(parts)
start.update(life_znf207.start)
