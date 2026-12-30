"""Conditional external oleoyl-LPA and dioleoyl-PA pulse.

Compare LPAR6 occupancy and DGKA phosphorylation with PLPP2 absent.
Each backbone remains in its acyl class through hydrolysis. Both
hydrolyses release one outside phosphate. Only neutral DAG is passed
inward, leaving charged PA distinct from the inner DGKA product.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l05_bdkrb2 import dag
from runs.contributions.l06_plpp3 import phosphate
from runs.contributions.l09_lpar6 import lpa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class OuterPhosphatase(Component):
    source = (
        "O43688 RHEA:43244. PMID 9607309 human PAP-2c substrate assays "
        "report apparent Km 150 and 340 micromolar for PA and LPA. "
        "Take only the ratio with equal accessible volumes, 1 U PA "
        "midpoint and equal assumed 1/T turnover per active site. "
        "Assume an outward-facing cohort, competing substrates, buffered "
        "water, and an oleoyl tracer for the LPAR6 ligand. Neutral DAG "
        "flip-flop approximated as net inward transfer over 1 T under "
        "initial inward gradient. Cap LPA access at two unit demands."
    )
    enzyme: Stock = reads_amount(U)
    pa: Stock = reads_amount(U)
    lpa: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    passage = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(lpa, capacity=ceiling * lpa, grant=proportional)
    _effective = (150 / 340) * lpa
    _rate = turnover * enzyme / (pa + _effective + 1 * U)
    remove_pa = cycle(rate=_rate * pa,
                      per_cycle=[move(1, pa, outer), form(1, pi)], publish_extent=True)
    remove_lpa = cycle(rate=_rate * _effective,
                       per_cycle=[move(1, lpa, mono), form(1, pi)], publish_extent=True)
    absorb = flow(source=outer, target=inner, rate=passage * outer, publish_total=True)


enzyme = cell.stock(cytosol, "surface_plpp2", U)
pa = cell.stock(cytosol, "outside_dioleoyl_pa", U)
outer = cell.stock(cytosol, "outside_dioleoyl_dag", U)
mono = cell.stock(cytosol, "outside_monooleoylglycerol", U)
route = OuterPhosphatase(enzyme=enzyme, pa=pa, lpa=lpa, mono=mono,
                         outer=outer, inner=dag, pi=phosphate)
supply = synthesis(enzyme, 0 * U / T, source="Optional outward PLPP2 pulse.")
loss = degradation(enzyme, 0.05 / T, source="Borrow PLPP3 20 T surface lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 0 * U, pa: 0 * U, outer: 0 * U, mono: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=enzyme).named("bl_l11_plpp2_enzyme_access"),
)
# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=pa).named("bl_l11_plpp2_pa_access"),
)
