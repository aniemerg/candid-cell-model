"""R-HSA-1614460. Select canonical collagen VI in the ER lumen.

PMIDs 6307276, 3938630 and 7768905 support intracellular
monomer-dimer-tetramer assembly followed by tetramer secretion.
Supply equal or limiting amounts of processed alpha1, alpha2 and
alpha3 chains. Each monomer holds one of each. No simultaneous need
for alpha5 or alpha6. Disulfide stabilization implicit in productive
association with buffered oxidative capacity. Do not assign a
particular oxidoreductase or disulfide count.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CollagenSixAssembly(Component):
    source = (
        "Assume effective chain association in 1 T at unit inputs "
        "including triple helix formation. Count antiparallel dimer "
        "and lateral tetramer formation as irreversible pair encounters "
        "with symmetry factor 1/2 and matched unit pool lifetimes. "
        "Borrow type I 2 T Golgi transit and one effective transport "
        "slot per exported tetramer, without assuming vesicle dimensions."
    )
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    tetramer: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    associate = parameter(1 / (U * U * T), nonnegative=True)
    pair = parameter(1 / (U * T), nonnegative=True)
    lateral = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    fold = cycle(rate=associate * one * two * three,
                 per_cycle=[spend(1, one), spend(1, two), spend(1, three), form(1, monomer)])
    align = cycle(rate=pair * monomer * monomer / 2,
                  per_cycle=[spend(2, monomer), form(1, dimer)], publish_extent=True)
    assemble = cycle(rate=lateral * dimer * dimer / 2,
                     per_cycle=[spend(2, dimer), form(1, tetramer)], publish_extent=True)
    deliver = flow(source=golgi, target=external, rate=transit * golgi, publish_total=True)


one, two, three, monomer, dimer, tetramer, loaded, outbound, golgi, secreted = stages = tuple(
    cell.stock(cytosol, "collagen_vi_" + label, U)
    for label in ("er_alpha1", "er_alpha2", "er_alpha3", "er_monomer", "er_dimer",
                  "er_tetramer", "loaded", "outbound", "golgi", "secreted_tetramer")
)
route = CollagenSixAssembly(one=one, two=two, three=three, monomer=monomer,
                            dimer=dimer, tetramer=tetramer, golgi=golgi, external=secreted)
export = Budding(cargo=tetramer, capacity=free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("collagen_vi_export")
# Alpha3 here and alpha5 in l02_col6a5 both draw on alpha1 and alpha2.
parts: tuple[Component, ...] = (
    route, export,
    Access(pool=one).named("collagen_vi_alpha1_access"),
    Access(pool=two).named("collagen_vi_alpha2_access"),
)
# At fixed alpha1 and alpha2 vary alpha3 and compare type I COPII use.
# Each chain total = free + monomer + 2 dimer + 4 times all tetramer
# states. Only loaded holds a transport slot.
start: dict[Stock, Quantity] = {s: 0 * U for s in stages}
