"""MAR04547 is catalyzed by l05_asmt. PMID 41958238 motivates
rapid reversible exchange. Assume equal effective bath and cell
volumes and a 0.5 T exchange time per direction. PMID 11867612
localizes MT1 in human retina. Supply surface MT1 only for a
responsive cell. Combined synthesis and sensing is a conditional
coexpression scenario, not a claim of pineal autoregulation.
Count melatonin inside, outside and bound. Only occupied MT1
can exchange GTP for GDP on the shared Gi reporter.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import flow
from runs.contributions.l05_asmt import melatonin
from runs.contributions.l01_galr3 import GalR3Exchange, active, resting, gtp, gdp
from runs.contributions.l09_turnover import Access


class MT1Exchange(GalR3Exchange):
    source = (
        "MTNR1A P48039. Assume a closed surface cohort and use Gi2 "
        "as a Gi family representative. Borrow GALR3 effective 1 U "
        "half occupancy and 1 T dwell with no affinity conversion."
    )


class MelatoninPassage(Component):
    source = __doc__
    outside: Stock = reads_amount(U)
    melatonin: Stock = reads_amount(U)
    permeability = parameter(2 / T, nonnegative=True)
    secrete = flow(source=melatonin, target=outside, rate=permeability * melatonin,
                   publish_total=True)
    enter = flow(source=outside, target=melatonin, rate=permeability * outside)


outside = cell.stock(cytosol, "outside_melatonin", U)
receptor = cell.stock(cytosol, "surface_mtnr1a", U)
held = cell.stock(cytosol, "melatonin_mt1", U)
reaction = MelatoninPassage(
    outside=outside,
    melatonin=melatonin,
)
parts: tuple[Component, ...] = (
    reaction,
    Access(pool=outside).named("outside_melatonin_access"),
    MT1Exchange(ligand=outside, receptor=receptor, complex_=held,
                  inactive=resting, switched=active, donor=gtp, displaced=gdp).named("mt1_gi2"),
)
start: dict[Stock, Quantity] = {
    outside: 0 * U,
    receptor: 0 * U,
    held: 0 * U,
}
