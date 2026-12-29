"""Q8TDB8 PMID 28971850. Uptake evidence for dehydroascorbate
and 2-deoxyglucose. Use native glucose from RHEA:60376 as a
competing substrate by analogy, with no inferred native affinity.

Compare GSTO2 reduction, GSH use and GLUT10 delivery under equal
external DHA and differing glucose pulses. Conserve glucose and
DHA separately during exchange. Include reduced ascorbate and ER
DHA when following vitamin redistribution.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_clic1 import dha
from runs.contributions.l08_trarg1 import glucose, outside
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Glut14(Component):
    source = (
        "Borrow symmetric facilitation, equal volumes and 1/T turnover "
        "from GLUT10. Assume mutually exclusive access and common 1 U "
        "occupancy scale for both substrates."
    )
    carrier: Stock = reads_amount(U)
    go: Stock = reads_amount(U)
    gi: Stock = reads_amount(U)
    oxidized_out: Stock = reads_amount(U)
    oxidized_in: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _rate = turnover * carrier / (1 * U + go + gi + oxidized_out + oxidized_in)
    enter = flow(source=oxidized_out, target=oxidized_in, rate=_rate * oxidized_out, publish_total=True)
    leave = flow(source=oxidized_in, target=oxidized_out, rate=_rate * oxidized_in, publish_total=True)
    sugar_in = flow(source=go, target=gi, rate=_rate * go, publish_total=True)
    sugar_out = flow(source=gi, target=go, rate=_rate * gi, publish_total=True)


active = cell.stock(cytosol, "surface_glut14", U)
external = cell.stock(cytosol, "external_dehydroascorbate", U)
route = Glut14(carrier=active, go=outside, gi=glucose, oxidized_out=external, oxidized_in=dha)
parts: tuple[Component, ...] = (
    route,
    # External DHA has a second draw from surface GLUT1 in l09_glut1_dha. One policy, here.
    Access(pool=external).named("l09b_external_dehydroascorbate_access"),
    synthesis(active, 0 * U / T, source="Optional GLUT14-positive surface cohort."),
    degradation(active, 0.1 / T, source="Borrow GLUT10 illustrative 10 T residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U, external: 0 * U}
