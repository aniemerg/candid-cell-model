"""P36021 RHEA:71811. PMID 16887882 human MCT8 uptake and
deiodination in transfected cells. Endotext NBK285565 for bidirectional
thyroid hormone transport. Follow T3 and T4 only. Treat reverse T3 as
a distinct, nontransported product during this comparison.

Vary external T4 at fixed T3. Competition can reduce direct T3 entry
while DIO1 can supply T3 from imported T4. Follow nuclear THRA capture
via the existing cytosolic T3 delivery step. Count iodine atoms in
both baths, cytosolic and nuclear hormone, bound T3, T2 and free iodide.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_dio3 import t4
from runs.contributions.l08_thyroxine import outside as external4
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_dio1 import product as t3
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ThyroidTransport(Component):
    source = (
        "Assume equal accessible volumes, symmetric facilitated transport "
        "and common 1 U occupancy scales for free hormone. Assume one "
        "translocation per T at saturation on DIO1 delivery timescale."
    )
    carrier: Stock = reads_amount(U)
    t3_in: Stock = reads_amount(U)
    t3_out: Stock = reads_amount(U)
    t4_in: Stock = reads_amount(U)
    t4_out: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _rate = turnover * carrier / (1 * U + t3_in + t3_out + t4_in + t4_out)
    take3 = flow(source=t3_out, target=t3_in, rate=_rate * t3_out, publish_total=True)
    give3 = flow(source=t3_in, target=t3_out, rate=_rate * t3_in, publish_total=True)
    take4 = flow(source=t4_out, target=t4_in, rate=_rate * t4_out, publish_total=True)
    give4 = flow(source=t4_in, target=t4_out, rate=_rate * t4_in, publish_total=True)


active = cell.stock(cytosol, "surface_mct8", U)
external3 = cell.stock(cytosol, "external_free_t3", U)

route = ThyroidTransport(carrier=active, t3_in=t3, t3_out=external3, t4_in=t4, t4_out=external4)
parts: tuple[Component, ...] = (
    route, Access(pool=external4).named("external_free_t4_access"),
    Access(pool=t3).named("cytosolic_t3_access"),
    synthesis(active, 0.1 * U / T, source="Assume surface delivery sustaining 1 U."),
    degradation(active, 0.1 / T, source="Borrow MCT1 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, external3: 0 * U}
