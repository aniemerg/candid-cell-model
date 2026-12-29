"""Q14542 RHEA:75375. Human ENT2 in PK15 cells, PMID 10722669.
Inosine Km 50 micromolar = 0.05 U using ADA2's assumed 1 mM/U bath.
Compare PNP phosphorolysis after a small extracellular inosine pulse
with versus without ENT2 alongside ENT1. Each transfer conserves the
sum of inside and outside inosine. Reverse the pulse to see competition
with PNP for cytosolic inosine.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l09_ada2 import inside, outside
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Ent2(Component):
    source = (
        "Assume equal volumes, symmetric saturation, no competing substrates. "
        "Choose 0.05/T so 1 U ENT2 matches the dilute 1/T ENT1 hazard, "
        "filling remaining bath access at unit carriers. Inside access "
        "also includes PNP. Allocation can skew net exchange under demand."
    )
    carrier: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    km = parameter(0.05 * U, within=(0.001, 1000))
    turnover = parameter(0.05 / T, nonnegative=True)
    hazard = turnover * carrier / (km + bath + cyt)
    enter = flow(source=bath, target=cyt, rate=hazard * bath, publish_total=True)
    leave = flow(source=cyt, target=bath, rate=hazard * cyt, publish_total=True)


carrier = cell.stock(cytosol, "surface_ent2", U)
transport = Ent2(carrier=carrier, bath=outside, cyt=inside)
supply = synthesis(carrier, 0 * U / T, source="Optional pulse independent of ENT1.")
loss = degradation(carrier, 0.05 / T, source="Borrow ENT1 lifetime of 20 T.")
parts: tuple[Component, ...] = (
    transport, supply, loss, Access(pool=outside).named("external_inosine_access"),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}
