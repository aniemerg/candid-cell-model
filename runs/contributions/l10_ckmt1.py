"""Connect the cytosolic creatine buffer to mitochondrial intermembrane CK.

R03 P12532 GO:0004111 TAS 166616 and GO:0005743 TAS 166639. Count
CKMT1A and CKMT1B as one pool of mature P12532 activity in membrane-bound
octamers (human ubiquitous mitochondrial CK structure PMID 10737943).
Use matrix labels for the inner membrane's outward-facing surface only.
Assume nucleotides equilibrate rapidly via the outer membrane, as in
l10_exchange. No direct access to matrix ATP or preferential channeling.

Borrow finite creatine and phosphocreatine transit from the VDAC shuttle
model discussed in PMCID PMC3515832 (human skeletal muscle, different
isoform context). Assume no appreciable pore depletion. The reversible
kinetic law and apparent equilibrium ratio are borrowed from l10_creatine.
Compare cytosolic phosphocreatine with the same CKB and creatine pulse.
Add both membrane-adjacent pools when counting total creatine equivalents.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share,
)
from runs.contributions.l10_creatine import CreatineBuffer, creatine, phosphocreatine
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CreatineTransit(Component):
    source = (
        "Assume intermembrane accessible volume one tenth of bulk and "
        "passive exchange. Match outward rate 2/T to a short 0.5 T residence. "
        "Use a 4/T ceiling to share local substrate with kinase."
    )
    bulk: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    fraction = parameter(0.1, nonnegative=True)
    permeability = parameter(2 / T, nonnegative=True)
    ceiling = parameter(4 / T, nonnegative=True)
    allocation = share(local, capacity=ceiling * local, grant=proportional)
    inward = flow(source=bulk, target=local, rate=permeability * fraction * bulk)
    outward = flow(source=local, target=bulk, rate=permeability * local, publish_total=True)


class PhosphocreatineAccess(Component):
    source = "Assume shared cytosolic turnover capacity as for the local phosphocreatine pool."
    bulk: Stock = reads_amount(U)
    ceiling = parameter(4 / T, nonnegative=True)
    allocation = share(bulk, capacity=ceiling * bulk, grant=proportional)


active = cell.stock(matrix, "ims_active_ckmt1", U)
free = cell.stock(matrix, "ims_creatine", U)
charged = cell.stock(matrix, "ims_phosphocreatine", U)
carrier = CreatineTransit(bulk=creatine, local=free).named("ims_creatine_exchange")
shuttle = CreatineTransit(bulk=phosphocreatine, local=charged).named("ims_phosphocreatine_exchange")
kinase = CreatineBuffer(
    enzyme=active, free=free, charged=charged, atp=atp_c, adp=adp_c,
).named("ckmt1")
supply = synthesis(active, 0.05 * U / T, source="Assume balanced import, assembly and binding.")
loss = degradation(active, 0.05 / T, source="Borrow synthetic 20 T mean lifetime from CKB.")
parts: tuple[Component, ...] = (
    carrier, shuttle, PhosphocreatineAccess(bulk=phosphocreatine), kinase, supply, loss,
)
# Track only arrivals from the l10_creatine pulse.
start: dict[Stock, Quantity] = {active: 1 * U, free: 0 * U, charged: 0 * U}
