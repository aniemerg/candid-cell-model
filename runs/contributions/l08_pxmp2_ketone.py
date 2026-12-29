"""Human-GEM MAR00056 Q9NR77. PMID 19352492 supports a
small-solute pore in mouse peroxisomes. Use the model assignment
of acetoacetate to human PXMP2 as a hypothesis. No inference of
a measured selectivity, matrix ketogenesis or peroxisomal source.

At matched cytosolic HMGCLL1 output compare free CoA and AACS
ligation as the peroxisomal reservoir fills. Reversal can return
temporarily partitioned ketone when cytosolic trapping continues.
Count both free pools plus net acetoacetyl-CoA formation.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l07_aacs import acetoacetate
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l08_pxmp2 import peroxisome, pore
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class KetonePore(Component):
    source = (
        "Borrow the glycine PXMP2 coefficient without its residual "
        "diffusion term. Assume independent dilute permeation at "
        "zero potential with equal reference volumes."
    )
    channel: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    permeability = parameter(0.25 / (U * T), nonnegative=True)
    _rate = permeability * channel
    inward = flow(source=cyt, target=local, rate=_rate * downhill.of(cyt, local), publish_total=True)
    outward = flow(source=local, target=cyt, rate=_rate * downhill.of(local, cyt), publish_total=True)


local = cell.stock(peroxisome, "acetoacetate", U)
route = KetonePore(channel=pore, local=local, cyt=acetoacetate)
parts: tuple[Component, ...] = (route, Access(pool=acetoacetate).named("cytosolic_acetoacetate_access"))
start: dict[Stock, Quantity] = {local: 0 * U}
