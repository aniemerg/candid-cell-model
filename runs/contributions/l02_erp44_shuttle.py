"""PMID 17805346, PMC7973864. ERGIC-53 promotes anterograde
ERp44 movement. Use cargo-independent ERp44 cycling as a limiting
case, distinct from lectin recognition of client glycans. Assume
release in ERGIC, then rapid recognition of accessible RDEL by
buffered retrieval receptors in cis-Golgi. The lectin itself
returns separately through l02_lman1.

Compare procathepsin Z export and ITPR1 inhibition with varying
LMAN1 and COPI supply. Count one ERp44 in every state, plus the
existing free and ITPR1-bound pools. Bound through arrived retain
one LMAN1 unit each. Use existing free allocations for both.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_erp44 import free
from runs.contributions.l02_lman_ctsc import ProcathepsinTransport, active, empty, forward
from runs.contributions.l11_arf1 import active as arf
from runs.contributions import l11_copi as back
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ErpFortyFourExport(ProcathepsinTransport):
    source = (
        "Assume 1/(U T) encounter, 1 T residence and 0.8/T onward "
        "transit as for CTSC. Use RAP retrieval rate 0.5/(U² T)."
    )


bound, loaded, outbound, arrived, released, golgi, coated, inbound = states = tuple(
    cell.stock(cytosol, label + "_erp44", U)
    for label in ("er_lman1", "copii_lman1", "outbound_lman1", "ergic_lman1",
                  "ergic", "cis_golgi", "copi", "inbound")
)
parts: tuple[Component, ...] = (
    ErpFortyFourExport(lectin=active, client=free, held=bound, arrived=arrived,
                      empty=empty, released=released, golgi=golgi),
    forward.Budding(cargo=bound, capacity=forward.free, loaded=loaded,
                    outbound=outbound, arrived=arrived).named("erp44_forward"),
    back.CopiRetrieval(arf=arf, donor=golgi, free=back.free, coated=coated, inbound=inbound,
                       destination=free, recognition=0.5 / (U * U * T)).named("erp44_retrieval"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
