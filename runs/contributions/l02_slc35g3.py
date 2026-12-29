"""Q8N808 by similarity, RHEA:72695. Restrict this additional Golgi
carrier to a supplied testis cohort. One cytosolic UDP-GlcNAc enters
per returning UMP, drawing from ER precursor supply and feeding Golgi
branching including MGAT4B where expressed. Reuse D4 UMP allocation.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_slc35d2 import GlcNAcExchange, donor, counter, lumen, ump
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.protein_turnover import degradation, synthesis


class TestisGlcNAcExchange(GlcNAcExchange):
    source = (
        "Q8N808 RHEA:72695. Borrow the D2 equation and illustrative "
        "0.8 U donor half-point (D2 in yeast, PMID 15082721, 8 micromolar "
        "at assumed 10 micromolar/U). No measured G3 affinity implied. "
        "Assume low counterion and 1/T turnover at 1 U UMP and saturating donor."
    )


active = golgi_stock("active_slc35g3")
route = TestisGlcNAcExchange(carrier=active, donor=donor, counter=counter, lumen=lumen, returned=ump)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Testis-specific addition absent from basal delivery."),
    degradation(active, 0.1 / T, source="Borrow D2 model residence of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
