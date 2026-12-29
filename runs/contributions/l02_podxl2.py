"""Q9NZ53. How often does membrane endoglycan exit before sulfation?

PMID 20507883 compared human endoglycan model peptides carrying
one or two sulfotyrosines with a core-2 glycan. Use a membrane
cohort with two potential sites. Assume compatible O-glycosylation
during transit and TPST2 access to its luminal domain as a trial
isoform. Pool singly modified isomers. Keep all three products
surface-resident over the pulse with no inferred adhesive activity.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_gal3st1 import Sulfation, tpst2, paps, pap
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndoglycanSulfation(Sulfation):
    source = "Use the TPST2 low-load coefficient per available site. Ignore order and cooperativity."


class EndoglycanExport(SurfaceDelivery):
    source = "Assume the same 2 T surface delivery delay for all sulfate counts."


er, loaded, outbound = stages = tuple(cell.stock(cytosol, name, U) for name in (
    "er_podxl2", "copii_podxl2", "outbound_podxl2",
))
golgi = tuple(cell.stock(cytosol, f"golgi_podxl2_{i}_sulfates", U) for i in range(3))
surface = tuple(cell.stock(cytosol, f"surface_podxl2_{i}_sulfates", U) for i in range(3))
parts: tuple[Component, ...] = (
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi[0]).named("podxl2_exit"),
    *(Access(pool=golgi[i]).named(f"podxl2_access_{i}") for i in range(2)),
    *(EndoglycanSulfation(active=tpst2, donor=paps, spent=pap, acceptor=golgi[i], product=golgi[i+1],
                          activity=(2-i) / (U * U * T)).named(f"podxl2_sulfate_{i+1}") for i in range(2)),
    *(EndoglycanExport(arrived=golgi[i], exposed=surface[i]).named(f"podxl2_deliver_{i}")
      for i in range(3)),
)
# Compare sulfatide formation at equal PAPS across ER PODXL2 inputs.
# Each chain occupies one state, loaded reserves a coat, and i times
# each Golgi or surface state counts transferred sulfate and PAP made.
start: dict[Stock, Quantity] = {s: 0 * U for s in (*stages, *golgi, *surface)}
