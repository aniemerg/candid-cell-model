"""Compare JIP4 and RUFY3 delivery at fixed peripheral cargo and
variable JIP3. Count both recruited and traveling adaptor in ARF6-GTP
and JIP3 totals. Traveling also holds ARL8-GTP cargo, dynein and
dynactin. Existing inward transit uses one ATP equivalent per arrival.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l01_rufy3 as motor
from runs.contributions.l02_arap2 import active
from runs.contributions.l09_spag9 import JipDock
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ArfJipDock(JipDock):
    source = (
        "Q9UPT6 PMID 37909920 neuronal lysosome transport and "
        "single-molecule motility, ARF6-GTP promotes motor complex "
        "assembly. Select ARL8-positive cargo and permissive Rab10. "
        "Assume one ARF6 per competent JIP3 adaptor equivalent and "
        "retention until arrival. Use JIP4 capture and release "
        "1/(U T) and 0.5/T. No ARF6 hydrolysis in transit."
    )


free, recruited, moving = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_jip3", "arf6_gtp_jip3", "jip3_inward_endolysosome",
))
parts: tuple[Component, ...] = (
    ArfJipDock(inhibitor=free, partner=active, bound=recruited),
    Access(pool=free).named("jip3_access"),
    motor.EndolysosomeLoading(cargo=motor.cargo, adaptor=recruited, motor=motor.dynein,
                              scaffold=motor.dynactin, occupied=moving).named("load_jip3"),
    motor.InwardTransit(loaded=moving, arrived=motor.arrived, adaptor=recruited, motor=motor.dynein,
                        scaffold=motor.dynactin, atp=motor.atp_c, adp=motor.adp_c,
                        pi=motor.phosphate_c).named("move_jip3"),
    synthesis(free, 0 * U / T, source="Optional JIP3 pulse."),
    degradation(free, 0.05 / T, source="Borrow JIP4 20 T free lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
