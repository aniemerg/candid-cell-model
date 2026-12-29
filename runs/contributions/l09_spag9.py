"""PMID 29146937, cultured mammalian cells. Model JIP4/SPAG9
recruitment by TMEM55B and subsequent dynein-dynactin transport.
Select endolysosomes also carrying ARL8-GTP to compare RUFY3 and
kinesin return. No requirement for direct JIP4-ARL8 binding. Count
one JIP4 and TMEM55B each in recruited and moving states. Retain
the conditional phosphatase activity without requiring PI5P for motion.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_rufy3 import (
    EndolysosomeLoading, InwardTransit, cargo, arrived, dynein, dynactin, atp_c, adp_c, phosphate_c,
)
from runs.contributions.l09_pip4p1 import active, EndosomalFourRemoval, bis, five
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class JipDock(InhibitorBinding):
    source = (
        "Assume 1 T recruitment at unit partner, 2 T residence before "
        "motor loading. Retain one adaptor set during motion. Reuse "
        "RUFY3 1 T transit and one ATP budget unit per displacement."
    )


jip, recruited, moving = (
    cell.stock(cytosol, name, U) for name in (
        "free_spag9_jip4", "tmem55b_jip4", "jip4_inward_endolysosome",
    )
)
parts: tuple[Component, ...] = (
    JipDock(inhibitor=jip, partner=active, bound=recruited),
    Access(pool=active).named("tmem55b_access"),
    Access(pool=jip).named("jip4_access"),
    Access(pool=cargo).named("peripheral_arl8_access"),
    EndolysosomeLoading(cargo=cargo, adaptor=recruited, motor=dynein,
                        scaffold=dynactin, occupied=moving).named("load_jip4"),
    InwardTransit(loaded=moving, arrived=arrived, adaptor=recruited, motor=dynein,
                  scaffold=dynactin, atp=atp_c, adp=adp_c, pi=phosphate_c).named("move_jip4"),
    *(EndosomalFourRemoval(enzyme=s, substrate=bis, product=five, pi=phosphate_c).named(label)
      for s, label in ((recruited, "jip4_docked_pi5p"), (moving, "jip4_moving_pi5p"))),
    synthesis(jip, 0 * U / T, source="Optional JIP4 pulse."),
    degradation(jip, 0.05 / T, source="Borrow RUFY3 20 T free lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (jip, recruited, moving)}
