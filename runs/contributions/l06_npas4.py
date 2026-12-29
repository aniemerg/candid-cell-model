"""Compare NPAS4 translation and AGO2 demand with and without
a cytosolic miR-224 pulse. Count one intact message, TNRC6C and AGO2
per repressed state. Only starts are gated, existing chains finish.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l06_mir132 as risc, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Npas4Target(risc.Mecp2Target):
    source = (
        "Reactome 99 R-HSA-9768788, PMID 24291638 supports targeting "
        "of NPAS4 via the 3' UTR. Assume a finite neuronal cohort, "
        "one effective AGO2:guide and TNRC6C per message and reversible "
        "exclusion of initiation. Borrow Mecp2Target 1 T unit-input "
        "capture and release, 0.25/T guide turnover. Keep translated "
        "protein stable during this short pulse."
    )


message, guide, loaded, bound, engaged, protein = (
    cell.stock(cytosol, name, U) for name in (
        "npas4_mrna", "mir224_guide", "ago2_mir224", "npas4_mir224_ago2_tnrc6c",
        "npas4_ribosomes", "new_npas4",
    )
)
route = Npas4Target(guide=guide, ago2=risc.ago.ago2, loaded=loaded, effector=risc.effector,
                    message=message, bound=bound)
translate = tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein).named("translate_npas4")
# The message is now templated by the REST-repressible NPAS4 element of
# l07_rest_npas4 and decayed beside it, so miR-224 capture and that decay
# both draw on the pool. Its one allocation policy belongs here, with its
# declaration and start.
parts: tuple[Component, ...] = (
    route, translate,
    Access(pool=loaded).named("mir224_access"),
    Access(pool=message).named("npas4_mrna_access"),
    # The ARNT2 pair of l04_npas4_bdnf and the BMAL1 pair of
    # l04_npas4_arntl both draw the translated protein, so its one
    # policy sits here with its declaration and start.
    Access(pool=protein).named("new_npas4_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, guide, loaded, bound, engaged, protein)}
