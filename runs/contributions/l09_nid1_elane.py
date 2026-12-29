"""R-HSA-1592270. PMID 8223643 describes leukocyte elastase
activity on recombinant mouse nidogen, early flexible segment
cleavage and later G3 disruption. Transfer that order to human
NID1 as an assumption. Compare intact nidogen retained on laminin
511 or 111 and remaining elastase for fibrillin.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l12_laminin111 import nidogen
from runs.contributions.l09_fbn1_elane import active
from runs.contributions.l09_acan_mmp13 import AggrecanCollagenase
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NidogenProcessing(AggrecanCollagenase):
    source = (
        "Assume access to free nidogen, one cut per encounter and "
        "the fibrillin comparison rates 1/(U T) and 0.2/T. First "
        "separate G1 then disrupt G3. Count intact linker use only, "
        "leaving residual affinity of G2-G3 fragments unresolved."
    )


first, second, g1, pair, g2, g3 = states = tuple(
    cell.stock(cytosol, "external_elane_nid1_" + name, U) for name in
    ("held", "held_g2_g3", "g1", "g2_g3", "g2_remainder", "g3_fragments")
)
parts: tuple[Component, ...] = (
    NidogenProcessing(enzyme=active, substrate=nidogen, bound=first,
                      residual=pair, released=g1).named("nid1_linker_cut"),
    NidogenProcessing(enzyme=active, substrate=pair, bound=second,
                      residual=g2, released=g3).named("nid1_g3_disruption"),
)
# For initially intact substrate, G1 = pair + second + G2 and G2 = G3 sets.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
