"""R-HSA-3791155. LAMA3:LAMB3:LAMC2 denotes laminin-332 despite
the event label. PMID 15525652 demonstrates processing by MMP14
on intact human laminin-5 in vitro. Use that enzyme. Compare intact
trimer access to collagen VII with and without surface proteolysis.
Exclude occupied trimers and leave processed-trimer affinity unknown.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_laminin332 import secreted
from runs.contributions.l02_mmp14 import monomer
from runs.contributions.l09_acan_mmp13 import AggrecanCollagenase
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GammaTwoProcessing(AggrecanCollagenase):
    source = (
        "Assume sequential cuts via gamma2 prime to gamma2x, with "
        "one MMP14 monomer released at each stage. Borrow surface "
        "capture 1/(U T) and cleavage 0.2/T. Pool DIII variants. "
        "Keep alpha3 and beta3 with the C-terminal remnant."
    )


first, second, prime, final, tip, diii = states = tuple(
    cell.stock(cytosol, "laminin332_mmp14_" + name, U) for name in
    ("held_intact", "held_prime", "gamma2_prime", "gamma2x", "amino_fragment", "diii")
)
parts: tuple[Component, ...] = (
    GammaTwoProcessing(enzyme=monomer, substrate=secreted, bound=first, residual=prime,
                       released=tip).named("lamc2_first_cut"),
    GammaTwoProcessing(enzyme=monomer, substrate=prime, bound=second, residual=final,
                       released=diii).named("lamc2_diii_release"),
)
# Add first, second, prime and final to trimer counts. With intact
# input alone, tip equals prime + second + final, DIII equals final.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
