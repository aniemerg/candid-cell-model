"""P34059. PMC3472114 reports human GALNS action on terminal
galactose 6-sulfate and cites a keratan Km of 0.05 mM. No known
lysosomal volume or U to mM conversion. Use a disulfated terminal
Gal6S-GlcNAc6S unit on a short chain. The first sulfate leaves
here, the second after GLB1 cleavage through l02_glb1_keratan.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_glb1_keratan import chain
from runs.contributions.l09_acan_mmp13 import AggrecanCollagenase
from runs.contributions.l09_galns import dimer, galns, lysosome, sulfate
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class GalactoseDesulfation(AggrecanCollagenase):
    source = (
        "Committed 1/(U T) capture matches dilute chondroitin removal. "
        "Assume 1 T occupancy like lysosomal GLB1 and one hydrolysis "
        "per galactose terminus. Water buffered, acidic pH permissive."
    )


substrate = cell.stock(lysosome, "keratan_gal6s_glcnac6s_ends", U)
held = cell.stock(lysosome, "galns_keratan_gal6s_glcnac6s", U)
# The enzyme captured here is the dimer: when R-HSA-1630304 was wired,
# l09_galns resolved the homodimer that event names as the catalyst and moved
# the chondroitin desulfation onto it, so the keratan route follows. The policy
# below stays on the free chain, which pairing and its own loss still draw on;
# the dimer's own policy is with its stock in l09_galns.
parts: tuple[Component, ...] = (
    Access(pool=galns).named("galns_free_access"),
    GalactoseDesulfation(enzyme=dimer, substrate=substrate, bound=held,
                         residual=chain, released=sulfate, finish=1 / T),
)
# Compare free GalNAc supply with equal chondroitin and changing
# keratan load. Each held chain retains both sulfates and one GALNS.
start: dict[Stock, Quantity] = {substrate: 0 * U, held: 0 * U}
