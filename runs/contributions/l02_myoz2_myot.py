"""UPB-Q9NPC6-Q9UBF9. Myotilin and calsarcin-1 hold each other, so
each leaves the Z-disc route the other serves.

PMID 16076904 (Gontier et al. 2005, J Cell Sci; transfection,
biochemical and yeast two-hybrid assays): myotilin interacts with the
C-terminal region of FATZ-1, and also with the other calsarcin member
FATZ-2, which is calsarcin-1 or myozenin-2 (MYOZ2); truncating either
end of myotilin abrogates binding. Both proteins bind the Ig 19-24
region of filamin C and also filamin A and B. PMID 11114196 is the
calcineurin work l01_myoz2 uses and PMID 11842093 is the calsarcin-3
survey of Z-disc partners.

Coded here: one free myotilin of l01_myot and one mobile calsarcin-1
of l01_myoz2 form a 1:1 complex. A held myotilin is not available for
the open alpha-actinin dimer or the mature actin footprint, and a
held calsarcin-1 is not available for telethonin docking or
calcineurin recruitment, so either protein's supply lowers the
other's route. Both pools already carry their allocation policies
with their owners.

Not coded: the shared filamin binding the same paper reports. This
cell gives MYOZ1 the filamin C contact in l01_myoz1_flnc and gives
myotilin and MYOZ2 none, so competition for filamin cannot be shown
without adding contacts the modules deliberately keep separate; it
is unknown here, not absent. No affinity or rate is given anywhere,
so the encounter and residence are the borrowed values. These are
striated-muscle Z-disc proteins, conditional pulses in this cell as
their owners set them, so nothing happens without both.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_myot import free as myotilin
from runs.contributions.l01_myoz2 import free as calsarcin
from runs.contributions.l01_ska2 import SkaPairing
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ZDiscPairing(SkaPairing):
    source = (
        "PMID 16076904 myotilin binding the calsarcin C-terminal "
        "region. Assume one of each per complex, 1/(U T) encounter "
        "and 2 T residence, the l01_ska2 values both owners borrow "
        "for their own Z-disc contacts. No affinity reported."
    )


held = cell.stock(cytosol, "myotilin_myoz2", U)
parts: tuple[Component, ...] = (
    ZDiscPairing(first=myotilin, second=calsarcin, pair=held).named("l02_myoz2_myot_pairing"),
)
# Held counts one myotilin and one calsarcin-1. Vary either at matched
# alpha-actinin, telethonin and calcineurin and compare both routes.
start: dict[Stock, Quantity] = {held: 0 * U}
