"""AGO3 with the same guide holds the exactly matched message uncut.

Reactome R-HSA-426522 (release 99, cytosol): nonendonucleolytic
RISC, an Argonaute without cutting activity plus guide and a TNRC6
protein, binds exactly matching target RNAs. Meister et al. 2004
(Mol Cell 15:185, PMID 15260970) and Liu et al. 2004 (Science
305:1437, PMID 15284456): among human Argonautes only AGO2 cuts,
though all bind guides. Liu et al. 2005 (Nat Cell Biol 7:1261, PMID
16284623): GW182 is needed for miRNA function. Maroney et al. 2006
(Nat Struct Mol Biol 13:1102, PMID 17128271) and Meister et al.
2005 (Curr Biol 15:2149, PMID 16289642) are cited by the event.
Titles only. No affinity, rate or occupancy is taken.

Already present. Free AGO3 is an optional paralog pool that so far
loads miR-200c against CDH11 (l05_ago3). miR-196, HOXB8 message and
the AGO2 cut are in l04_risc_slicing. TNRC6C is the shared GW182
partner (l06_mir132).

Model. AGO3 loads miR-196 with the AGO2 loading and guide-loss
values. Loaded AGO3 with one TNRC6C captures one HOXB8 message and
releases it intact. The held message is not cut.

What limits. The guide is the contested partner once AGO3 is
present: each miR-196 taken by AGO3 is one not loaded on AGO2, so
the catalytic cut loses guide to a one-to-one hold. A message held
by AGO3 is shielded from the AGO2 cut and from basal decay for its
stay, so XRN1 and exosome see fewer pieces. TNRC6C is drawn from
the other holding routes. Count one guide, one AGO3 and one TNRC6C
per held message, and the held message in the HOXB8 total.

Assumed. Equal loading and capture by AGO3 and AGO2. AGO1 and AGO4
have no stock and are unknown, not zero. Deadenylation of the held
message is not added here. AGO3 defaults to zero, so the route is
silent until it is supplied. No tested behavior is claimed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_risc_slicing as cut, l06_mir132 as risc
from runs.contributions.l05_ago3 import active as ago3
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class UncutHold(risc.Mecp2Target):
    source = (
        "R-HSA-426522, PMID 15260970. Borrow the l06_mir132 steps for "
        "AGO3: the l05_ago2 loading and 0.25/T guide loss, 1/(U² T) "
        "capture with TNRC6C and 1/T release. No cut follows."
    )


loaded, held = states = tuple(cell.stock(cytosol, key, U) for key in (
    "ago3_mir196", "hoxb8_mir196_ago3_tnrc6c",
))
parts: tuple[Component, ...] = (
    UncutHold(guide=cut.guide, ago2=ago3, loaded=loaded, effector=risc.effector,
              message=cut.message, bound=held).named("l04_hoxb8_mir196_ago3_hold"),
    # Guide loss and capture both draw loaded AGO3. Free AGO3 has its
    # policy inside l05_ago3, the guide and message in l04_risc_slicing
    # and TNRC6C in l06_mir34bc. Only release draws the held message.
    Access(pool=loaded).named("l04_ago3_mir196_loaded_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
