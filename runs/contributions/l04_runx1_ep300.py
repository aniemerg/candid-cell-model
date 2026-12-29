"""RUNX1 and EP300 hold each other in a nuclear pair.

Reactome R-HSA-8878056 (release 99, nucleoplasm): RUNX1:CBFB binds
EP300. Aikawa et al. 2006 (EMBO J 25:3955, PMID 16917507): HIPK1 and
HIPK2 act in AML1- and p300-dependent transcription, hematopoiesis
and blood vessel formation. Wee et al. 2008 (Blood 112:3777, PMID
18695000): PEBP2-beta/CBF-beta-dependent phosphorylation of RUNX1
and p300 by HIPK2. Both place RUNX1 and p300 in one functional unit.
Neither abstract gives an affinity, a stoichiometry or a rate, and
Reactome groups this event under co-factors "whose precise effect on
RUNX1 targets is not known", so only the binding is modelled here.

Reused stocks, nothing new. Nuclear RUNX1 is the pool of
l05_runx1_notch4, made by the translation of l06_runx1, with CBF
beta assumed permissive there and here, so the existing pool stands
for the RUNX1:CBFB of the event. Free EP300 is the pool of l07_auts2,
which the AUTS2:PRC1.3 recruitment, its H3K27 acetylation, the MITF
and PMEL docks, the GLI3 contact, SUMO handling and the nuclear
receptor coactivations all draw on. Each keeps its one sharing
policy with its owner.

Model. One RUNX1 takes one EP300 into a reversible pair and both
return on release. No transcriptional output is given to the pair,
because the sources do not resolve one: that effect is unknown here,
not zero.

Which partner limits, and what sees it. EP300 is held near 1 U by
its own supply and loss, while RUNX1 arrives only through its
message, so RUNX1 limits in a resting cell and EP300 limits once a
RUNX1 pulse exceeds it. The pair withdraws from both sides at once.
On the RUNX1 side, less factor reaches the NOTCH4 promoter of
l05_runx1_notch4, so NOTCH4 precursor and the ternary route that
follows rise, and less reaches the SERPINB13 promoter of
l04_serpinb13_runx1, so SERPINB13 message and free serpin rise and
more cathepsin L and K are trapped. On the EP300 side, less free
p300 is left for AUTS2-dependent H3K27 acetylation, which BRD4 and
YEATS4 recruitment read, and for every other p300 dock. Count each
paired unit once in RUNX1 and EP300 totals.

Assumed. A 1:1 pair with the 1/(U T) encounter and 2 T residence
used for other nuclear contacts, since none is measured. The HIPK2
phosphorylation of both partners that the same two papers report is
not represented: its effect on RUNX1 targets is explicitly
unresolved, so marking the forms would add a direction the sources
do not give. RUNX3 and RUNX2, which also contact p300 elsewhere in
this cell, are untouched here. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_runx1_notch4 import factor as runx1
from runs.contributions.l07_auts2 import p300
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.nuclear_inventory import cell, nucleus


class RunxP300Pairing(NucleosomeContact):
    source = (
        "R-HSA-8878056; PMIDs 16917507 and 18695000 place RUNX1 and p300 "
        "in one unit. Assume a 1:1 pair, 1/(U T) encounter and 2 T "
        "residence, as for other nuclear contacts. No measured affinity."
    )


pair = cell.stock(nucleus, "runx1_ep300", U)
# Nuclear RUNX1 keeps its one policy in l05_runx1_notch4 and free EP300
# its own in l07_auts2. The pair is drawn only by its own release.
parts: tuple[Component, ...] = (
    RunxP300Pairing(reader=p300, free=runx1, bound=pair).named("l04_runx1_ep300_pairing"),
)
start: dict[Stock, Quantity] = {pair: 0 * U}
