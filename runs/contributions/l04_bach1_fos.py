"""c-Fos pairs with BACH1, taking a repressor off the antioxidant elements.

Complex Portal CPX-2491, the bZIP transcription factor complex
BACH1-FOS, one copy of each (ECO:0000353). Read: Reinke et al. 2010
(Biochemistry 49:1985, PMID 20102225) and Reinke et al. 2013 (Science
340:730, PMID 23661758), the coiled-coil array and bZIP network
surveys behind the ATF dimers in l04_atf2_fos, l04_atf4_fos and
l04_atf4_nfe2l2. Its other references (PMIDs 28186491, 33809182) were
not read. What is supported is the pairing of the coiled coils, so no
promoter is given to the dimer.

Why this pairing matters more than the others. The ATF dimers took
activators out of circulation. BACH1 is a repressor: l06b_bach1_are
has it pairing with the small Mafs MAFK and MAFG and occupying the
antioxidant response elements that the acetylated NFE2L2 of l07_chd6
needs, so BACH1 is the competing consumer of those partners. Taking
BACH1 into a dimer with c-Fos therefore lifts repression rather than
removing an activator: fewer BACH1:MAF pairs means more small Maf
free for NFE2L2 and fewer elements held shut.

Reused stocks. Free nuclear BACH1 is the pool of l06b_bach1_are, which
both of its Maf pairings draw on and whose own supply lumps
translation and nuclear arrival, with its one policy there. Free
nuclear c-Fos is the pool of l07_fos_sumo, which pairs with c-Jun, is
SUMOylated on that pair and turns over in 4 T, with its one policy
there.

Model. One BACH1 and one c-Fos form a reversible dimer and both return
on release. It binds nothing.

Which partner limits, and what sees it. c-Fos turns over in 4 T while
BACH1 is held near its supply, so c-Fos limits in a resting nucleus
and the dimer tracks whatever FOS pulse arrives. What sees it, on the
BACH1 side: the NQO1 and other antioxidant elements of l06b_bach1_are
lose a repressor and the small Mafs are freed for the NFE2L2 route,
so a FOS pulse reads through as a small derepression of that
response. On the c-Fos side, each unit here is one not making the
FOS:JUN pair, so the CCND1 footprint of l07_fos_sumo loses occupancy
and the SUMO2 route on that pair has less substrate; it also competes
with the ATF2 and ATF4 dimers for the same c-Fos. Sum the free and
paired states on both sides.

Assumed. A 1:1 dimer, the Complex Portal stoichiometry, with the
1/(U T) encounter and 2 T residence borrowed from l04_atf2_fos. Array
interactions need not hold at cellular concentrations, so this is a
plausible competitor rather than a quantified one; the derepression it
implies is a direction, not a measured effect size. Heme, which
controls BACH1 in that module, is not read here, so the dimer is not
made conditional on it. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l04_atf2_fos import BzipPairing
from runs.contributions.l06b_bach1_are import bach1
from runs.contributions.l07_fos_sumo import free as fos
from runs.nuclear_inventory import cell, nucleus


class Bach1FosPairing(BzipPairing):
    source = (
        "CPX-2491; PMIDs 20102225 and 23661758: BACH1 and FOS pair as "
        "bZIP coiled coils in the array and network surveys. One of each "
        "per dimer. Rates borrowed whole from l04_atf2_fos; no cellular "
        "affinity is known."
    )


pair = cell.stock(nucleus, "bach1_c_fos", U)
# Free BACH1 keeps its one policy in l06b_bach1_are and free c-Fos its
# own in l07_fos_sumo. The dimer is drawn only by its own release.
parts: tuple[Component, ...] = (
    Bach1FosPairing(reader=bach1, free=fos, bound=pair).named("l04_bach1_c_fos_pairing"),
)
start: dict[Stock, Quantity] = {pair: 0 * U}
