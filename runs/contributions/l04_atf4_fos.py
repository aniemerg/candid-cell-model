"""ATF4 pairs with c-Fos, the second competitor for the AP-1 subunit.

Complex Portal CPX-6564, the bZIP transcription factor complex
ATF4-FOS, one copy of each (ECO:0000353). Read: Reinke et al. 2013
(Science 340:730, PMID 23661758), which mapped networks of bZIP
protein-protein interactions across evolution and is the shared
reference for this and the ATF2 dimer. Its other two references
(PMIDs 28186491, 28566324) were not read, so nothing is taken from
them. As for ATF2, what is supported is the pairing of the coiled
coils, not a promoter or a cellular affinity, so the dimer is given no
promoter here.

The sibling of l04_atf2_fos. That module paired ATF2 with the free
nuclear c-Fos of l07_fos_sumo and left the consequence to what the
pairing withholds. This is the same step with ATF4, reusing its class
and rates unchanged, so the two ATF dimers now compete with the
FOS:JUN pair and with each other for one c-Fos pool.

Reused stocks. Free nuclear c-Fos is the pool of l07_fos_sumo, with
its one policy there. ATF4 is the translated factor of
l06_atf4_nfe2l2, made from the NFE2L2:MAFK-driven ARE message, whose
only other reader is the ASNS induction control there; this pairing is
its first spender, so no new policy is needed.

Which partner limits, and what sees it. ATF4 arrives only through its
own ARE, which the oxidative-stress route drives, so it limits unless
that element is running; above it, free c-Fos limits, since it turns
over in 4 T. What sees the pairing: each c-Fos taken is one not making
the FOS:JUN pair, so the CCND1 footprint of l07_fos_sumo loses
occupancy and cyclin D1 falls, and the SUMO2 route on that pair has
less substrate. On the other side, ATF4 held in this dimer is ATF4 not
available to the ASNS induction it drives, so a stress signal that
makes ATF4 now has two fates. Sum the free and paired states on both
sides.

Assumed. A 1:1 dimer, the Complex Portal stoichiometry, with the
1/(U T) encounter and 2 T residence of l04_atf2_fos. Rapid nuclear
arrival of the translated ATF4 is assumed, as elsewhere in this cell,
since that pool is cytosol-indexed while c-Fos is nuclear: the dimer
is placed in the nucleus and no transport step is modelled. Array
interactions need not hold at cellular concentrations, so this is a
plausible competitor rather than a quantified one. No promoter,
coactivator or output is assigned. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l04_atf2_fos import BzipPairing
from runs.contributions.l06_atf4_nfe2l2 import factor as atf4
from runs.contributions.l07_fos_sumo import free as fos
from runs.nuclear_inventory import cell, nucleus


class Atf4FosPairing(BzipPairing):
    source = (
        "CPX-6564; PMID 23661758: ATF4 and FOS pair as bZIP coiled coils "
        "in the interaction network. One of each per dimer. Rates "
        "borrowed whole from l04_atf2_fos; no cellular affinity is known."
    )


pair = cell.stock(nucleus, "atf4_c_fos", U)
# Free c-Fos keeps its one policy in l07_fos_sumo. ATF4 had no spender
# before this, so it needs none. The dimer is drawn only by its release.
parts: tuple[Component, ...] = (
    Atf4FosPairing(reader=atf4, free=fos, bound=pair).named("l04_atf4_c_fos_pairing"),
)
start: dict[Stock, Quantity] = {pair: 0 * U}
