"""ATF2 pairs with c-Fos, taking it from the FOS:JUN dimer.

Complex Portal CPX-6416, the bZIP transcription factor complex
ATF2-FOS, one copy of each (ECO:0000353). Its references are
systematic dimerisation surveys: Reinke et al. 2010 (Biochemistry
49:1985, PMID 20102225) identified bZIP interaction partners with
coiled-coil arrays, and Reinke et al. 2013 (Science 340:730, PMID
23661758) mapped networks of bZIP protein-protein interactions across
evolution. What they support is the pairing itself, measured as an
interaction between coiled coils; neither assigns the dimer a promoter
or gives an affinity in cells, so no promoter is given to it here and
its consequence is carried by what the pairing withholds.

Reused stocks, nothing new beyond the pair. Free nuclear c-Fos is the
pool of l07_fos_sumo, which arrives from the FOS protein of its own
module, pairs with c-Jun, is SUMOylated on that pair and turns over in
4 T, with its one policy there. Available ATF2 is the pool of
l07_atf2, which the p38 and ERK marking routes draw on, with its one
policy there.

Model. One ATF2 and one c-Fos form a reversible heterodimer and both
return on release. The dimer binds nothing: the two surveys place the
coiled coils together and no more.

Which partner limits, and what sees it. Free c-Fos is the shorter
lived of the two, with a 4 T residence against ATF2's own handling, so
it limits in a resting nucleus and ATF2 limits once a FOS pulse
exceeds it. What sees the pairing is the rest of the AP-1 programme:
every c-Fos in this dimer is one not making the FOS:JUN pair, so the
CCND1 footprint of l07_fos_sumo loses occupancy and cyclin D1 falls,
and the SUMO2 route on that pair has less substrate. On the other
side, ATF2 held here is ATF2 not available to its p38 and ERK marks
and not at the cyclic AMP response elements the cell reads it for, the
VGF promoter among them. Sum the free and paired states on both sides.

Assumed. A 1:1 dimer, the Complex Portal stoichiometry, with the
1/(U T) encounter and 2 T residence used for the other nuclear bZIP
and reader contacts: the interaction is measured, the rate is not.
Array interactions need not hold at cellular concentrations, so this
pairing is a plausible competitor for both pools rather than a
quantified one, and it should be replaced if a cellular affinity
appears. Phosphorylated ATF2 is not distinguished from the available
form, and no promoter, coactivator or output is assigned.
Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_atf2 import free as atf2
from runs.contributions.l07_fos_sumo import free as fos
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.nuclear_inventory import cell, nucleus


class BzipPairing(NucleosomeContact):
    source = (
        "CPX-6416; PMIDs 20102225 and 23661758: ATF2 and FOS pair as "
        "bZIP coiled coils in array surveys. One of each per dimer, the "
        "Complex Portal stoichiometry. Assume the 1/(U T) encounter and "
        "2 T residence of other nuclear contacts. No cellular affinity."
    )


pair = cell.stock(nucleus, "atf2_c_fos", U)
# Free c-Fos keeps its one policy in l07_fos_sumo and available ATF2
# its own in l07_atf2. The dimer is drawn only by its own release.
parts: tuple[Component, ...] = (
    BzipPairing(reader=atf2, free=fos, bound=pair).named("l04_atf2_c_fos_pairing"),
)
start: dict[Stock, Quantity] = {pair: 0 * U}
