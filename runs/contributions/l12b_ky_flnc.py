"""KY at the Z line holds a mobile filamin C dimer, so a dimer on KY is
away from Xin, myopodin and sarcoglycan reinforcement.

Implemented and parse-checked only. Not exercised in a run: no step,
import or simulation of this module has been performed, so nothing here
is demonstrated behaviour.

Evidence
--------
Q8NBH2 (UniProtKB 2026_04, KY): probable cytoskeleton-associated
protease required for normal muscle growth; cytoplasm, cytoskeleton,
myofibril, sarcomere, Z line; GO:0007517 muscle organ development (IBA)
and GO:0030018 located_in Z disc (ISS). Both codes are inferred, so the
entry's single reference carries the step.

PMID 15385448 (Beatham et al. 2004, Hum Mol Genet; yeast two-hybrid and
pull-downs with mouse muscle immunolocalization): filamin C interacts
with the KY protein, and filamin C is abnormally distributed in muscle
fibres of KY-deficient mice. Measured and used: the interaction, the Z
line as the location, and the direction - without KY, filamin C is
mislocalized, so KY holding filamin C there is what normal fibres do.
Only the normal-physiology implication is modelled; no deficient state.

Not coded: proteolysis. The protease assignment is "probable" in the
entry and the record identifies no substrate, no cleavage site and no
cleavage product, so a catalytic step here would be invented. The
supported step is the filamin C contact, and KY is held and returned
intact, not consumed.

What is coded
-------------
The limiting subunit is the mobile filamin C dimer that l12_flnc owns.
A Z-line KY unit takes one dimer and returns it on release. That pool is
already contested: the sarcoglycan reinforcement of l12_flnc itself, the
doubly attached Xin of l01b_xirp1_flnc and the myopodin repeats of
l12_synpo2 all draw on it, and each takes a whole dimer. So a dimer on
KY is one fewer for each of those, and the amount available for
reinforcement at the membrane falls as Z-line KY rises - the shift in
partner availability that l01b_xirp1_flnc already treats as the
supported consequence of its own contact.

Approximations, stated
----------------------
Assumed: one filamin C dimer per KY unit. The record maps an
interaction, not a stoichiometry or a domain pair, so the dimer is taken
whole, as the Xin and myopodin arms take it. Assumed rates: the 1/(U T)
encounter used across this cell and a 2 T residence, borrowed from the
other filamin contacts here. No affinity is reported anywhere in the
record.

Assumed: KY at the Z line is already localized, so the hold is a
competition for filamin rather than a targeting step, and nothing here
distinguishes the Z line from the rest of the cytosol, which this cell
does not resolve.

Unknown, not zero: there is no KY by default and no translation or
turnover owner for it; neither the record nor the entry gives an
abundance or a half-life, and the mislocalization it reports is a
muscle-fibre observation, not a rate.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l12_flnc import dimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KyFilaminHold(Component):
    source = (
        "PMID 15385448: filamin C interacts with KY, and filamin C is "
        "abnormally distributed without it. One whole dimer per KY unit, "
        "assumed, with the 1/(U T) encounter and 2 T residence borrowed "
        "from the other filamin contacts in this cell. No affinity, "
        "domain pair or stoichiometry is reported. KY is returned on "
        "release; no proteolysis is modelled, since the record names no "
        "substrate."
    )
    receptor: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    hold = cycle(
        rate=association * receptor * sites,
        per_cycle=[spend(1, receptor), spend(1, sites), form(1, occupied)],
        publish_extent=True,
    )
    release = cycle(
        rate=off * occupied,
        per_cycle=[spend(1, occupied), form(1, receptor), form(1, sites)],
    )


receptor = cell.stock(cytosol, "z_line_ky", U)
occupied = cell.stock(cytosol, "ky_flnc_dimer", U)
# The mobile dimer keeps its declaration and starting amount in l12_flnc,
# where the policy its several drawers need is added with it. KY and the
# held state have one drawer each here, so neither needs a policy.
parts: tuple[Component, ...] = (
    KyFilaminHold(receptor=receptor, sites=dimer,
                  occupied=occupied).named("l12b_ky_flnc_hold"),
)
# At a fixed filamin cohort, vary Z-line KY and compare the dimers left
# for sarcoglycan reinforcement, Xin and myopodin. Free plus held counts
# KY, and every held dimer returns to the mobile pool.
start: dict[Stock, Quantity] = {receptor: 0 * U, occupied: 0 * U}
