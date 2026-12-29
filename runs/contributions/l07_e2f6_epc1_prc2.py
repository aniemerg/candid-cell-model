"""R-HSA-8954110. An E2F6:EPC1 complex holds the EZH2 writer.

Measured. Attwooll 2005 (PMID 15536069) describes a novel repressive
E2F6 complex containing the polycomb group protein EPC1, and finds
that it interacts with EZH2 in a proliferation-specific manner.
Reactome names EZH2 and SUZ12 for this event, that is the assembled
PRC2 rather than a free catalytic subunit, with no stoichiometry.
The proliferation dependence is part of the measurement and is why
the route here is conditional rather than constitutive.

Not measured here: any rate or constant, the order in which EPC1 and
PRC2 join, and whether the EZH1 complex is held in the same way.

What is new, and what it reaches. This cell's core is PRC2: the EZH1
and EZH2 variants assemble from the common partner sets in
runs.prc2_assembly and mark H3K27 in runs.prc2_sites, and that pair
of writers is the SC01 scenario. So far only EZHIP held an assembled
writer, in l01_ezhip, which is also where the EZH2 complex got its
allocation policy. On the other side, l07_e2f6 owns preformed
E2F6-DP1 units, and the change landed beside this one for
R-HSA-9007283 added the E2F6.com-1 assembly from those units, CBX3
and a PCGF6 set. Nothing linked E2F6 to PRC2. Here one E2F6-DP1 unit
takes one EPC1, and that pair then takes one assembled EZH2 complex,
in two reversible steps that return their partners. EPC1 itself is
new and arrives as an optional nuclear cohort with one supply and one
loss, since nothing in this cell expresses it.

What becomes limiting, and who sees it. The assembled EZH2 complex,
which is the point: a held writer is not marking H3K27, so
runs.prc2_sites gets less of it, the H3K27 methyl states and
everything downstream of them shift, and EZHIP has fewer writers to
inhibit. The EZH2 complex keeps its one allocation policy in
l01_ezhip, which already shares it between the marking route and the
EZHIP hold, so this third claimant is scaled with them rather than
taking priority. Then free EPC1, which has no other use yet, and
E2F6-DP1 units, which a held complex withholds from blocking CDC6
promoters in l07_e2f6 and from the E2F6.com-1 assembly, so the two
E2F6 complexes compete for the same units. Because holding a writer
is reversible, this is sequestration rather than inhibition: the
writer comes back intact.

Borrowed. The l07_esbaf45 1/(U T) capture and 2 T residence for both
steps, applied equally so the order in the code carries no claim
about the order in the cell. The 10 T free-factor lifetime for EPC1.
Attwooll 2005 reports an interaction, not kinetics.

Assumed. One EPC1 and one assembled writer per E2F6-DP1 unit.
Assembly in the order written. Only the EZH2 variant is held, which
follows Reactome naming EZH2; whether the EZH1 complex of this cell
is held too is unknown, not zero, and EZHIP next door holds both.
The held writer is treated as completely unavailable while bound, an
upper bound on what sequestration does. EPC1's other roles, in the
NuA4 acetyltransferase complex in particular, are not represented;
this file gives it only the E2F6 partnership the event names, so its
supply absorbs translation, nuclear entry and any complex it is not
in here. The proliferation specificity is represented only by the
cohort defaulting to zero, not by a cell-cycle input.

Conditional on a proliferating cohort with EPC1 present: E2F6-DP1
units start where l07_e2f6 puts them, the assembled EZH2 complex
where the core scenario does, and EPC1 at zero here, so nothing is
held by default and the SC01 comparison is untouched. Supply EPC1
and compare the pair, the held writer, H3K27 marking, the EZHIP hold,
blocked CDC6 promoters and the E2F6.com-1 assembly at fixed E2F6-DP1.
Count one E2F6-DP1 unit in both complexes, one EPC1 in both, and one
assembled writer in the held state, all returned on dissociation.
Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_e2f6 import factor as e2f6
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import bound2, cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Epc1Assembly(BAF45Binding):
    source = (
        "R-HSA-8954110, PMID 15536069: a repressive E2F6 complex containing "
        "EPC1 that interacts with EZH2 in a proliferation-specific manner. "
        "One partner per step, reversible, both returned on dissociation. "
        "Borrow the l07_esbaf45 1/(U T) capture and 2 T residence for both "
        "steps; the paper reports an interaction and no kinetics."
    )


epc1, pair, held = states = tuple(cell.stock(nucleus, key, U) for key in (
    "available_epc1", "e2f6_dp1_epc1", "e2f6_dp1_epc1_prc2_2329",
))
# E2F6-DP1 units keep their one policy in l07_e2f6 and the assembled EZH2
# complex its one in l01_ezhip, which already shares it between H3K27 marking
# and the EZHIP hold. Of the stocks declared here EPC1 has two spenders, this
# assembly and its loss, and the pair has two, its release and the second
# step; each takes one policy. The held state has one spender.
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=epc1).named("l07b_epc1_access"),
    RemodelerAccess(pool=pair).named("l07b_e2f6_epc1_pair_access"),
    Epc1Assembly(scaffold=e2f6, partner=epc1, assembled=pair).named("l07b_e2f6_epc1_capture"),
    Epc1Assembly(scaffold=pair, partner=bound2, assembled=held).named("l07b_e2f6_epc1_prc2_hold"),
    synthesis(epc1, 0 * U / T, source="Optional proliferating nuclear EPC1 cohort."),
    degradation(epc1, 0.1 / T, source="Borrow the 10 T free-factor lifetime; EPC1's own is unknown."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
