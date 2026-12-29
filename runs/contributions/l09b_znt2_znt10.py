"""A ZnT2:ZnT10 heterodimer moves cytosolic zinc into the lysosome for
protons.

Complex Portal CPX-8463 (human table line 1366, ECO:0000353):
SLC30A2 Q9BRI3(1) and SLC30A10 Q6XR72(1), a proton-coupled zinc
antiporter. PMID 26728129 (cultured cells) reports that ZnT10 forms
heterodimers sorted to endolysosomal compartments; PMID 33485965
reviews ZnT dimers as Zn2+/H+ exchangers; PMID 25808614 concerns the
ZnT10 protomer. Flux by this particular heterodimer was not measured
and is a hypothesis, exactly as l08_zinc states for ZnT4:ZnT10 and
l09_znt3_znt10 for CPX-8464.

Both protomers are already in the cell, so nothing new is declared for
them. ZnT2 is the lysosomal `active_znt2` that AP-3 delivers in
l11_ap3; the unpaired endolysosomal ZnT10 pool, its optional supply,
its loss and its one share policy stay with l09_znt3_znt10. Only the
assembled carrier is new here.

What redistributes, and across which membrane. One Zn2+ from the
exchangeable cytosolic pool to lysosomal stored zinc, for two lumenal
protons released to the cytosol side, across the lysosomal membrane,
using the l08_zinc law and values unchanged.

What other routes see. Three things, and a fourth that is specific to
this pair. Cytosolic zinc falls, which ZnT4:ZnT10, the ZnT4
homodimer, vesicular ZnT3 and the ZNF658 sensor of l05_znf658 read.
Lysosomal acid falls, which the other lysosomal carriers need. The
displaced protons raise the reserve V-ATPase demand for ATP in
l08_zinc. And specific to CPX-8463: pairing consumes delivered ZnT2,
which is the same pool the single-carrier lysosomal route of l11_ap3
reads as its carrier, so assembling this heterodimer takes transport
capacity away from that route while adding its own. It also competes
with l09_znt3_znt10 for the shared unpaired ZnT10 protomers. Silent
unless both protomer routes are supplied, since each starts empty.

Which endolysosomal compartment holds the pair is not resolved; it is
placed on the lysosome, following l09_znt3_znt10 and the Complex
Portal localisation for the sibling complex. Count one ZnT2 and one
ZnT10 per carrier.

Implemented and not executed. No run, import or test was performed
for this change.
"""

from runs.contributions import l08_zinc as z
from runs.contributions.l09_znt3_znt10 import ProtomerPairing, znt10
from runs.contributions.l11_ap3 import delivered as znt2
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation
from cellmodel import Quantity, Stock, T, U, Component


class PairedAntiport(z.ZincAntiport):
    source = (
        "CPX-8463. Borrow the l08_zinc law and value unchanged: low-load "
        "flux linear in carrier, exchangeable zinc and lumenal acid at "
        "0.5/(U U T), with 2 H+ per Zn2+ from the ZnT2 vesicle model "
        "(doi:10.1371/journal.pcbi.1006882), which is the paralogue this "
        "complex actually contains. Forward net flux only. Assumed equal "
        "to the ZnT3:ZnT10 pair pending any paralogue comparison."
    )


class HeterodimerPairing(ProtomerPairing):
    source = (
        "CPX-8463, PMID 26728129. Reuse the assumed irreversible pairing "
        "of l09_znt3_znt10 at 0.5/(U T). Only the pair transports, and "
        "the ZnT2 taken here is no longer available to the single-carrier "
        "route of l11_ap3."
    )


carrier = cell.stock(z.lysosome, "active_znt2_znt10", U)
parts: tuple[Component, ...] = (
    HeterodimerPairing(first=znt2, second=znt10, paired=carrier).named("l09b_znt2_znt10_pairing"),
    PairedAntiport(carrier=carrier, mobile=z.mobile, stored=z.stored, acid=z.acid,
                   displaced=z.displaced).named("l09b_znt2_znt10_exchange"),
    degradation(carrier, 0.1 / T, source="Borrow the 10 T carrier lifetime of l08_zinc."),
)
# Cytosolic zinc and lysosomal acid keep the policies published in l11_znt4;
# the ZnT10 protomers keep theirs in l09_znt3_znt10, and delivered ZnT2 gets
# its one policy with its declaration in l11_ap3. Compare stored zinc, the
# single-carrier ZnT2 exchange and reserve ATP use at equal zinc across
# protomer pulses.
start: dict[Stock, Quantity] = {carrier: 0 * U}
