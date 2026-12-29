"""OPM-P54619-Q13085 and OPM-Q9UGJ0-Q13085. PRKAG1 and PRKAG2
sense nucleotide occupancy. Alpha2 and alpha1 respectively transfer
phosphate in the assembled trimers. Assume equal ACC1 specificity. PMID 26542978 gamma1
allostery at 5 mM ATP motivates the tenfold upper response.
Borrow the 0.5 U AMP offset and ATP competition from l05_ampk_eef2k.
PMID 29772612 recombinant human ACC1 supports inhibitory N-terminal
phosphorylation at low citrate. As in l06_acc1_s80, use Ser80 as
the single marker and 0.4/(U² T) basal coefficient. Only unloaded
holo sites enter the common inhibited pool. Each retains biotin
but can no longer supply malonyl-CoA to FASN or ELOVL6."""

from cellmodel import Component, Quantity, Stock
from runs.contributions.l05_gamma1 import active, atp_c, adp_c, amp
from runs.contributions.l10_ampk import active as gamma2
from runs.contributions.l05_ampk_eef2k import AMPKInput
from runs.contributions.l06_acc1_s80 import active as holo, inhibited


class CarboxylaseInhibition(AMPKInput):
    source = __doc__


parts: tuple[Component, ...] = tuple(
    CarboxylaseInhibition(
        trimer=trimer, kinase=holo, marked=inhibited,
        atp=atp_c, adp=adp_c, signal=amp, boost=9,
    ).named(label)
    for trimer, label in ((active, "gamma1_acc1"), (gamma2, "gamma2_acc1"))
)
start: dict[Stock, Quantity] = {}
