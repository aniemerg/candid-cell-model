"""OPM-P54619-Q13085. PRKAG1 senses nucleotide occupancy and
the alpha2 subunit transfers phosphate. PMID 26542978 gamma1
allostery at 5 mM ATP motivates the tenfold upper response.
Borrow the 0.5 U AMP offset and ATP competition from l05_ampk_eef2k.
PMID 29772612 recombinant human ACC1 supports inhibitory N-terminal
phosphorylation at low citrate. As in l06_acc1_s80, use Ser80 as
the single marker and 0.4/(U² T) basal coefficient. Only unloaded
holo sites enter the common inhibited pool. Each retains biotin
but can no longer supply malonyl-CoA to FASN or ELOVL6."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import move
from runs.contributions.l05_gamma1 import active, atp_c, adp_c, amp
from runs.contributions.l06_acc1_s80 import active as holo, inhibited


class GammaOneCarboxylase(Component):
    source = __doc__
    trimer: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(0.4 / (U * U * T), nonnegative=True)
    gain = parameter(9, nonnegative=True)
    _activation = 1 + gain * amp / (amp + atp + 0.5 * U)
    mark = cycle(rate=activity * trimer * holo * atp * _activation,
                 per_cycle=[move(1, holo, inhibited), move(1, atp, adp)], publish_extent=True)



reaction = GammaOneCarboxylase(
    trimer=active,
    holo=holo,
    inhibited=inhibited,
    amp=amp,
    atp=atp_c,
    adp=adp_c,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {

}
