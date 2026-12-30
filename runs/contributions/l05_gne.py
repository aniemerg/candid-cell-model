"""Q9Y223 RHEA:30683. One UDP-GlcNAc yields one UDP and one ManNAc.
The same GNE protein supplies the ManNAc kinase domain in l03_npl.
PMID 26980148 reports paired CMP-Neu5Ac binding at a human epimerase
tetramer interface and an apparent isolated-domain UDP-GlcNAc Km
near 33 micromolar. Transfer to active chains at an assumed 1 mM/U.
Set a 1/T ligand-free ceiling per competent chain.
Assume a second-order response motivated by paired binding.
No human Hill slope is inferred. Keep the assumed 1 U midpoint.
Treat signal binding as fast and of negligible pool size. Feedback
acts only on epimerization, so recycled ManNAc can still reach NANS.
Assume rapid sugar equilibration, buffered water and pH. CMAS and
Golgi delivery set cytosolic feedback. UDP recharge and ER glycan
initiation continue to share the products and the donor.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.l03_npl import gne, mannac
from runs.contributions.l02_glycan import donor, udp
from runs.contributions.l06_st6galnac2 import cytosolic_donor


class GneEpimerization(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    feedback: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    mannac: Stock = reads_amount(U)
    activity = parameter(1 / T, nonnegative=True)
    donor_half = parameter(0.033 * U, within=(0.000001, 1000))
    half = parameter(1 * U, within=(0.001, 1000))
    _ratio = feedback / half
    _remaining = 1 / (1 + _ratio * _ratio)
    epimerize = cycle(
        rate=activity * enzyme * donor / (donor_half + donor) * _remaining,
        per_cycle=[spend(1, donor), form(1, udp), form(1, mannac)],
        publish_extent=True,
    )



reaction = GneEpimerization(
    enzyme=gne,
    donor=donor,
    feedback=cytosolic_donor,
    udp=udp,
    mannac=mannac,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {

}
