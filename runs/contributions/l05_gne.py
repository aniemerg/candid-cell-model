"""Q9Y223 RHEA:30683. Human GNE epimerase structure PMC4793188
supports allosteric inhibition by CMP-Neu5Ac. Reuse the bifunctional
protein supplying ManNAc kinase in l03_npl. Apply a simple 1 U
inhibition midpoint only to epimerization, with no fitted cooperativity.
Assume rapid sugar equilibration, buffered water and pH and 1/T
donor hazard at unit uninhibited enzyme. Compare UDP recharge and
ER glycan initiation as CMAS supplies the cytosolic feedback pool.
Each donor yields one UDP and one ManNAc available for NANS via GNE."""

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
    activity = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    epimerize = cycle(
        rate=activity * enzyme * donor * half / (half + feedback),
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
