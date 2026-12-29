"""Q5TCX8 RHEA:17989. doi:10.1038/ncomms4901 purified MLK4
beta kinase domain and MEK1 support a direct transfer. Restrict to
a conditional wild-type active cytosolic cohort without specifying
upstream activation. Borrow the two-mark approximation of PAK5's
RAF pathway, 1/T completion at unit kinase and ATP. Buffer protons.
Compare occupancy of MEK1 on KSR scaffolds and ERK2 activation with
equal unmarked MEK1 and varied MLK4 beta."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import move
from runs.contributions.l12_pak5 import substrate, mek1, atp_c, adp_c


class MlkFourTransfer(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    activate = cycle(rate=transfer * active * free * atp,
                     per_cycle=[move(1, free, marked), move(2, atp, adp)],
                     publish_extent=True)


active = cell.stock(cytosol, "active_mlk4_beta", U)
reaction = MlkFourTransfer(
    active=active,
    free=substrate,
    marked=mek1,
    atp=atp_c,
    adp=adp_c,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="No sustained supply in the conditional pulse."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
}
