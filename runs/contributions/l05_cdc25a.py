"""P30304 RHEA:10684. Reactome R-HSA-69195 WEE1 inhibition of
cyclin E-CDK2 and PMID 7523110 human G1/S CDC25A activity. Resolve
only CDK2 Tyr15 (site supported by PMID 18927589 in a distinct
fragment context). Assume intact active phosphatase delivery without
feedback, buffered water and rapid nuclear exchange of ATP, ADP and
phosphate. Borrow l06_wee1 unit hazards. Each pass returns the
intact pair to RB and p27 with net hydrolysis of one ATP. Requires
the optional WEE1 pulse to create inhibited substrate."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis
from cellmodel import move
from runs.contributions.l04_cdk2 import active as pair
from runs.contributions.l06_wee1 import active as wee1, atp_c, adp_c, phosphate_c


class G1Reset(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    wee1: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    mark = parameter(1 / (U * U * T), nonnegative=True)
    erase = parameter(1 / (U * T), nonnegative=True)
    inhibit = cycle(rate=mark * wee1 * pair * atp,
                    per_cycle=[move(1, pair, inhibited), move(1, atp, adp)],
                    publish_extent=True)
    recover = cycle(rate=erase * active * inhibited,
                    per_cycle=[move(1, inhibited, pair), form(1, pi)],
                    publish_extent=True)


active = cell.stock(nucleus, "active_cdc25a", U)
inhibited = cell.stock(nucleus, "cyclin_e1_cdk2_py15", U)
reaction = G1Reset(
    active=active,
    inhibited=inhibited,
    wee1=wee1,
    pair=pair,
    atp=atp_c,
    adp=adp_c,
    pi=phosphate_c,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 1 * U,
    inhibited: 0 * U,
}
