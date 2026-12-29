"""B3GNT3 distributes UDP-GlcNAc between core 1 and type 2 ends.

Compare core 1 capping and type 2 sulfation with the other acceptor
present or absent. Count extended core 1 separately through B4GALT1
completion. One UDP per newly added sugar across both routes.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l10_st3gal1 import core1
from runs.contributions.l11_slc35a5 import lumen
from runs.contributions.l12_lactose import GalTransfer, free, gal, modified, site
from runs.protein_turnover import degradation, synthesis


class CompetingEnds(Component):
    source = (
        "Q9Y2A9 RHEA:14389. PMID 11042166 human recombinant type 2 "
        "activity and PMID 11439191 core 1 extension. Assume equal "
        "1 U acceptor half-saturation and competitive binding. Match "
        "B3GNT2 at 1 U sole acceptor, donor and enzyme. Dilute donor, "
        "buffered metal and H+. Resolve the first extended core 1 unit."
    )
    enzyme: Stock = reads_amount(U)
    mucin: Stock = reads_amount(U)
    type2: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    repeat: Stock = reads_amount(U)
    turnover = parameter(2 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _rate = turnover * enzyme * donor / (half + mucin + type2)
    core = cycle(rate=_rate * mucin,
                 per_cycle=[move(1, mucin, extended), move(1, donor, released)], publish_extent=True)
    grow = cycle(rate=_rate * type2,
                 per_cycle=[move(1, type2, repeat), move(1, donor, released)], publish_extent=True)


active = golgi_stock("active_b3gnt3")
extended = golgi_stock("extended_core1_glcnac")
finished = golgi_stock("extended_core1_lacnac")
parts: tuple[Component, ...] = (
    CompetingEnds(enzyme=active, mucin=core1, type2=modified, donor=lumen, released=udp,
                  extended=extended, repeat=site),
    GalTransfer(active=free, donor=gal, acceptor=extended, product=finished,
                released=udp).named("b4galt1_extended_core1"),
    synthesis(active, 0 * U / T, source="Optional mucosal B3GNT3 pulse."),
    degradation(active, 0.05 / T, source="Borrow 20 T B3GNT2 lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, extended: 0 * U, finished: 0 * U}
