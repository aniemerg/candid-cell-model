"""MAR08443. Compare glycogen-independent glucose 1-phosphate
delivery to phosphoglucomutase at fixed nuclear NUDT5 and varying
ADP-ribose. Each tracer molecule returns one AMP and one C6 phosphate.

Cantore et al., BBA 230 (1971) 423 report ADP-glucose in human blood
cells. Use an optional pulse with no endogenous synthesis assigned.
Keep this donor distinct from UDP-glucose for glycogen synthase.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_ppp1r3e import g1p
from runs.contributions.l07_nudt5 import active, adpr, amp, reaction
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GlucoseRecovery(Component):
    source = (
        "Human NUDT5 JBC PII S0021925818301960 reports Mg-supported "
        "ADP-glucose turnover at pH 7. Assume rapid pore exchange "
        "as for ADP-ribose. Use remaining dimer capacity in the tracer "
        "limit, borrowing the ADP-ribose midpoint and maximum without "
        "assuming measured ADP-glucose affinity. Buffer water and H+."
    )
    dimer: Stock = reads_amount(U)
    primary: Stock = reads_amount(U)
    tracer: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    midpoint = parameter(0.19 * U, within=(0.001, 1000))
    _free = dimer * reaction.half / (reaction.half + primary)
    hydrolyze = cycle(
        rate=reaction.capacity * _free * tracer / (midpoint + tracer),
        per_cycle=[spend(1, tracer), form(1, nucleotide), form(1, sugar)], publish_extent=True,
    )


adpg = cell.stock(cytosol, "adp_glucose", U)
parts: tuple[Component, ...] = (
    GlucoseRecovery(dimer=active, primary=adpr, tracer=adpg, nucleotide=amp, sugar=g1p),
)
start: dict[Stock, Quantity] = {adpg: 0 * U}
