"""Q8N5I2. PMID 23886940 supports alpha/beta-arrestin
cooperation in Itch-dependent sorting of nonactivated Notch.
Use a separate internalized NOTCH1 pulse with intact ectodomain,
outside DTX4 and ADAM10 processing. Assume ARRB2 here. Compare
arrestin available to AVPR2 and lysosome capacity available for
other clients. Track arrival including the Ub tag before digestion.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_reformation import ready, spent
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_wwp1 import HectTransfer, donor
from runs.contributions.l11_avpr2_arrb import arrestin
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ArrestinContact(InhibitorBinding):
    source = (
        "Assume one ARRDC1 per ARRB2 and cooperative receptor "
        "capture. Borrow 1 T unit-input binding and 2 T release."
    )


class ItchRelease(Component):
    source = (
        "Assume one ITCH per arrestin-selected receptor, borrowed "
        "1 T HECT transfer per effective mark. Release the arrestin "
        "pair and ITCH after tagging. Charge one fusion slot with "
        "1 T unit-input delivery as for TMEM25."
    )
    marked: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    sorted_pool: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    release = parameter(1 / T, nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    detach = cycle(rate=release * marked,
                   per_cycle=[move(1, marked, sorted_pool), form(1, adaptor), form(1, enzyme)])
    deliver = cycle(rate=transit * sorted_pool * ready,
                    per_cycle=[move(1, sorted_pool, delivered), move(1, ready, spent)])


alpha, pair, cargo, selected, itch, held, intermediate, marked, sorted_pool = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "available_arrdc1", "arrdc1_arrb2", "endosomal_inactive_notch1", "arrdc1_arrb2_notch1",
        "available_itch", "itch_arrestins_notch1", "ub_itch_arrestins_notch1",
        "itch_arrestins_ub_notch1", "sorted_inactive_ub_notch1",
    )
)
delivered = cell.stock(lysosome, "inactive_ub_notch1", U)
parts: tuple[Component, ...] = (
    ArrestinContact(inhibitor=alpha, partner=arrestin, bound=pair).named("arrdc1_arrb2"),
    ArrestinContact(inhibitor=pair, partner=cargo, bound=selected).named("arrdc1_notch1"),
    ArrestinContact(inhibitor=selected, partner=itch, bound=held).named("arrdc1_itch"),
    HectTransfer(substrate=held, donor=donor, intermediate=intermediate, product=marked).named("itch_notch1"),
    ItchRelease(marked=marked, adaptor=pair, enzyme=itch, sorted_pool=sorted_pool,
                ready=ready, spent=spent, delivered=delivered),
    *(Access(pool=s).named("arrdc1_" + name + "_access") for name, s in (
        ("pair", pair), ("selected", selected), ("itch", itch), ("held", held),
    )),
    synthesis(itch, 0 * U / T, source="Optional endosomal ITCH pulse."),
    degradation(itch, 0.1 / T, source="Borrow WWP1 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, delivered)}
