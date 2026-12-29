"""P25686. Delivery of an already tagged neuronal Hsc70 client.

PMID 15936278 supports HSJ1 ubiquitin recognition and proteasome
sorting. Select soluble DNAJB2a. Follow a closed ubiquitin-bearing
cohort after tagging, without prescribing a ligase or assuming a
folding yield. Require J-domain-assisted HSPA8 loading. Assume
exchange upon delivery to a free proteasome slot, retaining both
partners during a wait. Recovered tag packages remain outside
the available donor pool until further recycling.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_lamp2a import hspa8
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HSJ1Shuttle(Component):
    source = (
        "Borrow unit DNAJB6b encounters and 0.5/(U T) proteasome "
        "capture. Assume one ATP turnover before handoff. Buffer "
        "exchange factors and water, lump deubiquitylation at entry."
    )
    helper: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    hsc: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    slot: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    tag: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    stimulation = parameter(1 / (U * U * T), nonnegative=True)
    delivery = parameter(0.5 / (U * T), nonnegative=True)
    protect = cycle(rate=capture * helper * tagged, per_cycle=[move(1, tagged, bound), spend(1, helper)])
    load = cycle(rate=stimulation * bound * hsc * atp,
                 per_cycle=[move(1, bound, waiting), spend(1, hsc), spend(1, atp), form(1, pi)])
    handoff = cycle(rate=delivery * waiting * slot,
                    per_cycle=[move(1, waiting, occupied), spend(1, slot), form(1, tag),
                               form(1, hsc), form(1, helper), form(1, adp)], publish_extent=True)


helper, tagged, bound, waiting, occupied, tag, products = states = tuple(
    cell.stock(cytosol, "hsj1a_" + name, U) for name in (
        "free", "tagged_client", "bound_client", "hspa8_adp_client",
        "proteasome_client", "released_tag", "peptide_sets",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=helper).named("hsj1a_access"),
    HSJ1Shuttle(helper=helper, tagged=tagged, bound=bound, hsc=hspa8, waiting=waiting,
                slot=free, occupied=occupied, tag=tag, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Process(bound=occupied, free=free, products=products).named("hsj1a_processing"),
    synthesis(helper, 0 * U / T, source="Optional neuronal pulse."),
    degradation(helper, 0.05 / T, source="Assume DNAJB6b free lifetime."),
)
# Compare Hikeshi import at equal tagged load across free slot inputs.
# Waiting holds ADP and HSPA8. Tagged + bound + waiting + tag is fixed.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
