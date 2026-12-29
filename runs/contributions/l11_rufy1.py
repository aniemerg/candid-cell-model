"""Rab14 recruits RUFY1 before Rab4A engages a recycling endosome.

Compare TFRC recovery and GLUT4 tethering at matched Rab14 supply.
Count one Rab14-GTP in both contacts and one Rab4A-GTP in the bridge.
Retain TFRC and apo-transferrin together until downstream release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_rab15 import returning1, waiting
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_rab14 import active
from runs.contributions.l11_rab4a import rab
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DualContact(SkaPairing):
    source = (
        "Q96T51 PMID 20534812 HeLa transferrin recycling. Use "
        "sequential recruitment by Rab14 then Rab4A. Assume one "
        "accessible site per GTPase, 1/(U T) association, 0.5/T "
        "escape and protection from GAP during contact."
    )


class RecyclingHandoff(Component):
    source = (
        "PMID 20534812 proposed tethering and fusion. Select the "
        "early-to-recycling endosome interval as an assumption. "
        "Use 1 T handoff at unit bridge as for Rab22A. Assume rapid "
        "SNARE recycling and release both switches GTP-loaded."
    )
    bridge: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    deliver = cycle(rate=transfer * bridge * cargo,
                    per_cycle=[move(1, cargo, target), move(1, bridge, adaptor),
                               form(1, first), form(1, second)], publish_extent=True)


free, contact, bridge = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_rufy1", "rab14_gtp_rufy1", "rab14_gtp_rufy1_rab4a_gtp"))
parts: tuple[Component, ...] = (
    Access(pool=contact).named("rufy1_recruitment_access"),
    Access(pool=bridge).named("rufy1_bridge_access"),
    DualContact(first=free, second=active, pair=contact).named("rufy1_rab14_capture"),
    DualContact(first=contact, second=rab, pair=bridge).named("rufy1_rab4a_capture"),
    RecyclingHandoff(bridge=bridge, cargo=returning1, target=waiting, adaptor=free, first=active, second=rab),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
