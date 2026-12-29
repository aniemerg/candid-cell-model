"""PMID 32453716 and doi:10.1038/s41594-025-01483-y.
Reconstitution supports CSPP1-mediated growth suppression relieved
by TOGARAM1. Select an alternative CSPP1-dominated paused end in
the single-advance cohort, excluding simultaneous CEP104 occupancy
as a simplifying limit. Joint occupancy denotes local action only.

Compare CEP104 pause duration and delivered tubulin consumption
at equal TOGARAM1 input across luminal CSPP1 availability. Both
states retain an end and CSPP1. Only joint also retains TOGARAM1.
Completion releases both proteins and incorporates one cargo dimer.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_cep104 import TipContact, SlowAdvance, partner, tip, extended, cargo, cilium
from runs.nuclear_inventory import cell


class LuminalAdvance(SlowAdvance):
    source = (
        "Borrow CEP104 slow advance 0.25/(U T) and contact "
        "kinetics 1/(U T), 0.5/T. No human rate calibration."
    )


brake, paused, joint = states = tuple(cell.stock(cilium, name, U) for name in (
    "luminal_cspp1", "cspp1_paused_end", "cspp1_togaram1_end",
))
parts: tuple[Component, ...] = (
    Access(pool=partner).named("tip_togaram1_access"),
    Access(pool=paused).named("cspp1_pause_access"),
    Access(pool=joint).named("cspp1_togaram1_access"),
    TipContact(scaffold=tip, partner=brake, assembled=paused).named("cspp1_pause"),
    TipContact(scaffold=paused, partner=partner, assembled=joint).named("cspp1_togaram1_capture"),
    LuminalAdvance(joint=joint, delivered=cargo, finished=extended, brake=brake, partner=partner),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
