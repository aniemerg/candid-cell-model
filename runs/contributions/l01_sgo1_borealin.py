"""Retain active CPC through Borealin at SGO1-protected domains.

PMID 32697622 supports simultaneous Sgo1 engagement by Borealin
and PP2A in Xenopus reconstitution. Transfer to the post-envelope
human cohort. Assume STAG2-associated SGO1 is accessible, with one
CPC per effective protected unit. Require release before alignment,
SUMO editing, H3T3ph capture or spindle relocation.

Compare MCAK marking during competing Haspin retention at equal
CPC with variable SGO1 protection. Count one entire protected domain
including primed SGO1-PP2A and one CPC per contact. Keep local and
free Aurora B equally competent on mobile motor, with no added kinase.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_kif2c import AuroraMotorMark, partner, marked, atp_c, adp_c
from runs.contributions.l01_sgo1 import protected
from runs.contributions.l07_haspin import PassengerRetention, chromosomal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BorealinRetention(PassengerRetention):
    source = (
        "Borrow H3T3ph reader contact 1/(U T) and 2 T residence. "
        "Assume alternative CPC binding modes for this comparison."
    )


local = cell.stock(cytosol, "protected_sgo1_borealin_cpc", U)
parts: tuple[Component, ...] = (
    BorealinRetention(reader=chromosomal, free=protected, bound=local),
    AuroraMotorMark(kinase=local, free=partner, marked=marked, atp=atp_c, adp=adp_c)
    .named("sgo1_aurora_mcak"),
)
start: dict[Stock, Quantity] = {local: 0 * U}
