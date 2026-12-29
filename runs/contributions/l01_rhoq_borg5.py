"""Q00587, PMID 10490598. GTP-loaded TC10 and CDC42 engage
BORG5 through its CRIB domain. Compare occupied SEPT2/6/7 rods
and BORG2-supported actin assembly as the mobile TC10-GTP pulse
varies at fixed CDC42-GTP. Count each occupied BORG5 once,
retaining one TC10 and its bound nucleotide until dissociation.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_rhoq import active
from runs.contributions.l12_cdc42ep1 import BorgFiveBinding, mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CorticalTcTen(BorgFiveBinding):
    source = (
        "Match BORG5 CDC42 kinetics of 1/(U T) capture and 2 T "
        "residence. Assume spatial exclusion from septin recruitment "
        "during TC10 binding, with the same protection from hydrolysis "
        "as in the BORG1 pulse. No intrinsic septin activity inferred."
    )


held = cell.stock(cytosol, "rhoq_gtp_cdc42ep1", U)
parts: tuple[Component, ...] = (CorticalTcTen(switch=active, effector=mobile, bound=held),)
start: dict[Stock, Quantity] = {held: 0 * U}
