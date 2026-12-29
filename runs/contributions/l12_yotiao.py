"""R-HSA-5577050. Select preassembled cardiac Yotiao:KCNQ1(4):
KCNE1(2), disjoint from l08_kcnq1's 4:4 input and Golgi AKAP450.
PMC525330 supports increased current and slower deactivation with
Ser27 phosphorylation and Yotiao. Assume a single representative
Ser27 mark per channel during a short pulse before reversal.

At fixed channel input compare both effluxes summed and shared
Na/K pump recovery with and without active PKA. Count one scaffold
unit, four alpha and two auxiliary chains per state. Both marked
states hold one transferred phosphate. K is redistributed only.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_pkig import PLNPhosphorylation, active, atp_c, adp_c
from runs.contributions.l08_kcnq1 import SlowRectifier, pip2, potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ChannelPriming(PLNPhosphorylation):
    source = (
        "Use free active PKA as proxy for local access to the closed "
        "cohort. Borrow PLN 0.25/(U² T) transfer and assume two "
        "unit requests per T can compete with opening."
    )


class AnchoredCurrent(SlowRectifier):
    source = (
        "Transfer l08_kcnq1 two lipid occupancy model, 1 U midpoint, "
        "1/T activation and 0.1/(U T) efflux. Assume closure slows "
        "from 1/T to 0.5/T when marked. Buffer calmodulin."
    )


closed, opened, primed, sustained = states = tuple(
    cell.stock(cytosol, "yotiao_iks_" + name, U) for name in
    ("closed", "open", "ps27_closed", "ps27_open")
)
parts: tuple[Component, ...] = (
    ChannelPriming(enzyme=active, substrate=closed, modified=primed, atp=atp_c, adp=adp_c, ceiling=2 / T),
    AnchoredCurrent(resting=closed, conducting=opened, lipid=pip2,
                    inside=potassium_in, outside=potassium_out).named("yotiao_basal"),
    AnchoredCurrent(resting=primed, conducting=sustained, lipid=pip2,
                    inside=potassium_in, outside=potassium_out, closure=0.5 / T).named("yotiao_ps27"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
