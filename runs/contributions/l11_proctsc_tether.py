"""Compare LMAN1 arrival with AKAP450 competing for GM130.
Count one Golgi matrix pair, one USO1 dimer and the entire charged
COPII cohort in docked. Delivery releases TRAPPII and coat, retaining
Rab1B-GTP on p115 for BET1 recruitment and LMAN1 on proCTSC.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_obsl1_golgi import client
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l01_uso1 import tether, bound
from runs.contributions.l02_akap9 import anchor
from runs.contributions.l02_lman_ctsc import arrived
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii_trapp import charged, free, gef
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GolgiPair(SkaPairing):
    source = (
        "R-HSA-5694418. Assume one interphase GM130 and one available "
        "GRASP65 per docking position. Test exclusion of AKAP450 and "
        "OBSL1 during occupancy, 1/(U T) capture and 0.5/T escape."
    )


class P115Capture(Component):
    source = (
        "PMIDs 11306556, 9150144 Rab1B-GM130 and p115-GM130 contacts. "
        "Assume concerted docking at 1/(U² T) with rapid local SNARE "
        "availability. Bypass free outbound transit only for tethered "
        "carriers. Lump uncoating with ERGIC delivery at existing "
        "0.8/T transit scale. Other charged carriers can uncoat first."
    )
    patch: Stock = reads_amount(U)
    matrix: Stock = reads_amount(U)
    uso: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    exchange: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(0.8 / T, nonnegative=True)
    dock = cycle(rate=capture * patch * matrix * uso,
                 per_cycle=[move(1, patch, docked), spend(1, matrix), spend(1, uso)])
    release = cycle(rate=transit * docked,
                    per_cycle=[move(1, docked, cargo), form(1, matrix), form(1, pair),
                               form(1, coat), form(1, exchange)], publish_extent=True)


matrix = cell.stock(cytosol, "cis_golgi_gm130_grasp65", U)
docked = cell.stock(cytosol, "proctsc_copii_trappii_rab1b_uso1_gm130_grasp65", U)
parts: tuple[Component, ...] = (
    GolgiPair(first=anchor, second=client, pair=matrix),
    P115Capture(patch=charged, matrix=matrix, uso=tether, docked=docked,
                pair=bound, coat=free, exchange=gef, cargo=arrived),
    Access(pool=anchor).named("gm130_interphase_access"),
    Access(pool=client).named("grasp65_golgi_access"),
    Access(pool=matrix).named("gm130_grasp65_access"),
    Access(pool=charged).named("charged_proctsc_access"),
)
start: dict[Stock, Quantity] = {matrix: 0 * U, docked: 0 * U}
