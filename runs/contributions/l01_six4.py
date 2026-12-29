"""Resolve the SIX4-dependent branch on existing MYOG templates.

Compare MYOG translation and MIR206 occupancy at fixed HIRA, CHD2
and MYOD1:TCF12. Include both new states in deposited H3.3 and
promoter balances. Both hold SIX4 and only the dual state holds
MyoD dimer. Feed the common message with its existing decay owner.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l05_mir206 import myod
from runs.contributions.l07_myog import primed
from runs.contributions.l07_myogenin import MyogenicSite, MyogenicOutput, message
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class SixFourOccupancy(MyogenicSite):
    source = (
        "PMC2978361 MYOG promoter reporter, cooperation of SIX4 with "
        "MyoD depends on cognate sites. Transfer to primed human MYOG "
        "as ordered MEF3 then E-box occupancy, assuming 1/(U T) binding "
        "and 0.5/T release at each stage. Use the same Pol II output "
        "per competent promoter as in l07_myogenin."
    )


free, bound, dual = (cell.stock(nucleus, name, U) for name in
    ("available_six4", "myog_h33_six4", "myog_h33_six4_myod"))
parts: tuple[Component, ...] = (
    SixFourOccupancy(free=free, vacant=primed, bound=bound,
                     opened=ac.opened, closed=ac.closed).named("six4_mef3"),
    SixFourOccupancy(free=myod, vacant=bound, bound=dual,
                     opened=ac.opened, closed=ac.closed).named("six4_myod"),
    MyogenicOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                   available=dual, message=message).named("six4_myog_tx"),
    Access(pool=primed).named("myog_primed_access"),
    Access(pool=bound).named("myog_six4_access"),
    Access(pool=free).named("six4_access"),
    synthesis(free, 0 * U / T, source="Optional myogenic SIX4 nuclear pulse."),
    degradation(free, 0.1 / T, source="Borrow free myogenin lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U, dual: 0 * U}
