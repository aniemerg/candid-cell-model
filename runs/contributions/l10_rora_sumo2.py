"""R-HSA-4719413. At fixed CLOCK promoter input, increasing SUMO2
can prolong RORA occupancy and withhold shared partners from ARNTL.
Count one site and partner set per occupied state and one tag per
marked site. Preserve per-site output like l10_rora's SUMO1 case.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import l07_clock_rore as clock, transcription as tx
from runs.contributions.l07_park7 import pias2a
from runs.contributions.l09_arf import free
from runs.contributions.l09_pias4 import active as pias4
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nr5a1 import pias3
from runs.contributions.l10_senp import senp2
from runs.contributions.l10_sumo2 import charged, mature
from runs.nuclear_inventory import cell, nucleus


class ClockRoraMark(Component):
    source = (
        "PMID 19041634 reports PIAS2-alpha, PIAS3 and PIAS4 promotion "
        "of RORA SUMOylation and SENP2 reversal. Assume alternative "
        "ligases at equal dilute rates. Extend reporter enhancement "
        "to CLOCK via retention until editing. Match ARNTL rates at "
        "1 U ligase and SENP2. This CLOCK target remains conditional."
    )
    second: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    fourth: Stock = reads_amount(U)
    editor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    sumo: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    editing = parameter(0.5 / (U * T), nonnegative=True)
    mark = cycle(rate=transfer * (second + third + fourth) * bound * donor,
                 per_cycle=[move(1, bound, tagged), move(1, donor, discharged)], publish_extent=True)
    release = cycle(rate=editing * editor * tagged,
                    per_cycle=[move(1, tagged, bound), form(1, sumo)], publish_extent=True)


tagged = cell.stock(nucleus, "clock_rore_sumo2_rora", U)
parts: tuple[Component, ...] = (
    ClockRoraMark(second=pias2a, third=pias3, fourth=pias4, editor=senp2,
                  bound=clock.bound, tagged=tagged, donor=charged, discharged=free, sumo=mature),
    Access(pool=clock.bound).named("clock_rore_rora_access"),
    clock.ClockMessage(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                       available=tagged, message=clock.message).named("sumo2_clock_message"),
)
start: dict[Stock, Quantity] = {tagged: 0 * U}
