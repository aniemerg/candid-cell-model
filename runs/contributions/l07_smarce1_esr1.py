"""Allocate one BAF57-containing motor to the shared TFF1 footprint.

Q969G3 and PMC126156 report BAF57 and SRC1 recruitment at pS2
and interaction of BAF57 with estrogen receptor and SRC1. Select
the SMARCE1 already in ARID1A-DPF2-BRG1 cBAF, without claiming
variant specificity. Assume SRC1 capture first, then a reversible
motor encounter. Test a local remodeling route into the existing
p300-positive state alongside direct p300 capture. Pool remodeling
and rapid p300 exchange. Order and p300 dependence are hypotheses.

Vary assembled cBAF at fixed SRC1 and active ESR1. TFF1 can hold
the motor away from PRMT5 and global opening. Without ATP the
occupied intermediate can delay p300 entry. Count one receptor
dimer and SRC1 per intermediate and one intact motor when docked.
No new site, bulk opening, acetylation or separate transcript flux.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_esr1 as locus, l07_cbaf_motor as baf
from runs.contributions.l07_auts2 import p300
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_ncoa1 import free
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class Baf57Recruitment(BAF45Binding):
    source = "PMC126156. Borrow SRC1 encounter 1/(U T) and 2 T dwell for each association."


class LocalRemodeling(Component):
    source = (
        "Assume cBAF opening scale 0.4/T at unit ATP and p300. "
        "One effective ATP hydrolysis per successful handoff."
    )
    docked: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    src: Stock = reads_amount(U)
    writer: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(0.4 / (U * U * T), nonnegative=True)
    remodel = cycle(rate=turnover * docked * atp * writer,
                    per_cycle=[move(1, docked, productive), spend(1, writer), form(1, src),
                               form(1, motor), move(1, atp, adp), form(1, pi)], publish_extent=True)


primed = cell.stock(nucleus, "tff1_esr1_src1", U)
docked = cell.stock(nucleus, "tff1_esr1_src1_cbaf", U)
motor = baf.active["a"]
parts: tuple[Component, ...] = (
    Baf57Recruitment(scaffold=locus.bound, partner=free, assembled=primed).named("tff1_add_src1"),
    Baf57Recruitment(scaffold=primed, partner=motor, assembled=docked).named("tff1_add_cbaf"),
    RemodelerAccess(pool=primed).named("tff1_src_access"),
    RemodelerAccess(pool=docked).named("tff1_baf_access"),
    LocalRemodeling(docked=docked, motor=motor, src=free, writer=p300, productive=locus.active,
                    atp=baf.atp_c, adp=baf.adp_c, pi=baf.phosphate_c),
)
start: dict[Stock, Quantity] = {primed: 0 * U, docked: 0 * U}
