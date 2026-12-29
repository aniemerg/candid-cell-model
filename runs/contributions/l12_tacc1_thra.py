"""O75410. PMID 20078863 links TACC1 to nuclear TR retention
and ligand-dependent TRalpha activity in cell models. Follow
THRA1 delivery to positive TREs before SUMO1 and T3 capture,
in competition with the shuttling THRB cohort for nuclear TACC1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l04_tacc1 import scaffold
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_thra import waiting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class AlphaRetention(Component):
    source = (
        "Assume 1 T shuttling as for THRB. TACC1 holds THRA1 "
        "against export until release or TRE docking. Assume equal "
        "1/T docking from both nuclear states with excess TRE and "
        "RXR. Keep T3 binding after SUMO transfer in l10_thra."
    )
    outside: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    tether: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    seated: Stock = reads_amount(U)
    transport = parameter(1 / T, nonnegative=True)
    docking = parameter(1 / T, nonnegative=True)
    enter = flow(source=outside, target=mobile, rate=transport * outside)
    leave = flow(source=mobile, target=outside, rate=transport * mobile)
    direct = flow(source=mobile, target=seated, rate=docking * mobile)
    handoff = cycle(rate=docking * held,
                    per_cycle=[move(1, held, seated), form(1, tether)], publish_extent=True)


outside = cell.stock(cytosol, "mobile_thra1", U)
mobile = cell.stock(nucleus, "mobile_thra1", U)
held = cell.stock(nucleus, "tacc1_thra1", U)
parts: tuple[Component, ...] = (
    Access(pool=scaffold).named("tacc1_receptor_access"),
    Access(pool=mobile).named("mobile_thra1_access"),
    Access(pool=held).named("retained_thra1_access"),
    CapPartner(cap=mobile, partner=scaffold, occupied=held,
               association=1 / (U * T)).named("tacc1_thra1_capture"),
    AlphaRetention(outside=outside, mobile=mobile, tether=scaffold, held=held, seated=waiting),
)
# Replace prepositioned THRA1 with outside. Compare early CBP capture
# across THRB inputs. Count both held isoforms in the TACC1 balance.
start: dict[Stock, Quantity] = {outside: 0 * U, mobile: 0 * U, held: 0 * U}
