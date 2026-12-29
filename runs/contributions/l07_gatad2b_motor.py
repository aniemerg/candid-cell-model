"""Q8WXI9. PMC9545347 reports GATAD2B association with CHD4 and
CDK2AP1. Its HEK293 affinity purifications give an approximately
2:1:2 MBD:CHD:CDK2AP1 average. Do not impose that average on
each particle. Select one occupied MBD3-GATAD2B bridge, one motor
and one CDK2AP1 unit interpreted here as a dimer. Remaining bridges
can lack motor. Use the existing 2:2:4 MTA-HDAC-RBBP core.

At fixed CHD4 compare GATAD2B availability. Follow remaining
GATAD2A-associated motor for TCF19 repression of hepatic FBP1
and Pol II accessibility. No direct GATAD2B preference for that
promoter assumed. Each new state holds one bridge and associated
partners. Count a docking slot only while localized. Retain common
K9/K27 erasure with acetate release. Each closure consumes four ATP.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_chd4_nurd as m
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


assembled = cell.stock(nucleus, "chd4_cdk2ap1_mbd3_gatad2b_nurd", U)
localized = cell.stock(nucleus, "localized_chd4_mbd3_gatad2b", U)
# Equal effective assembly and docking scales to isolate adaptor supply.
parts: tuple[Component, ...] = (
    m.Chd4Assembly(available=m.bridged["mbd3_b"], mbd=m.chd4, gatad=m.partner,
                   bound=assembled).named("gatad2b_motor_capture"),
    RemodelerAccess(pool=assembled).named("gatad2b_motor_access"),
    m.NuRDTargeting(reader=assembled, free=m.sites, bound=localized).named("gatad2b_motor_dock"),
    m.hydrolysis(assembled),
    m.hydrolysis(localized),
    m.Chd4Closure(enzyme=localized, accessible=ac.opened, occluded=ac.closed,
                  atp=m.atp_c, adp=m.adp_c, pi=m.phosphate_c).named("gatad2b_motor_closure"),
)
start: dict[Stock, Quantity] = {assembled: 0 * U, localized: 0 * U}
