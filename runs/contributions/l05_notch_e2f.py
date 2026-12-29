"""R-HSA-4395231 and PMID 21875955. Use E2F3-DP1 as one
alternative dimer. Transfer promoter binding and positive direction
only to a competent pulse. Assume mutually exclusive use of the
effective promoter footprint with the cyclin D1 route, without a
claim of overlapping DNA contacts. Borrow l07_e2f masking and
l07_cdh1 occupied transcription at small site weights. Both routes
deliver the same precursor. Include occupied and RB1-masked sites
in the promoter total. Compare CDC6 output at fixed free plus
promoter-bound E2F3-DP1 and follow NOTCH1 message into translation.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l05_notch1 as notch, l07_e2f as e, transcription as tx
from runs.contributions.l07_cdh1 import OccupiedCadherin
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


active = cell.stock(nucleus, "notch1_e2f3_dp1", U)
masked = cell.stock(nucleus, "notch1_e2f3_dp1_rb1", U)
parts: tuple[Component, ...] = (
    Access(pool=e.factor).named("e2f3_dp1_access"),
    Access(pool=notch.vacant).named("notch1_promoter_access"),
    e.E2FOccupancy(factor=e.factor, available=notch.vacant, opened=ac.opened,
                   closed=ac.closed, active=active, rb=e.rb1, masked=masked).named("notch1_e2f"),
    OccupiedCadherin(bound=active, opened=ac.opened, closed=ac.closed, productive=ac.productive,
                     actb=tx.actb_available, aldh2=tx.aldh2_available,
                     rna=notch.precursor).named("notch1_e2f_output"),
)
start: dict[Stock, Quantity] = {active: 0 * U, masked: 0 * U}
