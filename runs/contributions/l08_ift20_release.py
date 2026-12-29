"""Exchange a Golgi IFT20 cohort with a finite pool of anchored TRIP11.

Reactome R-HSA-5617828, Follit et al. 2008. Assume one IFT20 docking
opportunity per ARF1-anchored GRAB equivalent. Occupancy keeps that
anchor resident until cargo leaves, a timing hypothesis. Count occupied
once each in ARF1, TRIP11 and IFT20 totals. Compare equal occupied
pulses at different release rates and follow free ARF1 and COPI capture.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l11_trip11 import anchored
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GolgiIft20Release(Component):
    source = (
        "Assume a stable cohort during redistribution and match the 1 T "
        "TRIP11 residence scale. Release IFT20 without changing ARF1 "
        "nucleotide state. The existing TRIP11 owner handles detachment."
    )
    occupied: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    release = parameter(1 / T, nonnegative=True)
    detach = cycle(rate=release * occupied,
                   per_cycle=[move(1, occupied, anchor), form(1, mobile)], publish_extent=True)


occupied = cell.stock(cytosol, "golgi_trip11_arf1_gtp_ift20", U)
mobile = cell.stock(cytosol, "mobile_ift20", U)
route = GolgiIft20Release(occupied=occupied, anchor=anchored, mobile=mobile)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {occupied: 0 * U, mobile: 0 * U}
