"""Q8WUX9. PMID 32494070 supports LEM2-CHMP7 coassembly and
PMID 26040712 links ESCRT-III and spastin during late anaphase.
Count one eligible spindle junction per LEM2-positive opening in
a separate supplied cohort. Use cytosol for the still accessible
mitotic membrane surface. Compare phagophore closure and endosomal
sorting at fixed ESCRT-III while varying CHMP7. Bulk hepatocyte
counts do not determine mitotic CHMP7 recruitment.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_spast import active, ends, atp_c, adp_c, phosphate_c
from runs.contributions.l11_vps4a import free, enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EnvelopeClosure(Component):
    source = (
        "One CHMP7 assembly equivalent and one mobile ESCRT-III "
        "patch per site. Assume sequential 1 T encounters at unit "
        "partners, rapid spastin recruitment via implicit IST1 and "
        "one ATP work unit for each severing and VPS4A reset as in "
        "l09_spast and l09_phagophore. Buffer water and protons."
    )
    opening: Stock = reads_amount(U)
    chmp7: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    cleared: Stock = reads_amount(U)
    ends: Stock = reads_amount(U)
    vps4: Stock = reads_amount(U)
    sealed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    # Patch recruitment has its own constant, equal to association, so
    # the CHMP4B-resolved route of l05_chmp4b can replace this lumped
    # step alone. Set it to zero for that comparison, as severing is
    # zeroed for the resolved IST1 step of l12_ist1_spast.
    recruitment = parameter(1 / (U * T), nonnegative=True)
    severing = parameter(1 / (U * U * T), nonnegative=True)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    initiate = cycle(rate=association * opening * chmp7,
                     per_cycle=[move(1, opening, ring), spend(1, chmp7)])
    recruit = cycle(rate=recruitment * ring * patch,
                    per_cycle=[move(1, ring, occupied), spend(1, patch)])
    cut = cycle(rate=severing * occupied * motor * atp,
                per_cycle=[move(1, occupied, cleared), form(2, ends), move(1, atp, adp), form(1, pi)])
    close = cycle(rate=turnover * cleared * vps4 * atp,
                  per_cycle=[move(1, cleared, sealed), form(1, chmp7), form(1, patch),
                             move(1, atp, adp), form(1, pi)], publish_extent=True)


opening, chmp7, ring, occupied, cleared, sealed = (
    cell.stock(cytosol, name, U) for name in (
        "lem2_spindle_openings", "accessible_chmp7", "lem2_chmp7_spindle_ring",
        "escrt_spindle_ring", "escrt_cleared_opening", "sealed_lem2_sites",
    )
)
# Add opening, ring and occupied to the junction balance. Occupied
# and cleared retain patch and CHMP7. Ring retains only CHMP7.
parts: tuple[Component, ...] = (
    EnvelopeClosure(opening=opening, chmp7=chmp7, ring=ring, patch=free, occupied=occupied,
                    motor=active, cleared=cleared, ends=ends, vps4=enzyme, sealed=sealed,
                    atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (opening, chmp7, ring, occupied, cleared, sealed)}
