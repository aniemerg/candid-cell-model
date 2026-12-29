"""Reactome R-HSA-9816153 and R-HSA-9816148. Ma et al. Fig 5
(PMC2845545) link MYC family occupancy to MIR9-3 expression in human
cell lines. Supply a competent nuclear MYC or MYCN cohort only in
that context. Pool these alternatives, separate from disposal-bound
phospho-MYC. Borrow MNT-MAX dimer and site kinetics, allow 2/T MAX
access and a 0.001 U accessible locus from background Pol II weight.
Here occupancy activates. Assume canonical processing at let-7 rates
(1 T steps with unit partners), efficient export and one loadable
miR-9 guide per duplex. Flanks, loop and passenger leave accounting.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs import accessibility as ac
from runs.contributions import l04_mnt as mnt, l04_dicer as dicer, transcription as tx
from runs.contributions.l04_lin28b import processor
from runs.contributions.l05_mir9 import guide
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Mir9Occupancy(mnt.MNTRepression):
    source = __doc__


class Mir9Maturation(Component):
    source = __doc__
    partner: Stock = reads_amount(U)
    primary: Stock = reads_amount(U)
    cropper: Stock = reads_amount(U)
    hairpin: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    processing = parameter(1 / T, nonnegative=True)
    access = share(partner, capacity=ceiling * partner, grant=proportional)
    crop = cycle(rate=activity * cropper * primary,
                 per_cycle=[spend(1, primary), form(1, hairpin)])
    bind = cycle(rate=activity * hairpin * enzyme,
                 per_cycle=[spend(1, hairpin), spend(1, enzyme), form(1, bound)])
    release = cycle(rate=processing * bound,
                    per_cycle=[spend(1, bound), form(1, mature), form(1, enzyme)],
                    publish_extent=True)


factor = cell.stock(nucleus, "mir9_competent_myc_family", U)
dimer = cell.stock(nucleus, "myc_family_max", U)
vacant = cell.stock(nucleus, "mir9_3_available", U)
occupied = cell.stock(nucleus, "mir9_3_myc_max", U)
primary = cell.stock(nucleus, "pri_mir9_3", U)
hairpin = cell.stock(cytosol, "pre_mir9_3", U)
bound = cell.stock(cytosol, "dicer1_pre_mir9_3", U)
parts: tuple[Component, ...] = (
    Mir9Occupancy(factor=factor, partner=mnt.max_free, dimer=dimer,
                  open_site=vacant, blocked=occupied),
    # One policy for the MYC-family:MAX dimer, spent here and by the NCL
    # intron (l07_ncl_myc), the ODC1 E-box (l07_max_odc1) and the CDC25A
    # element (l06_cdc25a_myc). Borrow the MNT-MAX dimer ceiling.
    Access(pool=dimer).named("myc_family_max_access"),
    degradation(factor, 0.1 / T, source="Assume 10 T free lifetime for a finite input pulse."),
    mnt.MNTTemplate(productive=ac.productive, actb=tx.actb_available,
                    aldh2=tx.aldh2_available, available=occupied, message=primary).named("mir9_3_tx"),
    Mir9Maturation(partner=mnt.max_free, primary=primary, cropper=processor,
                   hairpin=hairpin, enzyme=dicer.active, bound=bound, mature=guide),
)
start: dict[Stock, Quantity] = {
    factor: 0 * U, dimer: 0 * U, vacant: 0.001 * U, occupied: 0 * U,
    primary: 0 * U, hairpin: 0 * U, bound: 0 * U,
}
