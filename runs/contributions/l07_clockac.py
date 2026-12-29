"""Optional SIRT1 promoter cycle partitions active CLOCK:BMAL1.

R-HSA-9961809 and mouse evidence PMID 18075593. Select the already
phosphorylated fraction (BMAL1 S90, CLOCK T451/T461/S440/S441/S446)
of available dimers on entry. No new phosphorylation event. CLOCK
within each bound dimer acetylates its own BMAL1 K538. Assume efficient
CRY recruitment only after acetylation. PER and kinase availability are
implicit in this branch. Use the same rapid nuclear exchange proxy as
l07_clock. This is promoter occupancy, without inferring SIRT1 output.

Offer 0.001 U competent SIRT1 nucleosome sites during a CLOCK pulse.
Compare donor pulses with matched free NAD. Each occupied state holds
a site and dimer unavailable to the PER/CRY and NAMPT allocations.
Only blocked sites additionally reserve CRY. Require CRY release and
SIRT1 deacetylation before acetylated pairs rejoin the free pool.
One activation cycle uses one acetyl-CoA and one NAD, returning CoA,
nicotinamide and acetyl-ADP-ribose. Water and protons buffered.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import protein_turnover as pt
from runs.contributions import l07_clock as c, l07_sirt1 as s
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_k18 import donor, coa
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class ClockSite(NucleosomeContact):
    source = "R-HSA-9961809. Borrow effective 1/(U T) capture and 2 T dwell before acetylation."


class ClockTransfer(Component):
    source = (
        "R-HSA-9961809. Borrow 0.3/T per occupied dimer at unit nuclear "
        "donor from CREBBP. Assume intracomplex transfer and common access."
    )
    occupied: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(0.3 / (U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * occupied * substrate,
        per_cycle=[spend(1, occupied), spend(1, substrate), form(1, modified), form(1, product)],
        publish_extent=True,
    )


class ClockRepression(NucleosomeContact):
    source = "PMID 18075593. Borrow common reader binding rates for one CRY per acetylated pair."


class ClockReset(s.H4K16Turnover):
    source = "PMID 18662547. Borrow SIRT1 H4 clearance kinetics for the mouse-inferred BMAL1 reset."


site = cell.stock(nucleus, "competent_sirt1_nucleosome", U)
occupied = cell.stock(nucleus, "sirt1_clock_bmal1", U)
modified = cell.stock(nucleus, "sirt1_clock_bmal1_k538ac", U)
blocked = cell.stock(nucleus, "sirt1_clock_bmal1_k538ac_cry", U)
start: dict[Stock, Quantity] = {site: 0 * U, occupied: 0 * U, modified: 0 * U, blocked: 0 * U}
capture = ClockSite(reader=c.clock_bmal1, free=site, bound=occupied)
writer = ClockTransfer(occupied=occupied, modified=modified, substrate=donor, product=coa)
block = ClockRepression(reader=c.cry, free=modified, bound=blocked)
reset = ClockReset(
    enzyme=s.sirt1, modified=modified, available=occupied, cofactor=s.nad,
    released=s.nicotinamide, acetyl_product=s.acetyl_adpr,
)
parts: tuple[Component, ...] = (
    capture, writer, block, reset,
    RemodelerAccess(pool=occupied).named("sirt1_clock_access"),
    RemodelerAccess(pool=modified).named("sirt1_clock_ac_access"),
    RemodelerAccess(pool=c.cry).named("clock_cry_access"),
    RemodelerAccess(pool=s.sirt1).named("sirt1_free_access"),
    pt.synthesis(s.sirt1, 0.05 * U / T, source="Replace basal loss at 1 U free nuclear SIRT1."),
    pt.degradation(s.sirt1, 0.05 / T, source="Assume 20 T free lifetime, protected in eNoSC."),
)
