"""R-HSA-9920716, PMID 18075593. CLOCK acetylates its paired BMAL1.

Apply mouse K538 dependence to the CLOCK arm of the CRY1 promoter.
Assume a competent hyperphosphorylated subset and transfer after
coactivator release. No equivalent intrinsic transfer assigned to NPAS2.
CRY1 binding traps the modified footprint, delaying reset by SIRT1.
PER and kinase availability are implicit for this recognition step.

Compare equal CRY1 with limiting and ample acetyl-CoA. Include modified
and blocked states twice in CLOCK and once in promoter totals. Assume
one acetylated BMAL1 per pair for this effective blockade and count
one CRY1 in blocked. One reset consumes NAD and exports the transferred
acetyl group in acetyl-ADP-ribose, returning a dimer eligible for reuse.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l07_cry1 as branch, l07_clockac as ac, l07_sirt1 as s
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


modified = cell.stock(nucleus, "cry1_promoter_clock_bmal1_k538ac", U)
parts: tuple[Component, ...] = (
    ac.ClockTransfer(occupied=branch.clock_docked, modified=modified, substrate=ac.donor,
                     product=ac.coa).named("cry1_clock_acetylate"),
    branch.Cry1Block(scaffold=modified, partner=branch.client, assembled=branch.blocked),
    RemodelerAccess(pool=modified).named("cry1_k538ac_access"),
    ac.ClockReset(enzyme=s.sirt1, modified=modified, available=branch.clock_docked,
                  cofactor=s.nad, released=s.nicotinamide,
                  acetyl_product=s.acetyl_adpr).named("cry1_bmal1_reset"),
)
start: dict[Stock, Quantity] = {modified: 0 * U}
