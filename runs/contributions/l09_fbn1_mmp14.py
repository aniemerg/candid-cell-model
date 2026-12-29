"""R-HSA-2514831. PMID 10229672 includes MMP14 in assays
on recombinant fibrillin and isolated microfibrils. Use that
surface protease, excluding the conflicting TMPRSS6 role. Assume
the free alpha5-accessible cohort lies within reach of the membrane.
Compare free decorin and collagenase dimer availability with and
without competition from these sites at fixed MMP14 input.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_mmp14 import monomer
from runs.contributions.l09_fbn1_cut import MicrofibrilDisruption, sites, disrupted
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


# One free surface unit held per site, as assumed for decorin.
# Borrow the FBN1 comparison rates 1/(U T) and 0.2/T.
held = cell.stock(cytosol, "surface_mmp14_fibrillin1_sites", U)
parts: tuple[Component, ...] = (
    MicrofibrilDisruption(free=monomer, substrate=sites, held=held,
                          product=disrupted).named("fbn1_mmp14"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
