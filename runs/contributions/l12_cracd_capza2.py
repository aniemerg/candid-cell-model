"""UPB-P47755-Q6ZU35, UPB-P47756-Q6ZU35. CRACD holds soluble CapZ off barbed ends.

PMID 30361697 (Jung et al. 2018, Nat Cell Biol 20:1303; intestinal
epithelial cells and purified proteins). CRAD, now CRACD, binds capping
protein and inhibits its capping, which favors actin polymerization
and supports the cadherin, catenin and actin complex. PMID 15850461 is
the CapZIP record already used by l12_rcsd1. PMID 19922875 is not used.

Hold the soluble CAPZA2:CAPZB dimer of l12_capza2 on mobile CRACD.
A held dimer cannot take a vacant barbed end, so l12_capg ends stay
open longer for the formin and Ena/VASP routes that extend them and
for CapG. Compare cap occupancy and ACTB addition at open ends as
CRACD varies at matched CAPZA2 and CAPZB. CRACD is a closed epithelial
cohort, absent by default.

The same record reports CRACD with CAPZB, the chain common to both
dimers. CapZ is an obligate alpha:beta pair, so take the contact to
reach the CAPZA1:CAPZB dimer of l01_capza1 as well, with equal
affinity assumed. Alpha isoform preference is not established. A held
CAPZA1 dimer is also unavailable to CapZIP in l12_rcsd1 and to
twinfilin. Whether CRACD removes a cap already on an end is unknown
here, not zero. No change to catenin signaling is inferred.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_capza1 import dimer as dimer_one
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_capza2 import dimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CappingInhibition(TransContact):
    source = (
        "PMID 30361697, qualitative. No affinity was taken from it. "
        "Assumed on the illustrative U, T scale: one CRACD per soluble "
        "CapZ dimer of either alpha form, with the 1/(U T) capture and "
        "0.5/T escape that l12_rcsd1 uses for CapZIP on the CAPZA1 "
        "dimer. Only soluble dimer is bound. Capped ends release at "
        "their own 0.25/T first."
    )


free = cell.stock(cytosol, "mobile_cracd", U)
held = cell.stock(cytosol, "cracd_capza2_capzb", U)
held_one = cell.stock(cytosol, "cracd_capza1_capzb", U)
parts: tuple[Component, ...] = (
    CappingInhibition(receptor=free, sites=dimer, occupied=held).named("l12_cracd_capza2_hold"),
    CappingInhibition(receptor=free, sites=dimer_one, occupied=held_one).named("l12_cracd_capza1_hold"),
    # Two dimers now draw on mobile CRACD. One policy, here with its owner.
    Access(pool=free).named("l12_mobile_cracd_access"),
)
# Each held state counts one CRACD and one of each CapZ chain. Measured
# hepatocyte values (PMID 35579278: CAPZA2 7.39e5 copies per cell. PMID
# 29449567: CAPZA2 74.4 and 77.0 h, CAPZB 71.5 and 73.0 h) are whole-cell
# and interphase. As in l12_capza2 they set no amount or rate on this scale.
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U, held_one: 0 * U}
