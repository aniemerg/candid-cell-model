"""Q6NUN9. PMID 21376232 reports direct PARIS association
with the PPARGC1A promoter and reduced transcription. Myoblast
expression data doi:10.1038/s41419-020-2552-7 support the same
direction. Represent a repressed promoter interval by temporarily
removing a free locus from MEF2D-dependent renewal. Exclusion
is functional, with no requirement for overlapping binding sites.
Do not remove engaged coactivators or already made transcripts.

Compare new PGC-1alpha and free MEF2D at matched active seed and
different competent nuclear PARIS pools. Count free, repressed
and MEF2D-occupied loci. Closed repressor input over the pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_ppargc1a import locus
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


free = cell.stock(nucleus, "competent_znf746", U)
held = cell.stock(nucleus, "znf746_ppargc1a", U)
parts: tuple[Component, ...] = (
    Access(pool=locus).named("ppargc1a_locus_access"),
    # Assume 1 T unit capture and 2 T residence as for KLF10.
    CapPartner(cap=locus, partner=free, occupied=held,
               association=1 / (U * T)).named("znf746_ppargc1a"),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
