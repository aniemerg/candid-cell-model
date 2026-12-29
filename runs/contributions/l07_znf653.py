"""An AF2 competition model for ZIP67 on the SF1 reporter.

Q96CK0, PMID 12920234 supports SF1 binding and reporter repression
and proposes p160 competition. Choose unmodified NCOA1 as the p160
alternative. Transfer to the existing CYP19A1 reporter is conditional.
Use the same effective footprint for DAX1 exclusion without inferring
direct DAX1 competition at AF2. Assign NCOA1-bound sites the existing
unmasked output. Occupancy protects against masking, without assigning
a second catalytic activity or inferring a native hormone output.

At fixed SF1 and NCOA1 vary ZIP67. Follow reporter RNA and the NCOA1
left for ESR1-dependent H3 acetylation. Each new footprint holds one
site and one SF1, with one ZIP67 or NCOA1. No new transcription weight.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l04_nr0b1 as sf, l07_ncoa1 as src, transcription as tx
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class ZipContact(sf.DAXMask):
    source = "PMID 12920234. Assume equal 1/(U T) binding and 2 T lifetime for both contacts."


zip67, silent, productive = (
    cell.stock(nucleus, k, U) for k in ("free_znf653", "cyp19a1_sf1_zip67", "cyp19a1_sf1_ncoa1")
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (zip67, silent, productive)}
parts: tuple[Component, ...] = (
    pt.synthesis(zip67, 0 * U / T, source="Optional ZIP67 nuclear pulse."),
    pt.degradation(zip67, 0.05 / T, source="Match NCOA1 free 20 T lifetime."),
    RemodelerAccess(pool=zip67).named("zip67_access"),
    ZipContact(repressor=zip67, exposed=sf.bound, masked=silent).named("sf1_zip67"),
    ZipContact(repressor=src.free, exposed=sf.bound, masked=productive).named("sf1_src1"),
    sf.AromataseReporter(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                         available=productive, message=sf.rna).named("sf1_src1_reporter"),
)
