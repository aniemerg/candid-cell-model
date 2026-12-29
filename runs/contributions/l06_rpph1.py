"""CPX-2877, PMID 30454648 human RNase P. One H1 catalytic RNA
per nuclear enzyme. PMC12193147 describes RPPH1 type 3 transcription.
Reuse U6 SNAPc and both Pol III variants. Borrow their effective 0.5 T
completion interval including folding for this short RNA. Assume
permissive BRF2 and equal polymerase access. No Pol II output resolved.

Reassign some l06_pop1.p_core to RNA-deficient partner sets, including
two RPP30 and one RPP14/POP5 each. Addition of H1 precedes POP1 here
as an illustrative assembly order. Count H1 in every downstream RNase
P core. POP1 remains shared with MRP. This creates competing demand
for polymerase during production of the pre-tRNAs whose leader removal
uses the assembled enzyme. Hepatocyte totals do not fix active amounts.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_snapc5 as snap, l06_pop1 as core
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class H1Transcription(snap.U6Transcription):
    source = "Borrow U6 unit capture and completion. Each occupied site retains one SNAPc."


class H1Assembly(core.Pop1Recruitment):
    source = "Use the POP1 1/(U T) law to incorporate one RNA via the protein port."


site, occupied, g, gl, rna, partners = (cell.stock(nucleus, key, U) for key in (
    "rpph1_promoter", "snapc_rpph1", "rpph1_pol3g", "rpph1_pol3gl",
    "unassembled_rpph1", "rnase_p_before_h1_pop1_rpp38_p3_rpp40",
))
parts: tuple[Component, ...] = (
    Access(pool=snap.snap).named("shared_snapc_access"),
    snap.SnapPromoter(snap=snap.snap, site=site, occupied=occupied).named("rpph1_snapc"),
    *(H1Transcription(free=polymerase, template=occupied, engaged=engaged,
                      opened=snap.ac.opened, closed=snap.ac.closed, precursor=rna).named(name)
      for polymerase, engaged, name in (
          (snap.pol.pol3g, g, "rpph1_g"), (snap.gl.free, gl, "rpph1_gl"),
      )),
    H1Assembly(protein=rna, partners=partners, loaded=core.p_core),
)
# Optional promoter allocation. Count engaged promoters with bound SNAPc.
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, occupied, g, gl, rna, partners)}
