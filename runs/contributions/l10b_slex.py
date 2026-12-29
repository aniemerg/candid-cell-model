"""Fucose on a sialylated type 2 end makes sialyl Lewis X, not Lewis X.

R-HSA-9605682, "FUT3,5,6,7 transfers Fuc to Type 2 MSGG to form sLeX", in
Lewis blood group biosynthesis, with FUT6 (P51993) as the selected
catalyst. The acceptor is a type 2 LacNAc end that already carries alpha2,3
sialic acid, and the alpha1,3 fucose goes onto its GlcNAc.

What this adds. l02_fut6 already runs FUT6, but on the other acceptor: it
states "accessible unsialylated type 2 LacNAc ends" and makes Lewis X. The
sialylated end exists in this cell and nothing fucosylates it.
l11_st8sia3 owns glycopeptide_23_sialyl_lacnac, the Golgi glycopeptide
primed by ST3GAL4, and gives it two fates, a second alpha2,8 sialic acid
from ST8SIA3 and exit from the Golgi. This reaction is its third, and the
branch is the point: one enzyme pool with two acceptors, one acceptor with
three fates.

What another component sees. Every sLeX made is one terminus that
l11_st8sia3's ST8SIA3 does not extend to the disialyl form and does not
export, so its disialyl-LacNAc, its secreted mono and its secreted
disialyl glycopeptide all fall, and with them the CMP-Neu5Ac that the
second sialylation would have spent and the CMP returned to SLC35A1
antiport. On the donor side each transfer takes one GDP-fucose from the
luminal pool of l02_fut8 and returns GDP to CANT1 turnover, through the
same two-equivalents-per-T allocation l02_fut6 declared across FUT6 and
FUT8, so making sLeX competes directly with Lewis X on the unsialylated
ends and with core fucosylation. The enzyme is l02_fut6's own FUT6 pool
with its existing synthesis and degradation, so changing FUT6 supply now
moves both products at once.

Conditional on cell state. The rate is proportional to the primed
sialylated acceptor, which l11_st8sia3 starts at zero and produces only
when ST3GAL4 is supplied, and to the FUT6 pool and the luminal donor. With
no alpha2,3 priming there is no sLeX however much fucosyltransferase is
present, which is the ordering the pathway asserts.

Evidence, all PMIDs verified at NCBI
- PMID 8207002 (Natsuka et al., J Biol Chem 1994;269:16789-94): a human
  leukocyte alpha1,3-fucosyltransferase, FUT7, capable of synthesizing the
  sialyl Lewis x determinant. Used for the molecular form: fucose onto the
  GlcNAc of an already sialylated type 2 end.
- PMID 1520296 (Koszdin and Bowen, Biochem Biophys Res Commun
  1992;187:152-7):
  a human alpha1,3-fucosyltransferase that forms the E-selectin ligand.
  Context for what the product is, not modelled here.
- PMID 1977660 (Kukowska-Latallo et al., Genes Dev 1990;4:1288-303) and
  PMID 1740457 (Weston et al., J Biol Chem 1992;267:4152-60): FUT3 and
  FUT5, syntenic and homologous but with distinct acceptor specificities.
  This is why the four enzymes are not pooled: FUT6 alone is modelled, the
  catalyst the event selects, and no claim is made that the others carry
  the same flux in the same cell.
- Niu et al., PMID 35579278, is not applicable here: the event's packet
  carries no copy number for FUT6, and l02_fut6 already sets the enzyme
  amount and its turnover.

Measured, borrowed, assumed
- Measured: that a human alpha1,3-fucosyltransferase acts on a sialylated
  type 2 acceptor to give sialyl Lewis X (PMID 8207002).
- Borrowed: the 1/(U^2 T) one-site transfer law of l02_fut6's own
  LewisXTransfer, itself matched to FUT8, with one donor per site and the
  catalyst retained; the Golgi donor allocation of l02_fut6; the enzyme
  amount, supply and loss of l02_fut6.
- Assumed: that FUT6 works on the sialylated end at the same specific
  activity as on the unsialylated one. The cited work establishes the
  activity but no human kcat for this acceptor was found, and the enzymes
  of this family are known to differ in acceptor preference, so this is
  the replaceable number here. Raising or lowering it moves sLeX against
  the disialyl and exported forms, which is the comparison to run.
- Assumed: the alpha2,3-sialylated glycopeptide of l11_st8sia3 stands for
  the event's type 2 sialylated acceptor. The event's own name says MSGG,
  a glycolipid-series acceptor; this cell carries the equivalent terminus
  on a glycopeptide and not on that lipid, so the terminus is reused
  rather than a second sialylated acceptor pool declared for it. The
  linkage and the fucosylated position are the same.
- Not attempted: export of the sLeX glycopeptide and selectin binding.
  The product is a terminal Golgi pool here; l11_st8sia3's exit applies to
  its own two states and this one is not forced through it. Sulfation to
  6-sulfo sLeX and the FUT3, FUT5 and FUT7 contributions are each their own
  event.

Change made in another owner's file. l11_st8sia3's primed acceptor was
already spent by two components, its ST8SIA3 extension and its exit, with
no sharing policy of its own, and this reaction is a third. One policy,
declared with the stock in its owner's file, using the TerminalAccess
component already defined there. No import of this module is added there,
so nothing points back here.

Material. One glycopeptide terminus passes from the sialylated state to
the sialyl Lewis X state, carrying its sialic acid with it, and one
GDP-fucose becomes one GDP. Nothing is created or destroyed here and the
enzyme is read and retained.

Comparison, once execution returns: with ST3GAL4 supplied in l11_st8sia3,
follow the primed acceptor, the disialyl form, both secreted forms, sLeX,
Lewis X, the luminal GDP-fucose and GDP, first with FUT6 at its l02_fut6
amount and then with it raised, and check that sLeX rises only while the
other fates of the primed terminus fall by the same count.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_fut6 import LewisXTransfer, active as fut6
from runs.contributions.l02_fut8 import gdp, lumen
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l11_st8sia3 import mono as primed


class SialylLewisXTransfer(LewisXTransfer):
    source = (
        "Reactome R-HSA-9605682 with PMID 8207002: an alpha1,3 "
        "fucosyltransferase adds fucose to the GlcNAc of an alpha2,3 "
        "sialylated type 2 LacNAc end, giving sialyl Lewis X. FUT6 is the "
        "catalyst the event selects; FUT3, FUT5 and FUT7 differ in acceptor "
        "preference (PMID 1977660, PMID 1740457) and are not pooled with it. "
        "Reuse l02_fut6's own 1/(U^2 T) one-site transfer law, one GDP-fucose "
        "per site from the shared Golgi allocation, GDP returned, and the "
        "enzyme retained. Equal specific activity on the sialylated and "
        "unsialylated acceptors is assumed and is the replaceable number."
    )


# One new state: the fucosylated, sialylated terminus. The enzyme belongs to
# l02_fut6, the donor and GDP to l02_fut8, and the primed acceptor, its
# starting amount and now its sharing policy to l11_st8sia3.
slex = golgi_stock("sialyl_lewis_x_glycopeptide")
parts: tuple[Component, ...] = (
    SialylLewisXTransfer(active=fut6, site=primed, product=slex,
                         donor=lumen, released=gdp).named("l10b_fut6_slex_transfer"),
)
start: dict[Stock, Quantity] = {slex: 0 * U}
