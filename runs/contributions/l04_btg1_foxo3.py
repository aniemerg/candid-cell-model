"""FOXO3 drives BTG1, which binds PRMT1 and raises arginine methylation.

Reactome R-HSA-9620915 (release 99): BTG1 gene expression is
stimulated by FOXO3. Its one reference (PMID 25843800) reports that
FOXO3 knockdown suppresses erythroid differentiation and does not
itself study the BTG1 promoter, so the direct evidence used here is
the earlier work it rests on:
- Bakker et al. 2004 (J Cell Biol 164:175, PMID 14734530), human and
  mouse erythroid progenitors: FoxO3a expression and nuclear
  accumulation rise during erythroid differentiation, BTG1 is a
  FoxO3a target gene, and promoter studies indicated BTG1 as a
  direct target of FoxO3a. Expression of BTG1 blocked the outgrowth
  of erythroid colonies, which required the BTG1 domain that binds
  protein arginine methyltransferase 1, increased arginine
  methylation coincided with BTG1 expression, and inhibiting
  methyltransferase activity blocked erythroid maturation.
- Bakker et al. 2007 (Mol Cell Biol 27:3839, PMID 17353275) extends
  the differential regulation of FoxO3a target genes in
  erythropoiesis.
Neither gives an occupancy, a fold change for the promoter or a rate.

Reused stocks, no new supply of partners. Nuclear available FOXO3 is
the pool of l04_foxo3, which its YWHAZ export, the catalase response,
the PAX7 site, the CDKN1A and RBL2 promoters, the SMAD3 trimer and
the acetylation route of l04_foxo3_acetyl all draw on, with its one
policy in l01_pax7. Active nuclear PRMT1 sites are the optional pool
of l07_prmt1, which H2AR11 binding and the H4R3me1 capture of
l07_prmt1_finish draw on, with its one policy in l07_h2ar11. The
monomethylated H4R3 intermediate and the asymmetric product are that
module's, as are the SAM and SAH pools of l07_kmt2a.

Model, for an optional erythroid context. Supply 0.001 U of BTG1
promoter equivalents, the background locus weight used elsewhere,
inert without FOXO3. One free FOXO3 takes the promoter, the occupied
promoter takes the l04_mnt completion share, the message decays
through the shared route and is translated on shared ribosomes into
a new free BTG1 pool. BTG1 then pairs reversibly with an active
PRMT1 site, the domain contact the paper makes necessary, and the
pair carries an H4R3me1 to me2a transfer of its own at twice the
free-enzyme coefficient. That instantiates the TypeITransfer class
l07_prmt1 defined for a PRMT1-first route and left unused.

What changes. The BTG1 route gives FOXO3 a second antiproliferative
output beside CDKN1A: every promoter it occupies here is one FOXO3
withheld from the CDKN1A and RBL2 sites, from CAV1, from the SMAD3
trimer and from CBP-dependent acetylation. Downstream, each pair
withdraws one PRMT1 site from H2AR11 monomethylation and from the
H4R3me1 capture of l07_prmt1_finish, while adding a faster route to
the same asymmetric product, so total arginine methylation rises
with BTG1 even as the capture route slows: the coincidence of BTG1
expression with higher arginine methylation that the paper reports.
Both routes draw the same SAM as every other methyltransferase.
Sum vacant and occupied for promoters, and free and paired for BTG1.

Assumed. One FOXO3 per promoter and one BTG1 per PRMT1 site, with
the open-dependent 1/(U T) encounter and 2 T residence used for
other promoters and nuclear pairs. The doubling of the transfer
coefficient is a direction from the measured coincidence, not a
measured ratio, and a 10 T lifetime for free BTG1 follows other free
nuclear factors; paired BTG1 is exempt. The erythroid colony and
maturation results are context, not rates. BTG1 also binds the
CNOT7 and CNOT8 deadenylases that l04_tob1 and l04_cnot8 supply for
TOB1; that competition is not represented here, unknown rather than
zero. PRMT1 and FOXO3 both start absent, so nothing changes in the
default cell. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_foxo3 import foxo3
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l07_prmt1 import TypeITransfer, active, asymmetric, mono
from runs.contributions.l07_kmt2a import sah, sam
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Btg1Site(PromoterBinding):
    source = (
        "R-HSA-9620915; PMID 14734530: promoter studies indicate BTG1 "
        "as a direct FoxO3a target. One FOXO3 per promoter. Borrow the "
        "open-dependent 1/(U T) encounter and 2 T residence. No "
        "measured affinity or fold change."
    )


class Btg1Output(MNTTemplate):
    source = (
        "PMID 14734530 for direction only. Occupied promoters take the "
        "l04_mnt completion share, with rapid processing and export."
    )


class Btg1PrmtContact(CapPartner):
    source = (
        "PMID 14734530: the antiproliferative effect of BTG1 required "
        "the domain that binds PRMT1. One BTG1 per active PRMT1 site. "
        "Assume the 1/(U T) encounter and 2 T residence of other "
        "nuclear pairs; the contact is measured, the rate is not."
    )


class ActivatedTransfer(TypeITransfer):
    source = (
        "PMID 14734530: increased arginine methylation coincided with "
        "BTG1 expression, and blocking methyltransferase activity "
        "blocked maturation. Assume twice the 0.25/(U² T) free-enzyme "
        "coefficient for the BTG1-bound site, a direction and not a "
        "measured ratio. One SAM per transfer, the pair retained."
    )


vacant, occupied, btg1, pair = nuclear_states = tuple(cell.stock(nucleus, key, U) for key in (
    "btg1_promoter", "btg1_promoter_foxo3", "free_btg1", "btg1_prmt1",
))
message, inactive, engaged = cytosolic_states = tuple(cell.stock(cytosol, key, U) for key in (
    "btg1_mrna", "btg1_inactive_mrna", "btg1_ribosomes",
))
# FOXO3 keeps its one policy in l01_pax7, the PRMT1 sites theirs in
# l07_h2ar11, the H4R3me1 intermediate its own in l07_prmt1 and SAM its
# own in l07_kmt2a. Pairing and loss both draw free BTG1, owned here.
# The pair is retained by the transfer, so only release draws it.
parts: tuple[Component, ...] = (
    Btg1Site(free=foxo3, vacant=vacant, bound=occupied, opened=ac.opened,
             closed=ac.closed).named("l04_btg1_foxo3_binding"),
    Btg1Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=occupied, message=message).named("l04_btg1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04_btg1_message_decay"),
    # Translation is the one source of free BTG1.
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=btg1).named("l04_translate_btg1"),
    degradation(btg1, 0.1 / T, source=(
        "Assume a 10 T lifetime for free BTG1, as for other free nuclear "
        "factors. PRMT1-bound BTG1 is exempt.")),
    Btg1PrmtContact(cap=btg1, partner=active, occupied=pair, association=1 / (U * T),
                    dissociation=0.5 / T).named("l04_btg1_prmt1_contact"),
    ActivatedTransfer(enzyme=pair, substrate=mono, product=asymmetric, donor=sam, spent=sah,
                      activity=0.5 / (U * U * T)).named("l04_btg1_prmt1_h4r3_transfer"),
    Access(pool=btg1).named("l04_free_btg1_access"),
)
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U, occupied: 0 * U, btg1: 0 * U, pair: 0 * U,
    **{s: 0 * U for s in cytosolic_states},
}
