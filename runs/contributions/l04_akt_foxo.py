"""Nuclear AKT1 phosphorylates FOXO3 and FOXO1, which sends them out with 14-3-3.

Reactome R-HSA-199299 (release 99, nucleoplasm): AKT phosphorylates
FOXO transcription factors. Brunet et al. 1999 (Cell 96:857, PMID
10102273): Akt phosphorylates FKHRL1 (FOXO3), which then associates
with 14-3-3 and is retained in the cytoplasm, and withdrawal of
survival factors returns it to the nucleus and its target genes.
Rena et al. 1999 (J Biol Chem 274:17179, PMID 10358075), 293 cells
with IGF-1: PKB phosphorylates FKHR (FOXO1) at Thr24, Ser256 and
Ser319. Cao et al. 2018 (Diabetes 67:46, PMID 28851713): nuclear
SCP4 dephosphorylates FoxO1 and FoxO3a and raises their activity.
The FOXO6 references (PMID 12857750, 15987244) are not used.
Abstracts only. No rate or site occupancy is taken.

Already present. Nuclear active AKT1 arrives from the cytosolic
cohort (l11_akt_nuclear) and is absent unless supplied. FOXO3 has a
basal exchange with YWHAZ whose marking is implicit (l04_foxo3),
and a nuclear pSer253 form that SCP4 resets and YWHAZ exports, but
that form had no maker (l10_ctdspl2). FOXO1 is an optional nuclear
pool with a CDKN1A contact and no exit (l04_foxo1_cbp). FOXO4 is
marked by AKT2 in the cytosol (l07_foxo4_akt).

Model. Nuclear AKT1 transfers one phosphate from ATP to FOXO3,
giving the existing pSer253 form, and to FOXO1, giving a pSer256
form. Marked FOXO1 follows the FOXO3 scheme: SCP4 resets it in the
nucleus, or YWHAZ takes it to the cytosol, from where it returns
with release of the phosphate.

What changes. With nuclear AKT1, FOXO3 leaves its CAT, CDKN1A,
GADD45A, RBL2, SOD2, G6PC1, IGFBP1 and CAV1 contacts and FOXO1 its
CDKN1A contact, so those outputs fall with insulin and growth
factor signaling. SCP4 opposes the mark and YWHAZ, shared with
FOXO4 and CBY1, limits export. The basal FOXO3 exchange stays and
absorbs marking by kinases not represented.

Assumed. One resolved site per FOXO carries the export decision.
Thr32 and Ser315 of FOXO3 and Thr24 and Ser319 of FOXO1 are
treated as met, so one ATP is counted per mark, a lower bound. The
FOXO3 phosphate leaves the books at the implicit reset on return
in l04_foxo3, as it already did for the supplied pSer253 pulse.
FOXO6 has no stock and is unknown, not zero. No tested behavior
is claimed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l10_ctdspl2 as scp
from runs.contributions.l04_brf1_akt import nuclear_active as akt1
from runs.contributions.l04_foxo1_cbp import foxo1
from runs.contributions.l04_foxo3 import foxo3, ywhaz
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class ForkheadMarking(Component):
    source = (
        "R-HSA-199299, PMID 10102273, PMID 10358075. Nuclear AKT1, free "
        "FOXO and ATP drive the transfer. Borrow the 1/(U² T) AKT1 scale "
        "of l04_brf1_akt. One ATP per resolved site. AKT1 is retained."
    )
    kinase: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    phosphorylate = cycle(
        rate=activity * kinase * reader * atp,
        per_cycle=[move(1, reader, marked), move(1, atp, adp)], publish_extent=True,
    )


class Foxo1Retention(scp.Foxo3Retention):
    source = (
        "PMID 28851713 for SCP4 on FoxO1. Borrow the FOXO3 values of "
        "l10_ctdspl2: 1/(U T) SCP4 reset and 1/(U T) YWHAZ capture."
    )


class ExportedReturn(Component):
    source = (
        "PMID 10102273: dephosphorylated factor returns to the nucleus. "
        "Borrow the 1/T return of l04_foxo3. The return lumps cytosolic "
        "dephosphorylation and import and releases one phosphate."
    )
    exported: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    recovery = parameter(1 / T, nonnegative=True)
    release = cycle(
        rate=recovery * exported,
        per_cycle=[spend(1, exported), form(1, nuclear), form(1, carrier), form(1, phosphate)],
        publish_extent=True,
    )


marked1 = cell.stock(nucleus, "foxo1_pser256", U)
exported1 = cell.stock(cytosol, "exported_foxo1_pser256_ywhaz", U)
parts: tuple[Component, ...] = (
    ForkheadMarking(kinase=akt1, reader=foxo3, marked=scp.marked, atp=atp_c,
                    adp=adp_c).named("l04_akt1_foxo3_ser253"),
    ForkheadMarking(kinase=akt1, reader=foxo1, marked=marked1, atp=atp_c,
                    adp=adp_c).named("l04_akt1_foxo1_ser256"),
    Foxo1Retention(enzyme=scp.active, marked=marked1, available=foxo1, pi=phosphate_c,
                   carrier=ywhaz, exported=exported1).named("l04_foxo1_ser256_fate"),
    ExportedReturn(exported=exported1, nuclear=foxo1, carrier=ywhaz,
                   phosphate=phosphate_c).named("l04_foxo1_return"),
    # SCP4 reset and YWHAZ capture both draw marked FOXO1. FOXO3, its
    # pSer253 form, FOXO1 and YWHAZ keep their policies in l01_pax7,
    # l10_ctdspl2, l04_foxo1_cbp and l08_cby1. Only return draws the
    # exported pair.
    Access(pool=marked1).named("l04_foxo1_ser256_access"),
)
start: dict[Stock, Quantity] = {marked1: 0 * U, exported1: 0 * U}
