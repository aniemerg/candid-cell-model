"""FOXO3-induced GADD45A withholds nuclear cyclin B1-CDK1.

R-HSA-9617852. PMID 11964479 (Science 2002, gene arrays in cell
lines) found FOXO3a modulating stress genes at the G2-M checkpoint,
with Gadd45a an apparently direct target that mediates part of
FOXO3a-dependent DNA repair, under PI3K-Akt inhibition of FOXO.
PMID 10362260 (Oncogene 1999, immunoprecipitates and UV-treated
human cells) found Gadd45 binding Cdc2 but not cyclin B1,
inhibiting Cdc2/cyclin B1 kinase with no effect on Cdk2/cyclin E,
and dissociating the complex in vitro. Neither abstract gives a
rate, affinity or fold change.

GADD45A had no stock. Add one template bound by nuclear FOXO3,
whose YWHAZ export stands for the Akt input, its message, and one
protein per completed translation on shared ribosomes, delivered
to the nucleus with import absorbed. FOXO4 and FOXO1 are left out
as unknown, not zero. p53 and BRCA1 inputs to the same gene are
not included.

The connected use is the G2-M arm. One GADD45A holds one nuclear
cyclin B1-CDK1 pair in a reversible inactive state. This stands
for inhibition and dissociation together, since free CDK1 and
cyclin B1 return routes are not resolved here. Assume 1/(U T)
contact, 2 T residence and a 10 T free GADD45A lifetime. The repair
arm through PCNA is not modeled.

Compare FOXO3 nuclear and exported during a mitotic kinase pulse.
Follow the nuclear pair left for WEE1 marking and RNMT T77
phosphorylation, and the FOXO3 left for CDKN1A, RBL2, catalase and
CAV1. Count GADD45A free plus held, and the pair free, Y15-marked
and held. Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l04_foxo3 import foxo3
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l04_rnmt_t77 import pair as kinase
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class FoxoGaddSite(PromoterBinding):
    source = "PMID 11964479 for a direct target. Borrow open-dependent 1/(U T) binding and 2 T residence."


class GaddOutput(MNTTemplate):
    source = "PMID 11964479 for direction. Borrow the background Pol II completion share and rapid export."


class Cdc2Hold(SkaPairing):
    source = (
        "PMID 10362260 for Gadd45 on Cdc2 and loss of cyclin B1 kinase activity. "
        "Assume 1/(U T) contact and 2 T residence. Both return intact."
    )


site, occupied, gadd45a, held = (cell.stock(nucleus, key, U) for key in (
    "gadd45a_promoter", "gadd45a_promoter_foxo3", "nuclear_gadd45a", "gadd45a_held_ccnb1_cdk1",
))
message, inactive, engaged = (
    cell.stock(cytosol, "gadd45a_" + key, U) for key in ("mrna", "inactive_mrna", "ribosomes")
)
# Free FOXO3 and the nuclear kinase pair keep their one policy each, in
# l01_pax7 and l06_wee1. Free GADD45A is drawn by loss and by the hold.
parts: tuple[Component, ...] = (
    FoxoGaddSite(free=foxo3, vacant=site, bound=occupied, opened=ac.opened,
                 closed=ac.closed).named("l07_gadd45a_foxo3_contact"),
    GaddOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=occupied, message=message).named("l07_gadd45a_foxo3_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07_gadd45a_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=gadd45a).named("l07_translate_gadd45a"),
    degradation(gadd45a, 0.1 / T, source="Assume a 10 T free nuclear lifetime. Not measured here."),
    Access(pool=gadd45a).named("l07_gadd45a_access"),
    Cdc2Hold(first=kinase, second=gadd45a, pair=held).named("l07_gadd45a_cdk1_hold"),
)
# Borrow the 0.001 U template weight of other single promoters.
start: dict[Stock, Quantity] = {
    site: 0.001 * U, occupied: 0 * U, gadd45a: 0 * U, held: 0 * U,
    message: 0 * U, inactive: 0 * U, engaged: 0 * U,
}
