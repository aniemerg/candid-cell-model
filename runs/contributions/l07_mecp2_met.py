"""MeCP2 on the MET promoter supplies surface MET in a neural progenitor.

R-HSA-8986943. PMID 24150225 (human neural progenitors from
olfactory neuroepithelium, and postmortem temporal cortex) found
MeCP2 binding a MET promoter region containing rs1858830, binding
that depends on genotype, higher MET expression with MeCP2 on the
C allele, weaker transcription with Rett-associated MeCP2 variants,
and much lower MET in Rett temporal cortex. The abstract gives no
fold change or rate.

Surface MET in l10_srpx2 had no source. Add a MET promoter cohort
that is absent by default and supplied only for a neural progenitor
comparison, as with the BDNF cohort of l07_mecp2. Free MeCP2 binds
it, and only the bound state is followed as productive. MeCP2-
independent output is unknown, not zero, and alleles are not
resolved. One MET per completed translation on shared ribosomes
arrives at the surface, with ER passage, furin cleavage and
delivery absorbed. Add first-order loss of unliganded surface MET
at an assumed 20 T lifetime so supply has a balance. Liganded
receptor keeps its own endocytic route. Contact values are those
of the other MeCP2 sites. The hepatocyte MeCP2 half-lives in the
queue note are not mapped to T and no MeCP2 loss is added.

Compare the promoter cohort with free MeCP2 high and low, or with
competing methylated CpGs, at matched HGF. Follow surface MET,
HGF-bound and phosphorylated MET seen by GAB1, MUC20 and paxillin,
and the MeCP2 left for BDNF and other CpG sites. One MeCP2 per
occupied promoter, returned intact. Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l07_mecp2 as reader, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l10_srpx2 import met
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class MetPromoterCapture(reader.MethylSiteCapture):
    source = "PMID 24150225 for binding. Borrow 1 T capture at unit inputs and 2 T residence."


class MetOutput(MNTTemplate):
    source = "PMID 24150225 for direction. Borrow the background Pol II completion share and rapid export."


site, occupied = (cell.stock(nucleus, key, U) for key in (
    "met_receptor_promoter", "met_receptor_promoter_mecp2",
))
message, inactive, engaged = (
    cell.stock(cytosol, "met_receptor_" + key, U) for key in ("mrna", "inactive_mrna", "ribosomes")
)
# Free MeCP2 keeps its one policy in l07_mecp2 and surface MET its one in
# l10_srpx2. The promoter states are each drawn by one component.
parts: tuple[Component, ...] = (
    MetPromoterCapture(factor=reader.mecp2, site=site, occupied=occupied).named("l07_met_mecp2_capture"),
    MetOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=occupied, message=message).named("l07_met_mecp2_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07_met_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=met).named("l07_translate_met"),
    degradation(met, 0.05 / T, source="Assume a 20 T unliganded surface lifetime. Not measured here."),
)
# The promoter cohort starts absent. Supply about 0.001 U for the comparison.
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, occupied, message, inactive, engaged)}
