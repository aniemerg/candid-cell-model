"""TAp73-dependent RFX2 can supply IFT88 to the shared B1 step.

R-HSA-9960938, PMID 27257214 support TAp73 activation of RFX2.
eLife 01439 (doi:10.7554/eLife.01439) identifies ift88 as a direct
Rfx2 target in Xenopus multiciliated cells. Extrapolate that arm only
in a permissive airway scenario. Select RFX2 homodimers with no RFX3
requirement, borrowing family dimerization. Neither gene is assigned
a basal transcription rate. Assume rapid delivery after translation.

Supply 0.001 U each promoter with positive B1 complement, compare
zero and 0.1 U TAp73 tetramers. Capture competes with FOXJ1.
Follow free IFT88 and B1 completion downstream. Each bound promoter
holds one tetramer or dimer. Count two RFX2 chains per dimer and one
IFT88 per derived B1. Free subunits turn over before assembly.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l07_foxj1 as f, l07_tap73 as p, transcription as tx, translation as tr
from runs.contributions.l01_ift88 import ift88
from runs.contributions.l07_gmnc_pair import GmncDimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Rfx2Pair(GmncDimer):
    source = "Assume 1/(U T) capture and 2 T residence for free RFX2 dimers as for GMNC."


chain = cell.stock(nucleus, "rfx2_chain", U)
dimer = cell.stock(nucleus, "rfx2_homodimer", U)
parts: tuple[Component, ...] = (
    Rfx2Pair(chain=chain, pair=dimer),
    f.RemodelerAccess(pool=chain).named("rfx2_chain_access"),
    f.RemodelerAccess(pool=dimer).named("rfx2_pair_access"),
    f.RemodelerAccess(pool=ift88).named("free_ift88_access"),
)
start: dict[Stock, Quantity] = {chain: 0 * U, dimer: 0 * U}
loci = {}
for gene, factor, product in (("rfx2", p.four, chain), ("ift88", dimer, ift88)):
    site = cell.stock(nucleus, gene + "_promoter", U)
    bound = cell.stock(nucleus, gene + "_occupied", U)
    message = cell.stock(cytosol, gene + "_mrna", U)
    inactive = cell.stock(cytosol, gene + "_inactive_mrna", U)
    engaged = cell.stock(cytosol, gene + "_ribosomes", U)
    loci[gene] = (site, bound, message)
    start.update({s: 0 * U for s in (site, bound, message, inactive, engaged)})
    parts += (
        f.AirwayDock(free=factor, vacant=site, bound=bound, opened=ac.opened,
                     closed=ac.closed).named(gene + "_capture"),
        f.AirwayOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                       available=bound, message=message).named(gene + "_expression"),
        tr.MessageDecay(message=message, inactive=inactive).named(gene + "_decay"),
        tr.Translation(message=message, free=tr.free, engaged=engaged, product=product).named("translate_" + gene),
        degradation(product, 0.1 / T, source="Borrow 10 T free protein lifetime from FOXJ1."),
    )
