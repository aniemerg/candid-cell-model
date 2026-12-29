"""R-HSA-9622377, cytosolic translation with three starts inferred
from mouse. Assume rapid nuclear import. PMID 12242300 supports
common calreticulin regulation of CEBPA and CEBPB translation.
Compare equal total RNA with varying CEBPB fraction for free
reader, p42 output and ribosome use. One CALR per held message.
Treat start probabilities as equal, leaving upstream ORF use
unresolved. Sum initiation across forms to the ordinary loading
coefficient. Use 1 T completion across isoforms as a common
effective delay including initiation clearance and termination.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_cebpa as alpha, translation as tr
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


message = cell.stock(cytosol, "cebpb_message", U)
held = cell.stock(cytosol, "calr_cebpb", U)
parts: tuple[Component, ...] = (
    Access(pool=alpha.reader).named("calr_rna_access"),
    # Match CEBPA 2/(U T) capture and 0.5/T release.
    CapPartner(cap=message, partner=alpha.reader, occupied=held).named("calr_cebpb_capture"),
)
start: dict[Stock, Quantity] = {message: 0 * U, held: 0 * U}
products = {}
for isoform in ("fl", "lap", "lip"):
    busy = cell.stock(cytosol, "cebpb_engaged_" + isoform, U)
    products[isoform] = product = cell.stock(nucleus, "cebpb_" + isoform, U)
    parts += (
        tr.Translation(message=message, free=tr.free, engaged=busy, product=product,
                       loading=(1 / 3) / (U * T)).named("translate_cebpb_" + isoform),
        degradation(product, 0.1 / T, source="Assume 10 T nuclear lifetime as for CEBPA."),
    )
    start.update({busy: 0 * U, product: 0 * U})
# Free loss here and the DAPK1 element in l09_atf6_dapk1 both draw on LAP.
parts += (Access(pool=products["lap"]).named("l09_cebpb_lap_access"),)
