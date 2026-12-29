"""Free RBBP7 temporarily masks an unmodified H3 amino terminus.

R-HSA-5225649. PMID 22231400 peptide interactomes support RBBP7
association with unmodified H3 and exclusion by symmetric R2
dimethylation. Select the K4me0 subset only, without claiming K4
selectivity. During this pulse take free K4me0 as R2-unmodified,
or suppress contact to approximate the R2me2s limit. No inferred
methylation flux at R2. Exclude PRC2-incorporated RBBP7.

At 0.5 U soluble RBBP7 compare association 1 and 0 per U per T.
Assume the occupied tail cannot engage KMT2A or DNMT3A ADD until
release. Follow free K4me0, K4me1 writing and DNMT3A initiation.
Include one K4me0 and one RBBP7 per contact with no change in SAM.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_kmt2a import me0
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class Rbbp7Contact(NucleosomeContact):
    source = "PMID 22231400. Assume common reader 1/(U T) capture and 2 T residence."


reader = cell.stock(nucleus, "free_rbbp7", U)
bound = cell.stock(nucleus, "rbbp7_h3_r2_k4_free", U)
contact = Rbbp7Contact(reader=reader, free=me0, bound=bound)
start: dict[Stock, Quantity] = {reader: 0 * U, bound: 0 * U}
parts: tuple[Component, ...] = (
    contact, RemodelerAccess(pool=reader).named("rbbp7_access"),
    pt.synthesis(reader, 0 * U / T, source="Optional soluble RBBP7 pulse."),
    pt.degradation(reader, 0.05 / T, source="Borrow NuRD partner 20 T free lifetime."),
)
