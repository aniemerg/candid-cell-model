"""Q92664, NCBI Gene 2971 and PMID 24120868. Nuclear TFIIIA
recognizes the 5S internal promoter and supports ribosome biogenesis.
Count a single zinc-loaded GTF3A on each primed template. Allow
escape before TFIIIC binding. Afterwards retain the allotment
through repeated transcription as a stable promoter commitment.
Existing Pol III initiation handles chromatin accessibility.

Replace TFIIIA-preloaded 5S sites in l06_tfiiic with equal bare
sites. At matched polymerase and TFIIIC vary GTF3A and compare
5S incorporation with TRR-TCT3-2 transcription. Count sites across
bare, TFIIIA, TFIIIC, ready and writing, with one GTF3A in all
except bare. Only free factor turns over.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l06_tfiiic import rrna
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class FiveSPromoter(CapPartner):
    source = "Use cap port for the 5S template. Borrow TFIIIC 1 T unit encounter and 1 T residence."


factor = cell.stock(nucleus, "free_gtf3a", U)
bare = cell.stock(nucleus, "bare_5s_promoters", U)
parts: tuple[Component, ...] = (
    FiveSPromoter(cap=bare, partner=factor, occupied=rrna, association=1 / (U * T), dissociation=1 / T),
    Access(pool=rrna).named("tfiiia_5s_access"),
    Access(pool=factor).named("gtf3a_access"),
    synthesis(factor, 0 * U / T, source="Conditional delivery of competent TFIIIA."),
    degradation(factor, 0.1 / T, source="Illustrative 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {factor: 0 * U, bare: 0 * U}


# GTF3A (UniProt Q92664, GO:0042273) supplies the nucleus pool read by FiveSPromoter.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "GTF3A", factor, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
