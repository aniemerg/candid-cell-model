"""R-HSA-5205824. PRMT6 partitions K4me0 tails through H3R2me1.

PMIDs 17898714 and 18079182 support impaired MLL access after asymmetric
R2 dimethylation and higher PRMT6 activity on R2me1 peptide. Assume a
fivefold kinetic preference, with the second transfer on the PRMT1
scale. Include CARM1 priming as an optional alternative (PMID 11341840).
Resolve the PRMT6 route only for completion.

Select K4me0 tails during a short commitment window. Treat the mono
intermediate as still reserved for R2 writing, without assuming it
chemically blocks WDR5. Keep the dimethyl product inaccessible to K4
writers in this limiting case. Count both new states as K4me0 in
the tail balance. At fixed SAM compare KMT2A first transfer and K4me1
availability for CHD7. Two SAH accompany each completed R2me2a.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l07_carm1 import active as carm1
from runs.contributions.l07_kmt2a import me0, sam, sah
from runs.contributions.l07_prmt1 import TypeITransfer
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class R2Methylation(TypeITransfer):
    source = "Assume 0.05/(U² T) for priming and 0.25/(U² T) for PRMT6 completion."


prmt6 = cell.stock(nucleus, "active_prmt6_sites", U)
mono = cell.stock(nucleus, "h3r2me1_k4me0_committed", U)
double = cell.stock(nucleus, "h3r2me2a_k4me0", U)
parts: tuple[Component, ...] = (
    synthesis(prmt6, 0 * U / T, source="Optional nuclear PRMT6 cohort."),
    degradation(prmt6, 0.1 / T, source="Match PRMT1 10 T active lifetime."),
    R2Methylation(enzyme=prmt6, donor=sam, spent=sah, substrate=me0, product=mono,
                  activity=0.05 / (U * U * T)).named("prmt6_prime"),
    R2Methylation(enzyme=carm1, donor=sam, spent=sah, substrate=me0, product=mono,
                  activity=0.05 / (U * U * T)).named("carm1_prime_r2"),
    R2Methylation(enzyme=prmt6, donor=sam, spent=sah, substrate=mono, product=double).named("prmt6_finish"),
)
start: dict[Stock, Quantity] = {prmt6: 0 * U, mono: 0 * U, double: 0 * U}


# PRMT6 (UniProt Q96LA8, RHEA:48096) supplies the nucleus pool read by R2Methylation.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "PRMT6", prmt6, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
