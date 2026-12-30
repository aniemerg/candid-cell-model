"""Human DNAJC10 (Q8IXB1) uses a shared ER glycan and glucose trimming.

Cherepanova et al., PMID 31296534, Table S1, HEK293 glycoproteins.
Select one site outside the terminal 50 residues.
Only this site is tracked among 1 reported site(s).
Assume a cleaved signal.
Access OST-A first and OST-B after a missed window.
The window assignment is an approximation (PMIDs 31296534 and 23530066).
Binding commits one enzyme. Successful transfer consumes one donor,
returns Dol-PP and prevents a repeat transfer at the tracked site.

Human Protein Atlas, ENSG00000077232, hepatocytes 28.1 nCPM.
Assume a mean wait of 793/400 T from the UniProt length.
PMID 21329881 links the ER disulfide reductase ERdj5 (DNAJC10) to
reduction of ERAD clients. Deliver both cohorts to that existing pool.
Assume identical competence after a remaining 1 T processing delay.
Further sugar trimming, reductant for maturation and turnover of the
attached glycan are outside this boundary. Keep the original ERdj5
starting amount and retirement. All transition rates are assumed.
"""

from cellmodel import T, U
from runs.contributions.l02_erp18 import erdj5
from runs.contributions.l09_turnover import Access
from runs.expression_sources import Delivery
from runs.processing_clients import er_glycosylation

client = er_glycosylation(
    "DNAJC10", cleavable=True, baseline=28.1 * U / 1_000_000,
    completion=(400 / 793) / T, capture=1 / (U * T), release=0.5 / T,
    transition=0.5 / T, escape=0.25 / T, transfer=1 / (U * T),
)
parts = (
    *client.parts,
    Access(pool=client.plain).named("dnajc10_skipped_access"),
    Access(pool=client.processed).named("dnajc10_glycosylated_access"),
    Delivery(incoming=client.plain, ready=erdj5).named("dnajc10_skipped_delivery"),
    Delivery(incoming=client.processed, ready=erdj5).named("dnajc10_glycosylated_delivery"),
)
start = client.start
