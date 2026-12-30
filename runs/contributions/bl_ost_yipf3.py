"""Human YIPF3 (Q9GZM5) uses a shared ER glycan and glucose trimming.

UniProtKB glycosylation evidence, PMID 21757827.
Cherepanova et al., PMID 31296534, Table S1, HEK293 glycoproteins.
Select one site within the terminal 50 residues.
Only this site is tracked among 1 reported site(s).
Assume membrane insertion without a separate signal cleavage.
Assume only late OST-B access at this site.
The window assignment is an approximation (PMIDs 31296534 and 23530066).
Binding commits one enzyme. Successful transfer consumes one donor,
returns Dol-PP and prevents a repeat transfer at the tracked site.

Human Protein Atlas, ENSG00000137207, hepatocytes 79.9 nCPM.
Assume a mean wait of 350/400 T from the UniProt length.
All transition rates are assumed. Protein sorting is left downstream.
"""

from cellmodel import T, U
from runs.processing_clients import er_glycosylation

client = er_glycosylation(
    "YIPF3", cleavable=False, baseline=79.9 * U / 1_000_000,
    completion=(400 / 350) / T, capture=0.5 / (U * T), release=1 / T,
    transition=0 / T, escape=0.5 / T, transfer=1 / (U * T),
)
parts = client.parts
start = client.start
